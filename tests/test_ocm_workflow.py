#!/usr/bin/env python3
"""
End-to-end wiring test of 10x On-Chip Multiplexing (OCM) pools through nextflow/main.nf.

Runs the real workflow on a synthetic pool (cells of OB1, OB2 and the unused OB3) plus one plain
10Xv3 sample. STAR, samtools and cellranger are replaced by stubs mounted over the binaries of the
images (or, for --cellranger_path, run from the host); the split and the routing of the per sample
matrices into preprocessSingleCellData run for real. The R steps fail on the one-gene stub matrices
and are ignored.

Needs docker, the images ghcr.io/obenauflab/catchseq:latest (STAR) and jfallmann/nfscrnaseq:main
(helpers, also used as Cell Ranger image for the stub) and nextflow (NEXTFLOW_BIN or PATH).
"""

import gzip
import os
import random
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MAIN = REPO / "nextflow" / "main.nf"
OCM_LISTS = REPO / "nextflow" / "conf" / "10x" / "ocm"
STAR_IMAGE = "ghcr.io/obenauflab/catchseq:latest"
IMAGE = "jfallmann/nfscrnaseq:main"
NEXTFLOW = os.environ.get("NEXTFLOW_BIN") or shutil.which("nextflow")

STAR_STUB = r'''#!/usr/bin/env python3
"""STAR stub: counts the cell barcodes (first 16 nt of the barcode read) into a 1-gene STARsolo matrix."""
import collections, gzip, os, sys
args = sys.argv[1:]
def opt(name, n=1):
    i = args.index(name)
    return args[i + 1:i + 1 + n]
prefix = opt("--outFileNamePrefix")[0]
wl_arg = opt("--soloCBwhitelist")[0]
reads = opt("--readFilesIn", 2)
whitelist = None if wl_arg == "None" else [l.strip() for l in open(wl_arg) if l.strip()]
counts = collections.Counter()
with gzip.open(open(reads[1], "rb"), "rt") as h:
    for i, line in enumerate(h):
        if i % 4 == 1:
            counts[line[:16]] += 1
extra = []
if whitelist is not None:
    allowed = set(whitelist)
    counts = collections.Counter({k: v for k, v in counts.items() if k in allowed})
    extra = [b for b in whitelist[:2] if b not in counts]
raw = sorted(counts) + extra
filtered = [b for b in sorted(counts) if counts[b] >= 2]
def write(d, bcs):
    os.makedirs(d, exist_ok=True)
    open(f"{d}/barcodes.tsv", "w").write("".join(b + "\n" for b in bcs))
    open(f"{d}/features.tsv", "w").write("G1\tGene1\tGene Expression\n")
    nz = [(j + 1, counts[b]) for j, b in enumerate(bcs) if counts.get(b)]
    with open(f"{d}/matrix.mtx", "w") as m:
        m.write("%%MatrixMarket matrix coordinate integer general\n%\n")
        m.write(f"1 {len(bcs)} {len(nz)}\n")
        for j, v in nz:
            m.write(f"1 {j} {v}\n")
for feature in ("Gene", "GeneFull"):
    write(f"{prefix}Solo.out/{feature}/raw", raw)
    write(f"{prefix}Solo.out/{feature}/filtered", filtered)
for name in ("Aligned.sortedByCoord.out.bam", "Log.out", "Log.progress.out", "Log.final.out", "SJ.out.tab"):
    open(prefix + name, "w").write("stub\n")
for name in ("Unmapped.out.mate1", "Unmapped.out.mate2"):
    open(prefix + name, "w").close()
print(f"STAR stub: {prefix} whitelist {wl_arg}", file=sys.stderr)
'''

SAMTOOLS_STUB = """#!/bin/bash
case "$1" in
    view) shift; while [ "${1#-}" != "$1" ]; do [ "$1" = "-@" ] && shift; shift; done; cat "$1" ;;
    index) : > "$1.bai" ;;
esac
"""

CELLRANGER_STUB = r'''#!/usr/bin/env python3
"""cellranger stub of the version in STUB_CR_VERSION (default 11.0.0).

`count --fastqs` writes outs/{filtered,raw}_feature_bc_matrix, the multi config route (`multi --csv`
up to 10, `count --config` from 11 on) assigns cells by the OCM overhang (R1 8-9) and writes
per_sample_outs (with a count/ level in 9). Every run records its arguments in outs/stub_command.txt.
"""
import collections, glob, gzip, os, sys
args = sys.argv[1:]
version = os.environ.get("STUB_CR_VERSION") or "11.0.0"
major = int(version.split(".")[0])
if args == ["--version"]:
    print(f"cellranger cellranger-{version}")
    sys.exit(0)
def opt(name):
    return args[args.index(name) + 1] if name in args else None
if args[0] == "multi" and major >= 11:
    sys.exit("error: cellranger multi is obsolete. Use: cellranger count")
if args[0] == "count" and opt("--config") and major < 11:
    sys.exit("error: unexpected argument '--config' found")
run_id = opt("--id")
csv = opt("--csv") if args[0] == "multi" else opt("--config")
translate = os.environ.get("STUB_TRANSLATE") == "1"
counts = collections.Counter()
def count_reads(fastqs):
    for r1 in glob.glob(f"{fastqs}/*_R1_*.fastq.gz"):
        with gzip.open(r1, "rt") as h:
            for i, line in enumerate(h):
                if i % 4 == 1:
                    counts[line[:16]] += 1
def write(d, bcs):
    os.makedirs(d, exist_ok=True)
    shown = [(b[:7] + "GT" + b[9:]) if translate else b for b in bcs]
    with gzip.open(f"{d}/barcodes.tsv.gz", "wt") as o:
        o.write("".join(b + "-1\n" for b in shown))
    with gzip.open(f"{d}/features.tsv.gz", "wt") as o:
        o.write("G1\tGene1\tGene Expression\n")
    with gzip.open(f"{d}/matrix.mtx.gz", "wt") as o:
        o.write("%%MatrixMarket matrix coordinate integer general\n%\n")
        o.write(f"1 {len(bcs)} {len(bcs)}\n")
        for j, b in enumerate(bcs):
            o.write(f"1 {j + 1} {counts[b]}\n")
if csv is None:
    assert args[0] == "count", args
    if major >= 8 and "--create-bam" not in args:
        sys.exit("error: the following required arguments were not provided: --create-bam <true|false>")
    count_reads(opt("--fastqs"))
    write(f"{run_id}/outs/raw_feature_bc_matrix", sorted(counts))
    write(f"{run_id}/outs/filtered_feature_bc_matrix", sorted(b for b in counts if counts[b] >= 2))
else:
    section = header = fastqs = None
    samples, gex = [], {}
    for line in open(csv):
        line = line.strip()
        if not line:
            continue
        if line.startswith("["):
            section, header = line, None
            continue
        fields = line.split(",")
        if section == "[gene-expression]":
            gex[fields[0]] = fields[1]
        elif header is None:
            header = fields
        elif section == "[libraries]":
            fastqs = dict(zip(header, fields))["fastqs"]
        elif section == "[samples]":
            samples.append(dict(zip(header, fields)))
    assert "create-bam" in gex and "reference" in gex, gex
    overhang = {"GT": "OB1", "CA": "OB2", "TC": "OB3", "AG": "OB4"}
    count_reads(fastqs)
    for s in samples:
        mine = sorted(b for b in counts if overhang.get(b[7:9]) == s["ocm_barcode_ids"])
        base = f"{run_id}/outs/per_sample_outs/{s['sample_id']}"
        matrices = f"{base}/count" if major < 10 else base
        write(f"{matrices}/sample_raw_feature_bc_matrix", mine)
        write(f"{matrices}/sample_filtered_feature_bc_matrix", [b for b in mine if counts[b] >= 2])
        open(f"{base}/metrics_summary.csv", "w").write("stub\n")
    open(f"{run_id}/outs/web_summary.html", "w").write("stub\n")
open(f"{run_id}/outs/stub_command.txt", "w").write(" ".join(args) + "\n")
'''


def docker_image_available(image):
    try:
        result = subprocess.run(["docker", "image", "inspect", image], capture_output=True, text=True)
    except FileNotFoundError:
        return False
    return result.returncode == 0


def first_barcodes(ocm, n, skip=0):
    with gzip.open(OCM_LISTS / f"{ocm}_3M-3pgex-may-2023.txt.gz", "rt") as handle:
        return [next(handle).strip() for _ in range(skip + n)][skip:]


def read_gz_lines(path):
    with gzip.open(path, "rt") as handle:
        return handle.read().split()


class OcmWorkflowTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not NEXTFLOW:
            raise unittest.SkipTest("nextflow is not available")
        for image in (STAR_IMAGE, IMAGE):
            if not docker_image_available(image):
                raise unittest.SkipTest(f"{image} is not available")
        cls.root = Path(tempfile.mkdtemp(prefix="ocm_workflow_"))
        cls.cells = {"OB1": first_barcodes("OB1", 3), "OB2": first_barcodes("OB2", 3), "OB3": first_barcodes("OB3", 1)}
        cls.plain = first_barcodes("OB1", 3, skip=100)
        cls.make_data()
        cls.make_stubs()

    @classmethod
    def tearDownClass(cls):
        if os.environ.get("KEEP_OCM_WORKFLOW_TEST") != "1":
            shutil.rmtree(cls.root, ignore_errors=True)

    @classmethod
    def make_data(cls):
        rng = random.Random(7)
        data = cls.root / "data"
        data.mkdir()

        def rnd(n):
            return "".join(rng.choice("ACGT") for _ in range(n))

        def write(prefix, reads):
            with gzip.open(data / f"{prefix}_R1_001.fastq.gz", "wt") as r1, gzip.open(data / f"{prefix}_R2_001.fastq.gz", "wt") as r2:
                for i, (s1, s2) in enumerate(reads):
                    r1.write(f"@r{i}\n{s1}\n+\n{'F' * len(s1)}\n")
                    r2.write(f"@r{i}\n{s2}\n+\n{'F' * len(s2)}\n")

        gex = []
        for barcodes in cls.cells.values():
            for k, barcode in enumerate(barcodes):
                gex += [(barcode + rnd(12), rnd(50)) for _ in range(5 if k < 2 else 1)]
        write("pool_S1_L001", gex)
        write("plain_S3_L001", [(b + rnd(12), rnd(50)) for b in cls.plain for _ in range(5)])

        rows = [
            ("A", "ctrl", "pool_S1_L001", "10Xv4OCM", "OB1"),
            ("B", "trt", "pool_S1_L001", "10Xv4OCM", "OB2"),
            ("C", "ctrl", "plain_S3_L001", "10Xv3", "NA"),
        ]
        header = "SampleName,Condition,Replicate,Lane,LibraryType,R1,R2,CellNumber,Chemistry,OCM"
        lines = [
            f"{s},{c},1,1,GEX,{data}/{p}_R1_001.fastq.gz,{data}/{p}_R2_001.fastq.gz,NA,{chem},{ocm}"
            for s, c, p, chem, ocm in rows
        ]
        (cls.root / "samplesheet.csv").write_text("\n".join([header] + lines) + "\n")
        (cls.root / "samplesheet_ocm.csv").write_text("\n".join([header] + lines[:2]) + "\n")
        (cls.root / "ref" / "idx").mkdir(parents=True)
        (cls.root / "ref" / "idx.idx").mkdir()
        with gzip.open(cls.root / "ref" / "anno.gtf.gz", "wt") as handle:
            handle.write('chr1\tstub\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "Gene1";\n')

    @classmethod
    def make_stubs(cls):
        stubs = cls.root / "stubs"
        stubs.mkdir()
        for name, content in (("STAR", STAR_STUB), ("samtools", SAMTOOLS_STUB), ("cellranger", CELLRANGER_STUB)):
            (stubs / name).write_text(content)
            (stubs / name).chmod(0o755)
        mounts = " ".join(f"-v {stubs}/{name}:/usr/local/bin/{name}:ro" for name in ("STAR", "samtools", "cellranger"))
        (cls.root / "test.config").write_text(
            "docker.enabled = true\n"
            f"docker.runOptions = '-u {os.getuid()}:{os.getgid()}'\n"
            "env.STUB_TRANSLATE = System.getenv('STUB_TRANSLATE') ?: '0'\n"
            "env.STUB_CR_VERSION = System.getenv('STUB_CR_VERSION') ?: '11.0.0'\n"
            "process {\n"
            "    withName: '.*' {\n"
            "        cpus = 1\n"
            "        memory = 2.GB\n"
            "        time = 1.h\n"
            "        errorStrategy = 'terminate'\n"
            "    }\n"
            "    withName: 'star_mapping|runCellrangerCount|runCellrangerMultiOcm' {\n"
            f"        containerOptions = '{mounts}'\n"
            "    }\n"
            "    withName: 'qc_raw|mqc|preprocessSingleCellData|createOverviewPlots|identifyDEGenes' {\n"
            "        errorStrategy = 'ignore'\n"
            "    }\n"
            "}\n"
        )

    def run_pipeline(self, name, mapper, sheet, *args, env=None, index=None):
        run = self.root / name
        run.mkdir()
        command = [
            NEXTFLOW, "-log", str(run / "nextflow.log"), "run", str(MAIN),
            "-c", str(self.root / "test.config"),
            "--libraries", str(self.root / sheet),
            "--mapper", mapper,
            "--index", index or str(self.root / "ref" / "idx"),
            "--annotation", str(self.root / "ref" / "anno.gtf.gz"),
            "--outputDir", str(run / "OUT"),
            "--reportsDir", str(run / "REPORTS"),
            "--withQC", "false",
            "--baseline", "ctrl",
            *args,
        ]
        result = subprocess.run(command, capture_output=True, text=True, cwd=run, env={**os.environ, **(env or {})})
        return run, result

    def assert_samples_preprocessed(self, output, samples):
        # every sample (never the pool) gets its own matrix in the downstream analysis
        for sample in samples:
            self.assertIn(f"preprocessSingleCellData (Preprocess_SingleCellData_{sample})", output)
        self.assertNotIn("Preprocess_SingleCellData_OCMpool", output)

    def test_star_pool_is_split(self):
        run, result = self.run_pipeline("star", "STAR", "samplesheet.csv")
        output = result.stdout + result.stderr
        self.assertIn("OCM pool OCMpool-pool (10Xv4OCM): A_ctrl_1=OB1, B_trt_1=OB2", output)
        for process in ("prepareOcmWhitelist", "star_mapping (OCMpool-pool)", "splitOcmPool (OCMpool-pool)", "star_mapping (C_ctrl_1)"):
            self.assertIn(process, output)

        star = run / "OUT" / "RAWMAPPING" / "STAR"
        # no SAM text export without --output_sam
        self.assertEqual(list(star.glob("*/*.sam.gz")), [])
        summary = (star / "OCMpool-pool" / "OCMpool-pool_ocm_split.tsv").read_text().splitlines()
        self.assertIn("raw\tA_ctrl_1\tOB1\t3\t3\t11", summary)
        self.assertIn("raw\tB_trt_1\tOB2\t3\t3\t11", summary)
        self.assertIn("raw\tunassigned\tNA\t1\t1\t5", summary)
        self.assertEqual(read_gz_lines(star / "A_ctrl_1" / "A_ctrl_1_raw_feature_bc_matrix" / "barcodes.tsv.gz"), self.cells["OB1"])
        self.assertEqual(read_gz_lines(star / "B_trt_1" / "B_trt_1_raw_feature_bc_matrix" / "barcodes.tsv.gz"), self.cells["OB2"])
        self.assertEqual(read_gz_lines(star / "A_ctrl_1" / "A_ctrl_1_filtered_feature_bc_matrix" / "barcodes.tsv.gz"), self.cells["OB1"][:2])
        self.assert_samples_preprocessed(output, ("A_ctrl_1", "B_trt_1", "C_ctrl_1"))

    def test_sam_export_on_request(self):
        run, result = self.run_pipeline("sam", "STAR", "samplesheet_ocm.csv", "--output_sam", "true")
        output = result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, output)
        sam = run / "OUT" / "RAWMAPPING" / "STAR" / "OCMpool-pool" / "OCMpool-pool_mapped.sam.gz"
        self.assertTrue(sam.is_file(), output)
        # the samtools stub passes the (stub) BAM through; it has to come out gzip-readable
        with gzip.open(sam, "rt") as handle:
            handle.read()

    def test_star_index_with_trailing_slash_and_no_idx_link(self):
        # an index built outside the pipeline has no <index>.idx link next to it, and a trailing
        # slash used to turn the lookup into '<index>/.idx': an empty channel, mapping was skipped
        index = self.root / "ref_external" / "genome_star"
        index.mkdir(parents=True)
        run, result = self.run_pipeline("star_slash", "STAR", "samplesheet_ocm.csv", index=f"{index}/")
        output = result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, output)
        self.assertIn("star_mapping (OCMpool-pool)", output)
        scripts = [path.read_text() for path in (run / "work").glob("*/*/.command.sh")]
        self.assertTrue(any(f"--genomeDir {os.path.realpath(index)} " in text for text in scripts), output)
        self.assert_samples_preprocessed(output, ("A_ctrl_1", "B_trt_1"))

    def cellranger(self, name, sheet, version=None, translate=False):
        env = {"STUB_CR_VERSION": version or "11.0.0", "STUB_TRANSLATE": "1" if translate else "0"}
        return self.run_pipeline(name, "CellRanger", sheet, "--cellranger_container", IMAGE, env=env)

    def test_cellranger_11_pool_and_plain_sample(self):
        run, result = self.cellranger("cellranger11", "samplesheet.csv")
        output = result.stdout + result.stderr
        self.assertIn("runCellrangerMultiOcm (OCMpool-pool)", output)
        cr = run / "OUT" / "RAWMAPPING" / "CellRanger"
        config = (cr / "OCMpool-pool" / "OCMpool-pool_multi_config.csv").read_text()
        self.assertIn("[samples]\nsample_id,ocm_barcode_ids\nA_ctrl_1,OB1\nB_trt_1,OB2", config)
        self.assertIn("create-bam,false", config)
        # Cell Ranger 11 has no `multi`, the pool runs `count --config`
        self.assertTrue((cr / "OCMpool-pool" / "OCMpool-pool" / "stub_command.txt").read_text().startswith("count --config OCMpool-pool_multi_config.csv"), output)
        self.assertEqual(
            read_gz_lines(cr / "B_trt_1" / "B_trt_1_raw_feature_bc_matrix" / "barcodes.tsv.gz"),
            [f"{b}-1" for b in sorted(self.cells["OB2"])],
        )
        # the plain sample runs `cellranger count`, which needs --create-bam from Cell Ranger 8 on
        self.assertIn("--create-bam false", (cr / "C_ctrl_1" / "C_ctrl_1" / "stub_command.txt").read_text())
        self.assert_samples_preprocessed(output, ("A_ctrl_1", "B_trt_1", "C_ctrl_1"))

    def test_cellranger_9_pool_uses_multi(self):
        run, result = self.cellranger("cellranger9", "samplesheet_ocm.csv", version="9.0.1")
        cr = run / "OUT" / "RAWMAPPING" / "CellRanger"
        self.assertTrue((cr / "OCMpool-pool" / "OCMpool-pool" / "stub_command.txt").read_text().startswith("multi --csv OCMpool-pool_multi_config.csv"), result.stderr)
        # Cell Ranger 9 writes the per sample matrices under per_sample_outs/<sample>/count/
        self.assertEqual(
            read_gz_lines(cr / "A_ctrl_1" / "A_ctrl_1_filtered_feature_bc_matrix" / "barcodes.tsv.gz"),
            [f"{b}-1" for b in sorted(self.cells["OB1"][:2])],
        )

    def test_cellranger_translated_barcodes_warn(self):
        # only the matrices are used downstream, so translated barcodes warn instead of stopping
        run, result = self.cellranger("translated", "samplesheet_ocm.csv", translate=True)
        output = result.stdout + result.stderr
        cr = run / "OUT" / "RAWMAPPING" / "CellRanger"
        self.assertTrue((cr / "B_trt_1" / "B_trt_1_raw_feature_bc_matrix" / "barcodes.tsv.gz").is_file(), output)
        task = next(
            path.parent
            for path in (run / "work").glob("*/*/.command.run")
            if "### name: 'runCellrangerMultiOcm (" in path.read_text()
        )
        self.assertIn("WARNING: the cell barcodes cellranger reported for B_trt_1 are not in the OB2 inclusion list", (task / ".command.err").read_text())
        self.assert_samples_preprocessed(output, ("A_ctrl_1", "B_trt_1"))

    def test_cellranger_too_old_for_ocm_rejected(self):
        run, result = self.cellranger("cellranger7", "samplesheet_ocm.csv", version="7.1.0")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("10x OCM pools need Cell Ranger >= 9", result.stdout + result.stderr)

    def test_cellranger_path_runs_without_container(self):
        # the stub on the host instead of the image: no container, so the bind mount of the test
        # config does not apply and only --cellranger_path can provide cellranger
        stub = self.root / "stubs" / "cellranger"
        run, result = self.run_pipeline("crpath", "CellRanger", "samplesheet.csv", "--cellranger_path", str(stub))
        output = result.stdout + result.stderr
        self.assertIn(f"Cell Ranger from {stub}, without container", output)
        cr = run / "OUT" / "RAWMAPPING" / "CellRanger"
        self.assertTrue((cr / "OCMpool-pool" / "OCMpool-pool" / "stub_command.txt").read_text().startswith("count --config"), output)
        self.assertIn("--create-bam false", (cr / "C_ctrl_1" / "C_ctrl_1" / "stub_command.txt").read_text())
        wrappers = [path.read_text() for path in (run / "work").glob("*/*/.command.run")]
        for process in ("runCellrangerMultiOcm", "runCellrangerCount"):
            mine = [text for text in wrappers if f"### name: '{process} (" in text]
            self.assertTrue(mine, process)
            self.assertTrue(all("docker run" not in text for text in mine), process)

    def test_cellranger_path_without_cellranger_rejected(self):
        run, result = self.run_pipeline("crpath_missing", "CellRanger", "samplesheet_ocm.csv", "--cellranger_path", str(self.root / "ref"))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("no cellranger executable found in", result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
