#!/usr/bin/env python3

import gzip
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
NEXTFLOW = os.environ.get("NEXTFLOW_BIN") or shutil.which("nextflow")
NEXTFLOW_CONFIG = REPO / "nextflow" / "nextflow.config"
LIB_DIR = REPO / "nextflow" / "lib"
MAIN = REPO / "nextflow" / "main.nf"

TENX_OPTIONS = (
    "--soloType CB_UMI_Simple --soloBarcodeReadLength 0 --soloCBstart 1 "
    "--soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 --clipAdapterType CellRanger4 "
    "--outFilterScoreMin 30 --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts "
    "--soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR --soloCellFilter EmptyDrops_CR"
)

DROPLET_OPTIONS = (
    "--soloType CB_UMI_Simple --soloBarcodeReadLength 0 --soloCBstart 1 "
    "--soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10 --outFilterScoreMin 30 "
    "--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering MultiGeneUMI_CR "
    "--soloUMIdedup 1MM_CR --soloCellFilter EmptyDrops_CR"
)

SCALEBIO_OPTIONS = (
    "--soloType CB_UMI_Simple --soloCellReadStats Standard --soloBarcodeReadLength 0 "
    "--soloBarcodeMate 2 --soloStrand Forward --soloCBstart 1 --soloCBlen 29 "
    "--soloUMIstart 30 --soloUMIlen 8"
)

SMART_OPTIONS = (
    "--soloType SmartSeq --readFilesManifest manifest.tsv --soloUMIdedup Exact "
    "--soloStrand Unstranded"
)

PIPSEQ_OPTIONS = (
    "--soloType CB_UMI_Simple --soloBarcodeReadLength 0 --soloCBstart 1 "
    "--soloCBlen 24 --soloUMIstart 25 --soloUMIlen 12 --soloStrand Forward "
    "--soloUMIfiltering MultiGeneUMI_CR "
    "--soloUMIdedup 1MM_CR --soloCellFilter EmptyDrops_CR"
)

EXPECTED = {
    "10X": {
        "mode": "CB_UMI_Simple",
        "geometry": "cbStart=1;cbLen=16;umiStart=17;umiLen=12",
        "star": TENX_OPTIONS,
        "extraction": "--bcStart 0 --bcLength 16 --umiStart 16 --umiLength 12",
    },
    "10Xv2": {
        "mode": "CB_UMI_Simple",
        "geometry": "cbStart=1;cbLen=16;umiStart=17;umiLen=10",
        "star": TENX_OPTIONS.replace("--soloUMIlen 12", "--soloUMIlen 10"),
        "extraction": "--bcStart 0 --bcLength 16 --umiStart 16 --umiLength 10",
    },
    "10Xv3": {
        "mode": "CB_UMI_Simple",
        "geometry": "cbStart=1;cbLen=16;umiStart=17;umiLen=12",
        "star": TENX_OPTIONS,
        "extraction": "--bcStart 0 --bcLength 16 --umiStart 16 --umiLength 12",
    },
    "10Xv4": {
        "mode": "CB_UMI_Simple",
        "geometry": "cbStart=1;cbLen=16;umiStart=17;umiLen=12",
        "star": TENX_OPTIONS,
        "extraction": "--bcStart 0 --bcLength 16 --umiStart 16 --umiLength 12",
    },
    "10Xv4OCM": {
        "mode": "CB_UMI_Simple",
        "geometry": "cbStart=1;cbLen=16;umiStart=17;umiLen=12",
        "star": TENX_OPTIONS,
        "extraction": "--bcStart 0 --bcLength 16 --umiStart 16 --umiLength 12",
    },
    "Droplet": {
        "mode": "CB_UMI_Simple",
        "geometry": "cbStart=1;cbLen=16;umiStart=17;umiLen=10",
        "star": DROPLET_OPTIONS,
        "extraction": "--bcStart 0 --bcLength 16 --umiStart 16 --umiLength 10",
    },
    "ScaleBio": {
        "mode": "CB_UMI_Simple",
        "geometry": "cbStart=1;cbLen=29;umiStart=30;umiLen=8;barcodeRead=2",
        "star": SCALEBIO_OPTIONS,
        "extraction": "--bcStart 0 --bcLength 29 --umiStart 29 --umiLength 8",
    },
    "Smart": {
        "mode": "SmartSeq",
        "geometry": "none",
        "star": SMART_OPTIONS,
        "extraction": "ERROR: chemistry 'Smart' has no barcode/UMI geometry, "
        "CaTCH barcode counting is not supported for it",
    },
    "PIPseq": {
        "mode": "CB_UMI_Simple",
        "geometry": "cbStart=1;cbLen=24;umiStart=25;umiLen=12",
        "star": PIPSEQ_OPTIONS,
        "extraction": "--bcStart 0 --bcLength 24 --umiStart 24 --umiLength 12",
    },
}

STAR_STUB = """#!/bin/bash
prefix=""
features="Gene"
previous=""
for argument in "$@"; do
    if [ "$previous" = "--outFileNamePrefix" ]; then prefix="$argument"; fi
    if [ "$previous" = "--soloFeatures" ]; then features="$argument"; fi
    previous="$argument"
done
printf 'stub\\n' > "${prefix}Aligned.sortedByCoord.out.bam"
printf 'stub\\n' > "${prefix}Log.out"
printf 'stub\\n' > "${prefix}Log.progress.out"
printf 'stub\\n' > "${prefix}Log.final.out"
printf 'stub\\n' > "${prefix}SJ.out.tab"
: > "${prefix}Unmapped.out.mate1"
: > "${prefix}Unmapped.out.mate2"
for feature in "${features}" GeneFull; do
    for kind in filtered raw; do
        mkdir -p "${prefix}Solo.out/${feature}/${kind}"
        printf 'b1\\n' > "${prefix}Solo.out/${feature}/${kind}/barcodes.tsv"
        printf 'f1\\n' > "${prefix}Solo.out/${feature}/${kind}/features.tsv"
        printf 'm\\n' > "${prefix}Solo.out/${feature}/${kind}/matrix.mtx"
    done
done
"""

SAMTOOLS_STUB = """#!/bin/bash
case "$1" in
    view)
        shift
        while [ "${1#-}" != "$1" ]; do
            if [ "$1" = "-@" ]; then shift; fi
            shift
        done
        cat "$1"
        ;;
    index)
        : > "$1.bai"
        ;;
esac
"""

DUMP_HARNESS = """include { star_mapping } from '__MAIN__'

workflow {
    def lines = []
    params.names.split(',').each { name ->
        def resolved = Chemistry.resolve(name, params)
        def geometry = resolved.geometry == null ? 'none' : resolved.geometry.collect { field, value -> "${field}=${value}" }.join(';')
        def extraction
        try {
            extraction = Chemistry.extractionArgs(resolved)
        } catch (IllegalArgumentException failure) {
            extraction = "ERROR: ${failure.message}"
        }
        lines << [resolved.name, resolved.mode, geometry, Chemistry.starArgs(resolved), extraction].join('\\t')
    }
    file(params.dump).text = lines.join('\\n') + '\\n'
}
"""

CUTADAPT_HARNESS = """include { star_mapping } from '__MAIN__'

workflow {
    def resolved = Chemistry.resolve(params.name, params)
    file(params.dump).text = [resolved.cutadapt.adapter, resolved.cutadapt.polyA].join('\\t') + '\\n'
}
"""

PIPSEQ_CUTADAPT = (
    "-A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT --minimum-length 20",
    "-A A{15} -O 15 -e 0.1 --minimum-length 0:25 --pair-filter=any",
)

PROCESS_HARNESS = """include { star_mapping } from '__MAIN__'

workflow {
    def cfg = [starparams: params.starMappingParams, starparamsScale: params.starMappingParamsScale,
               chemArgs: Chemistry.starArgs(Chemistry.resolve(params.chemistry, params)), clip3p: 0]
    def wl = params.wl ? file(params.wl) : []
    star_mapping(Channel.of(
        tuple('S1', file(params.r1), file(params.r2), [params.cells_expected ?: 'NA'], [params.chemistry], file(params.idx), wl, cfg)
    ))
}
"""

OCM_LISTS_HARNESS = """include { star_mapping } from '__MAIN__'

workflow {
    def lines = []
    params.names.split(',').each { name ->
        def resolved = Chemistry.resolve(name, params)
        def lists = Chemistry.isOcm(resolved) ? resolved.ocm.collect { id, path -> "${id}=${path}" }.join(';') : 'none'
        lines << [resolved.name, lists].join('\\t')
    }
    file(params.dump).text = lines.join('\\n') + '\\n'
}
"""

OCM_PLAN_HARNESS = """include { star_mapping } from '__MAIN__'

workflow {
    def rows = file(params.sheet).splitCsv(header: true)
    def out
    try {
        def plan = Ocm.plan(rows, params)
        if (params.cellranger_ids) {
            Ocm.checkCellrangerIds(plan)
        }
        out = groovy.json.JsonOutput.toJson([
            pools: plan.pools.collectEntries { name, pool ->
                [name, [chemistry: pool.chemistry, lead: pool.lead, cellNumber: pool.cellNumber,
                        members: pool.members, samples: Ocm.multiSamplesSection(pool.members)]]
            },
            sampleToPool: plan.sampleToPool
        ])
    } catch (IllegalArgumentException failure) {
        out = groovy.json.JsonOutput.toJson([error: failure.message])
    }
    file(params.dump).text = out
}
"""

OCM_SHEET_HEADER = "SampleName,Condition,Replicate,Lane,LibraryType,R1,R2,CellNumber,Chemistry,OCM"
OCM_SHEET = [
    "B,trt,1,1,GEX,/d/Pool1_S1_L001_R1_001.fastq.gz,/d/Pool1_S1_L001_R2_001.fastq.gz,4000,10Xv4OCM,OB2",
    "B,trt,1,2,GEX,/d/Pool1_S1_L002_R1_001.fastq.gz,/d/Pool1_S1_L002_R2_001.fastq.gz,4000,10Xv4OCM,OB2",
    "A_x,ctrl,1,2,GEX,/d/Pool1_S1_L002_R1_001.fastq.gz,/d/Pool1_S1_L002_R2_001.fastq.gz,5000!,10Xv4OCM,ob1",
    "A_x,ctrl,1,1,GEX,/d/Pool1_S1_L001_R1_001.fastq.gz,/d/Pool1_S1_L001_R2_001.fastq.gz,5000!,10Xv4OCM,ob1",
    "C,trt,2,1,GEX,/d/Pool1_S1_L001_R1_001.fastq.gz,/d/Pool1_S1_L001_R2_001.fastq.gz,NA,10Xv4OCM,OB4",
    "C,trt,2,2,GEX,/d/Pool1_S1_L002_R1_001.fastq.gz,/d/Pool1_S1_L002_R2_001.fastq.gz,NA,10Xv4OCM,OB4",
    "D,ctrl,1,1,GEX,/e/Pool2_R1.fastq.gz,/e/Pool2_R2.fastq.gz,3000,10Xv4OCM,OB1",
    "E,ctrl,1,1,GEX,/d/e_R1.fastq.gz,/d/e_R2.fastq.gz,NA,10Xv3,NA",
]


class ChemistryTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not NEXTFLOW:
            raise unittest.SkipTest("nextflow is not available")

    def setUp(self):
        self.root = Path(tempfile.mkdtemp(prefix="chemistry_", dir="/tmp"))
        (self.root / "lib").symlink_to(LIB_DIR)
        (self.root / "nextflow.config").write_text(
            f"includeConfig '{NEXTFLOW_CONFIG}'\n"
            "\n"
            "params {\n"
            "    output_seurat = true\n"
            "    output_sce = false\n"
            "    output_anndata = false\n"
            "    run_sct = true\n"
            "    run_pathways = false\n"
            "}\n"
            "\n"
            "process {\n"
            "    withName: 'star_mapping' {\n"
            "        cpus = 1\n"
            "        memory = 1.GB\n"
            "        time = 1.h\n"
            "    }\n"
            "}\n"
        )

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def write_harness(self, name, template):
        harness = self.root / name
        harness.write_text(template.replace("__MAIN__", str(MAIN)))
        return harness

    def run_nextflow(self, harness, *args, config=None, env=None):
        command = [NEXTFLOW, "-log", str(self.root / "nextflow.log")]
        if config is not None:
            command.extend(["-c", str(config)])
        command.extend(["run", str(harness)])
        command.extend(str(argument) for argument in args)
        command.extend(["-work-dir", str(self.root / "work")])
        return subprocess.run(
            command, capture_output=True, text=True, cwd=self.root, env=env
        )

    def resolved(self, names, config=None):
        harness = self.write_harness("dump.nf", DUMP_HARNESS)
        dump = self.root / "dump.tsv"
        result = self.run_nextflow(
            harness, "--names", ",".join(names), "--dump", dump, config=config
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        rows = {}
        for line in dump.read_text().splitlines():
            name, mode, geometry, star, extraction = line.split("\t")
            rows[name] = {
                "mode": mode,
                "geometry": geometry,
                "star": star,
                "extraction": extraction,
            }
        return rows


class ResolverTest(ChemistryTestCase):
    def test_presets_exact(self):
        rows = self.resolved(list(EXPECTED))
        for name, expected in EXPECTED.items():
            with self.subTest(chemistry=name):
                self.assertEqual(rows[name], expected)

    def test_named_10x_versions_share_options(self):
        rows = self.resolved(["10X", "10Xv2", "10Xv3"])
        self.assertEqual(rows["10Xv2"]["geometry"], "cbStart=1;cbLen=16;umiStart=17;umiLen=10")
        self.assertEqual(rows["10Xv3"]["geometry"], "cbStart=1;cbLen=16;umiStart=17;umiLen=12")
        self.assertEqual(rows["10Xv3"]["star"], rows["10X"]["star"])
        self.assertEqual(
            rows["10Xv2"]["star"],
            rows["10X"]["star"].replace("--soloUMIlen 12", "--soloUMIlen 10"),
        )

    def test_aliases_and_legacy_10x_fallback(self):
        rows = self.resolved(["10x", "SmartSeq", "pipseq", "10X5prime"])
        self.assertEqual(sorted(rows), ["10X", "PIPseq", "Smart"])
        self.assertEqual(rows["10X"], EXPECTED["10X"])
        self.assertEqual(rows["Smart"], EXPECTED["Smart"])
        self.assertEqual(rows["PIPseq"], EXPECTED["PIPseq"])

    def test_unknown_chemistry_rejected(self):
        harness = self.write_harness("dump.nf", DUMP_HARNESS)
        result = self.run_nextflow(
            harness,
            "--names",
            "DropIn",
            "--dump",
            self.root / "dump.tsv",
        )
        output = result.stdout + result.stderr
        self.assertNotEqual(result.returncode, 0, output)
        self.assertIn("unknown chemistry 'DropIn'", output)

    def test_zero_serialized(self):
        rows = self.resolved(["10X", "ScaleBio"])
        self.assertIn("--soloBarcodeReadLength 0", rows["10X"]["star"])
        self.assertIn("--soloBarcodeReadLength 0", rows["ScaleBio"]["star"])
        self.assertIn("--bcStart 0", rows["10X"]["extraction"])

    def test_custom_map_override(self):
        config = self.root / "override.config"
        config.write_text(
            "params {\n"
            "    chemistries {\n"
            "        '10Xv2' {\n"
            "            geometry {\n"
            "                cbStart = 3\n"
            "                cbLen = 20\n"
            "                umiStart = 23\n"
            "                umiLen = 9\n"
            "            }\n"
            "        }\n"
            "    }\n"
            "}\n"
        )
        rows = self.resolved(["10Xv2", "10X"], config=config)
        self.assertEqual(rows["10Xv2"]["geometry"], "cbStart=3;cbLen=20;umiStart=23;umiLen=9")
        self.assertEqual(
            rows["10Xv2"]["star"],
            TENX_OPTIONS.replace("--soloCBstart 1", "--soloCBstart 3")
            .replace("--soloCBlen 16", "--soloCBlen 20")
            .replace("--soloUMIstart 17", "--soloUMIstart 23")
            .replace("--soloUMIlen 12", "--soloUMIlen 9"),
        )
        self.assertEqual(
            rows["10Xv2"]["extraction"],
            "--bcStart 2 --bcLength 20 --umiStart 22 --umiLength 9",
        )
        self.assertEqual(rows["10X"], EXPECTED["10X"])

    def cutadapt(self, name, config=None):
        harness = self.write_harness("cutadapt.nf", CUTADAPT_HARNESS)
        dump = self.root / "cutadapt.tsv"
        result = self.run_nextflow(
            harness, "--name", name, "--dump", dump, config=config
        )
        return result, dump

    def test_pipseq_cutadapt_defaults(self):
        result, dump = self.cutadapt("PIPseq")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(tuple(dump.read_text().rstrip("\n").split("\t")), PIPSEQ_CUTADAPT)

    def test_chemistry_without_cutadapt_skips_passes(self):
        result, dump = self.cutadapt("10X")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(dump.read_text(), "\t\n")

    def test_pipseq_cutadapt_override(self):
        config = self.root / "cutadapt.config"
        config.write_text(
            "params {\n"
            "    chemistries {\n"
            "        PIPseq {\n"
            "            cutadapt {\n"
            "                polyA = ''\n"
            "            }\n"
            "        }\n"
            "    }\n"
            "}\n"
        )
        result, dump = self.cutadapt("PIPseq", config=config)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(
            tuple(dump.read_text().rstrip("\n").split("\t")), (PIPSEQ_CUTADAPT[0], "")
        )

    def test_unknown_cutadapt_pass_rejected(self):
        config = self.root / "badpass.config"
        config.write_text(
            "params {\n"
            "    chemistries {\n"
            "        PIPseq {\n"
            "            cutadapt {\n"
            "                polya = '-A A{15}'\n"
            "            }\n"
            "        }\n"
            "    }\n"
            "}\n"
        )
        result, _ = self.cutadapt("PIPseq", config=config)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("unknown pass 'polya'", result.stdout + result.stderr)

    def test_legacy_string_override(self):
        legacy = (
            "--soloType CB_UMI_Simple --soloBarcodeReadLength 0 --soloCBstart 3 "
            "--soloCBlen 20 --soloUMIstart 23 --soloUMIlen 9 --outFilterScoreMin 0 "
            "--soloCBwhitelist 3M-february-2018--v2.txt --soloCellFilter EmptyDrops_CR"
        )
        config = self.root / "legacy.config"
        config.write_text(f"params.star_10X = '{legacy}'\n")
        rows = self.resolved(["10X"], config=config)
        self.assertEqual(rows["10X"]["star"], legacy)
        self.assertEqual(rows["10X"]["geometry"], "cbStart=3;cbLen=20;umiStart=23;umiLen=9")
        self.assertEqual(
            rows["10X"]["extraction"],
            "--bcStart 2 --bcLength 20 --umiStart 22 --umiLength 9",
        )

    def test_legacy_closure_override(self):
        config = self.root / "closure.config"
        config.write_text(
            "params.star_pipseq = { cbLen, umiLen ->\n"
            "    \"--soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen ${cbLen} "
            "--soloUMIstart ${cbLen + 1} --soloUMIlen ${umiLen} --soloStrand Forward\"\n"
            "}\n"
        )
        rows = self.resolved(
            ["PIPseq"],
            config=config,
        )
        self.assertEqual(
            rows["PIPseq"]["star"],
            "--soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 24 "
            "--soloUMIstart 25 --soloUMIlen 12 --soloStrand Forward",
        )
        self.assertEqual(rows["PIPseq"]["geometry"], "cbStart=1;cbLen=24;umiStart=25;umiLen=12")

    def test_legacy_closure_override_uses_pipseq_lengths(self):
        config = self.root / "closure.config"
        config.write_text(
            "params {\n"
            "    star_pipseq = { cbLen, umiLen ->\n"
            "        \"--soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen ${cbLen} "
            "--soloUMIstart ${cbLen + 1} --soloUMIlen ${umiLen} --soloStrand Forward\"\n"
            "    }\n"
            "    pipseqCbLength = 20\n"
            "    pipseqUmiLength = 10\n"
            "}\n"
        )
        rows = self.resolved(["PIPseq"], config=config)
        self.assertEqual(
            rows["PIPseq"]["star"],
            "--soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 20 "
            "--soloUMIstart 21 --soloUMIlen 10 --soloStrand Forward",
        )
        self.assertEqual(rows["PIPseq"]["geometry"], "cbStart=1;cbLen=20;umiStart=21;umiLen=10")
        self.assertEqual(
            rows["PIPseq"]["extraction"],
            "--bcStart 0 --bcLength 20 --umiStart 20 --umiLength 10",
        )

    def test_pipseq_overrides(self):
        rows = self.resolved(
            ["PIPseq"], config=None
        )
        self.assertEqual(rows["PIPseq"], EXPECTED["PIPseq"])
        harness = self.write_harness("dump.nf", DUMP_HARNESS)
        dump = self.root / "dump_override.tsv"
        result = self.run_nextflow(
            harness,
            "--names",
            "PIPseq",
            "--dump",
            dump,
            "--pipseq_cb_length",
            "20",
            "--pipseq_umi_length",
            "10",
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        name, mode, geometry, star, extraction = dump.read_text().strip().split("\t")
        self.assertEqual(geometry, "cbStart=1;cbLen=20;umiStart=21;umiLen=10")
        self.assertIn("--soloCBlen 20", star)
        self.assertIn("--soloUMIstart 21", star)
        self.assertIn("--soloUMIlen 10", star)
        self.assertEqual(extraction, "--bcStart 0 --bcLength 20 --umiStart 20 --umiLength 10")

    def test_smart_extraction_rejected(self):
        rows = self.resolved(["Smart"])
        self.assertEqual(rows["Smart"]["geometry"], "none")
        self.assertTrue(rows["Smart"]["extraction"].startswith("ERROR: "))
        self.assertIn("no barcode/UMI geometry", rows["Smart"]["extraction"])

    def test_v4_aliases(self):
        rows = self.resolved(["10xv4", "10xv4ocm"])
        self.assertEqual(rows["10Xv4"], EXPECTED["10Xv4"])
        self.assertEqual(rows["10Xv4OCM"], EXPECTED["10Xv4OCM"])

    def test_unknown_ocm_name_does_not_fall_back_to_10x(self):
        harness = self.write_harness("dump.nf", DUMP_HARNESS)
        result = self.run_nextflow(harness, "--names", "10X-v4-OCM", "--dump", self.root / "dump.tsv")
        output = result.stdout + result.stderr
        self.assertNotEqual(result.returncode, 0, output)
        self.assertIn("unknown chemistry '10X-v4-OCM'", output)

    def test_ocm_lists_resolved_and_shipped(self):
        harness = self.write_harness("ocm.nf", OCM_LISTS_HARNESS)
        dump = self.root / "ocm.tsv"
        result = self.run_nextflow(harness, "--names", "10Xv4OCM,10Xv4,10X", "--dump", dump)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        rows = dict(line.split("\t") for line in dump.read_text().splitlines())
        self.assertEqual(rows["10Xv4"], "none")
        self.assertEqual(rows["10X"], "none")
        lists = dict(item.split("=") for item in rows["10Xv4OCM"].split(";"))
        self.assertEqual(sorted(lists), ["OB1", "OB2", "OB3", "OB4"])
        for ocm, relative in lists.items():
            path = REPO / "nextflow" / "conf" / relative
            self.assertTrue(path.is_file(), path)
            with gzip.open(path, "rt") as handle:
                first = handle.readline().strip()
            self.assertEqual(len(first), 16, path)

    def test_invalid_ocm_map_rejected(self):
        config = self.root / "badocm.config"
        config.write_text("params { chemistries { '10Xv4OCM' { ocm = [CMO301: 'x.txt'] } } }\n")
        harness = self.write_harness("ocm.nf", OCM_LISTS_HARNESS)
        result = self.run_nextflow(harness, "--names", "10Xv4OCM", "--dump", self.root / "o.tsv", config=config)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("invalid OCM barcode id 'CMO301'", result.stdout + result.stderr)


class OcmPlanTest(ChemistryTestCase):
    def plan(self, rows, *args):
        sheet = self.root / "sheet.csv"
        sheet.write_text("\n".join([OCM_SHEET_HEADER] + rows) + "\n")
        harness = self.write_harness("plan.nf", OCM_PLAN_HARNESS)
        dump = self.root / "plan.json"
        result = self.run_nextflow(harness, "--sheet", sheet, "--dump", dump, *args)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return json.loads(dump.read_text())

    def test_pools_grouped_by_gex_files(self):
        plan = self.plan(OCM_SHEET)
        self.assertEqual(list(plan["pools"]), ["OCMpool-Pool1", "OCMpool-Pool2"])
        pool = plan["pools"]["OCMpool-Pool1"]
        self.assertEqual(pool["chemistry"], "10Xv4OCM")
        self.assertEqual(pool["lead"], "A-x_ctrl_1")
        self.assertEqual(
            [(m["id"], m["ocm"]) for m in pool["members"]],
            [("A-x_ctrl_1", "OB1"), ("B_trt_1", "OB2"), ("C_trt_2", "OB4")],
        )
        self.assertEqual(pool["cellNumber"], "NA")
        self.assertEqual(plan["pools"]["OCMpool-Pool2"]["cellNumber"], "3000")
        self.assertEqual(
            plan["sampleToPool"],
            {
                "A-x_ctrl_1": "OCMpool-Pool1",
                "B_trt_1": "OCMpool-Pool1",
                "C_trt_2": "OCMpool-Pool1",
                "D_ctrl_1": "OCMpool-Pool2",
            },
        )

    def test_multi_samples_section(self):
        plan = self.plan(OCM_SHEET)
        self.assertEqual(
            plan["pools"]["OCMpool-Pool1"]["samples"].splitlines(),
            [
                "[samples]",
                "sample_id,ocm_barcode_ids,expect_cells,force_cells",
                "A-x_ctrl_1,OB1,,5000",
                "B_trt_1,OB2,4000,",
                "C_trt_2,OB4,,",
            ],
        )
        self.assertEqual(
            plan["pools"]["OCMpool-Pool2"]["samples"].splitlines(),
            ["[samples]", "sample_id,ocm_barcode_ids,expect_cells", "D_ctrl_1,OB1,3000"],
        )

    def test_pool_total_cells(self):
        rows = [r.replace(",NA,10Xv4OCM,OB4", ",1000,10Xv4OCM,OB4") for r in OCM_SHEET]
        plan = self.plan(rows)
        self.assertEqual(plan["pools"]["OCMpool-Pool1"]["cellNumber"], "10000")

    def test_pool_name_collision_gets_suffix(self):
        rows = OCM_SHEET[:-1] + ["D,ctrl,1,1,GEX,/e/Pool1_R1.fastq.gz,/e/Pool1_R2.fastq.gz,3000,10Xv4OCM,OB1"]
        rows = [r for r in rows if "Pool2" not in r]
        plan = self.plan(rows)
        self.assertEqual(list(plan["pools"]), ["OCMpool-Pool1", "OCMpool-Pool1-2"])

    def test_undefined_ocm_barcode_rejected(self):
        rows = [r.replace(",OB4", ",OB5") for r in OCM_SHEET]
        self.assertIn("OCM barcode OB5 is not defined", self.plan(rows)["error"])

    def test_duplicate_ocm_barcode_rejected(self):
        rows = [r.replace(",OB4", ",OB2") for r in OCM_SHEET]
        self.assertIn("share OCM barcode OB2", self.plan(rows)["error"])

    def test_ocm_barcode_on_plain_chemistry_rejected(self):
        rows = OCM_SHEET + ["F,ctrl,1,1,GEX,/d/f_R1.fastq.gz,/d/f_R2.fastq.gz,NA,10Xv3,OB1"]
        self.assertIn("is not an OCM chemistry", self.plan(rows)["error"])

    def test_missing_ocm_barcode_rejected(self):
        rows = OCM_SHEET + ["F,ctrl,1,1,GEX,/d/f_R1.fastq.gz,/d/f_R2.fastq.gz,NA,10Xv4OCM,"]
        self.assertIn("has no OCM barcode id", self.plan(rows)["error"])

    def test_partially_shared_files_rejected(self):
        rows = [r for r in OCM_SHEET if not (r.startswith("C,") and "L002" in r)]
        self.assertIn("must list the same files", self.plan(rows)["error"])

    def test_cellranger_ids_checked(self):
        rows = [r.replace("A_x,", "A.x,") for r in OCM_SHEET]
        self.assertNotIn("error", self.plan(rows))
        plan = self.plan(rows, "--cellranger_ids", "true")
        self.assertIn("'A.x_ctrl_1' is not a valid Cell Ranger sample id", plan["error"])

    def test_precomputed_cellranger_row_rejected(self):
        rows = OCM_SHEET + ["F,ctrl,1,1,CellRanger,/d/precomputed,,NA,10Xv4OCM,OB3"]
        self.assertIn("precomputed CellRanger libraries are not supported for OCM pools", self.plan(rows)["error"])


class ProcessTest(ChemistryTestCase):
    def setUp(self):
        super().setUp()
        self.bindir = self.root / "bin"
        self.bindir.mkdir()
        for name, content in (
            ("STAR", STAR_STUB),
            ("samtools", SAMTOOLS_STUB),
        ):
            stub = self.bindir / name
            stub.write_text(content)
            stub.chmod(0o755)
        self.index = self.root / "index"
        self.index.mkdir()
        for name in ("S1_R1.fastq.gz", "S1_R2.fastq.gz"):
            (self.root / name).write_text("stub\n")

    def run_processes(self, chemistry, *args, config=None):
        harness = self.write_harness("process.nf", PROCESS_HARNESS)
        env = dict(os.environ)
        env["PATH"] = f"{self.bindir}{os.pathsep}{env.get('PATH', '')}"
        result = self.run_nextflow(
            harness,
            "--chemistry",
            chemistry,
            "--r1",
            self.root / "S1_R1.fastq.gz",
            "--r2",
            self.root / "S1_R2.fastq.gz",
            "--idx",
            self.index,
            *args,
            config=config,
            env=env,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        scripts = {}
        for path in sorted((self.root / "work").rglob(".command.sh")):
            text = path.read_text()
            if "STAR " in text:
                scripts["star"] = text
        self.assertEqual(sorted(scripts), ["star"], scripts)
        return scripts

    def test_custom_override_geometry(self):
        config = self.root / "override.config"
        config.write_text(
            "params {\n"
            "    chemistries {\n"
            "        '10Xv2' {\n"
            "            geometry {\n"
            "                cbStart = 3\n"
            "                cbLen = 20\n"
            "                umiStart = 23\n"
            "                umiLen = 9\n"
            "            }\n"
            "        }\n"
            "    }\n"
            "}\n"
        )
        scripts = self.run_processes("10Xv2", config=config)
        self.assertIn(
            "--soloCBstart 3 --soloCBlen 20 --soloUMIstart 23 --soloUMIlen 9",
            scripts["star"],
        )

    def test_scalebio_read_orientation(self):
        scripts = self.run_processes("ScaleBio")
        self.assertIn("--soloFeatures GeneFull_Ex50pAS", scripts["star"])
        self.assertIn("--soloCBlen 29", scripts["star"])
        self.assertNotIn("--soloBarcodeMate", scripts["star"])
        self.assertIn(
            "--readFilesIn <(cat S1_R1.fastq.gz) <(cat S1_R2.fastq.gz)",
            scripts["star"],
        )

    def test_default_read_orientation(self):
        scripts = self.run_processes("10X")
        self.assertIn(
            "--readFilesIn <(cat S1_R2.fastq.gz) <(cat S1_R1.fastq.gz)",
            scripts["star"],
        )

    def test_pipseq_override_no_drift(self):
        scripts = self.run_processes(
            "PIPseq", "--pipseq_cb_length", "20", "--pipseq_umi_length", "10"
        )
        self.assertIn("--soloCBlen 20", scripts["star"])
        self.assertIn("--soloUMIstart 21", scripts["star"])
        self.assertIn("--soloUMIlen 10", scripts["star"])

    def test_ocm_pool_uses_ocm_whitelist(self):
        whitelist = self.root / "ocm_whitelist.txt"
        whitelist.write_text("AAAAAAAGTAAAAAAA\n")
        scripts = self.run_processes("10Xv4OCM", "--wl", whitelist, "--cells_expected", "9000")
        self.assertIn("--soloCBwhitelist ocm_whitelist.txt", scripts["star"])
        self.assertIn("--soloCBlen 16", scripts["star"])
        self.assertIn("--soloUMIlen 12", scripts["star"])
        self.assertIn("--soloCellFilter EmptyDrops_CR 9000 0.99 10", scripts["star"])
        self.assertIn(
            "--readFilesIn <(cat S1_R2.fastq.gz) <(cat S1_R1.fastq.gz)",
            scripts["star"],
        )


if __name__ == "__main__":
    unittest.main()
