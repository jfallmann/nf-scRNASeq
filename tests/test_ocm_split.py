#!/usr/bin/env python3
"""Tests for docker/scripts/python/splitOcmMatrix.py (10x On-Chip Multiplexing demultiplexing)."""

import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRIPT = REPO / "docker" / "scripts" / "python" / "splitOcmMatrix.py"

# Tiny inclusion lists, the OCM barcode sits at 0-based offset 7 (length 2) like in the 10x lists.
LISTS = {
    "OB1": ["AAAAAAAGTAAAAAAA", "CCCCCCCGTCCCCCCC"],
    "OB2": ["AAAAAAACAAAAAAAA", "GGGGGGGCAGGGGGGG"],
    "OB3": ["TTTTTTTTCTTTTTTT"],
}
# Barcodes of the pooled matrix, in column order: OB2, OB1, unknown, OB1, OB3, OB2
POOL_BARCODES = [
    "AAAAAAACAAAAAAAA",
    "AAAAAAAGTAAAAAAA",
    "ACGTACGTACGTACGT",
    "CCCCCCCGTCCCCCCC",
    "TTTTTTTTCTTTTTTT",
    "GGGGGGGCAGGGGGGG",
]
FEATURES = ["G1\tGene1\tGene Expression", "G2\tGene2\tGene Expression", "G3\tGene3\tGene Expression"]
# (feature row, barcode column, value), 1-based
ENTRIES = [
    (1, 1, 5),
    (2, 1, 1),
    (1, 2, 3),
    (3, 3, 7),
    (2, 4, 2),
    (3, 5, 4),
    (1, 6, 9),
    (3, 6, 1),
]


def write_text(path, lines, compress):
    data = "".join(f"{line}\n" for line in lines)
    if compress:
        with gzip.open(path, "wt") as handle:
            handle.write(data)
    else:
        path.write_text(data)


def read_text(path):
    with gzip.open(path, "rt") as handle:
        return handle.read().splitlines()


def write_matrix(directory, barcodes, entries, compress=True, features_name="features.tsv", nrows=None, ncols=None):
    directory.mkdir(parents=True)
    suffix = ".gz" if compress else ""
    write_text(directory / f"barcodes.tsv{suffix}", barcodes, compress)
    write_text(directory / f"{features_name}{suffix}", FEATURES, compress)
    lines = [
        "%%MatrixMarket matrix coordinate integer general",
        "%metadata_json: {}",
        f"{nrows or len(FEATURES)} {ncols or len(barcodes)} {len(entries)}",
    ] + [f"{r} {c} {v}" for r, c, v in entries]
    write_text(directory / f"matrix.mtx{suffix}", lines, compress)


def parse_matrix(directory):
    lines = read_text(directory / "matrix.mtx.gz")
    header = [line for line in lines if line.startswith("%")]
    body = [line for line in lines if not line.startswith("%")]
    dims = tuple(int(x) for x in body[0].split())
    entries = [tuple(int(x) for x in line.split()) for line in body[1:]]
    return header, dims, entries


class SplitOcmTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.lists = {}
        for name, barcodes in LISTS.items():
            path = self.root / f"{name}_list.txt.gz"
            write_text(path, barcodes, compress=True)
            self.lists[name] = path

    def tearDown(self):
        self.tmp.cleanup()

    def run_split(self, *args, members=(("A_ctrl_1", "OB1"), ("B_trt_1", "OB2"))):
        command = [sys.executable, str(SCRIPT), "--outdir", str(self.root / "out"), "--summary", str(self.root / "summary.tsv")]
        for sample, ocm in members:
            command += ["--member", sample, ocm, str(self.lists[ocm])]
        command += [str(arg) for arg in args]
        return subprocess.run(command, capture_output=True, text=True)

    def test_raw_and_filtered_split_by_inclusion_list(self):
        write_matrix(self.root / "raw", POOL_BARCODES, ENTRIES)
        write_matrix(self.root / "filtered", POOL_BARCODES[:2], [e for e in ENTRIES if e[1] <= 2])
        result = self.run_split("--raw", self.root / "raw", "--filtered", self.root / "filtered")
        self.assertEqual(result.returncode, 0, result.stderr)

        a_raw = self.root / "out" / "A_ctrl_1" / "A_ctrl_1_raw_feature_bc_matrix"
        self.assertEqual(read_text(a_raw / "barcodes.tsv.gz"), ["AAAAAAAGTAAAAAAA", "CCCCCCCGTCCCCCCC"])
        self.assertEqual(read_text(a_raw / "features.tsv.gz"), FEATURES)
        header, dims, entries = parse_matrix(a_raw)
        self.assertEqual(header[0], "%%MatrixMarket matrix coordinate integer general")
        self.assertEqual(dims, (3, 2, 2))
        self.assertEqual(entries, [(1, 1, 3), (2, 2, 2)])

        b_raw = self.root / "out" / "B_trt_1" / "B_trt_1_raw_feature_bc_matrix"
        self.assertEqual(read_text(b_raw / "barcodes.tsv.gz"), ["AAAAAAACAAAAAAAA", "GGGGGGGCAGGGGGGG"])
        _, dims, entries = parse_matrix(b_raw)
        self.assertEqual(dims, (3, 2, 4))
        self.assertEqual(entries, [(1, 1, 5), (2, 1, 1), (1, 2, 9), (3, 2, 1)])

        a_filt = self.root / "out" / "A_ctrl_1" / "A_ctrl_1_filtered_feature_bc_matrix"
        self.assertEqual(read_text(a_filt / "barcodes.tsv.gz"), ["AAAAAAAGTAAAAAAA"])
        _, dims, entries = parse_matrix(a_filt)
        self.assertEqual(dims, (3, 1, 1))
        b_filt = self.root / "out" / "B_trt_1" / "B_trt_1_filtered_feature_bc_matrix"
        self.assertEqual(read_text(b_filt / "barcodes.tsv.gz"), ["AAAAAAACAAAAAAAA"])

        summary = (self.root / "summary.tsv").read_text().splitlines()
        self.assertEqual(summary[0].split("\t"), ["matrix", "sample", "ocm", "barcodes", "entries", "counts"])
        rows = {(r.split("\t")[0], r.split("\t")[1]): r.split("\t") for r in summary[1:]}
        self.assertEqual(rows[("raw", "A_ctrl_1")][3:], ["2", "2", "5"])
        self.assertEqual(rows[("raw", "B_trt_1")][3:], ["2", "4", "16"])
        # OB3 (not a member) and the unknown barcode are reported as unassigned
        self.assertEqual(rows[("raw", "unassigned")][3:], ["2", "2", "11"])
        self.assertEqual(rows[("filtered", "unassigned")][3:], ["0", "0", "0"])

    def test_raw_only_and_plain_text_input(self):
        write_matrix(self.root / "raw", POOL_BARCODES, ENTRIES, compress=False, features_name="genes.tsv")
        result = self.run_split("--raw", self.root / "raw")
        self.assertEqual(result.returncode, 0, result.stderr)
        sample = self.root / "out" / "A_ctrl_1"
        self.assertTrue((sample / "A_ctrl_1_raw_feature_bc_matrix" / "features.tsv.gz").is_file())
        self.assertFalse((sample / "A_ctrl_1_filtered_feature_bc_matrix").exists())

    def test_cellranger_suffix_kept(self):
        barcodes = [f"{bc}-1" for bc in POOL_BARCODES]
        write_matrix(self.root / "raw", barcodes, ENTRIES)
        result = self.run_split("--raw", self.root / "raw")
        self.assertEqual(result.returncode, 0, result.stderr)
        a_raw = self.root / "out" / "A_ctrl_1" / "A_ctrl_1_raw_feature_bc_matrix"
        self.assertEqual(read_text(a_raw / "barcodes.tsv.gz"), ["AAAAAAAGTAAAAAAA-1", "CCCCCCCGTCCCCCCC-1"])

    def test_sample_without_cells_gets_empty_matrix(self):
        write_matrix(self.root / "raw", POOL_BARCODES[:2], [e for e in ENTRIES if e[1] <= 2])
        result = self.run_split("--raw", self.root / "raw", members=(("A_ctrl_1", "OB1"), ("C_x_1", "OB3")))
        self.assertEqual(result.returncode, 0, result.stderr)
        c_raw = self.root / "out" / "C_x_1" / "C_x_1_raw_feature_bc_matrix"
        self.assertEqual(read_text(c_raw / "barcodes.tsv.gz"), [])
        _, dims, entries = parse_matrix(c_raw)
        self.assertEqual(dims, (3, 0, 0))
        self.assertIn("C_x_1", result.stderr)

    def test_duplicate_ocm_barcode_rejected(self):
        write_matrix(self.root / "raw", POOL_BARCODES, ENTRIES)
        result = self.run_split("--raw", self.root / "raw", members=(("A_ctrl_1", "OB1"), ("B_trt_1", "OB1")))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("OB1", result.stderr)

    def test_duplicate_sample_rejected(self):
        write_matrix(self.root / "raw", POOL_BARCODES, ENTRIES)
        result = self.run_split("--raw", self.root / "raw", members=(("A_ctrl_1", "OB1"), ("A_ctrl_1", "OB2")))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("A_ctrl_1", result.stderr)

    def test_overlapping_lists_rejected(self):
        write_text(self.lists["OB2"], LISTS["OB2"] + [LISTS["OB1"][0]], compress=True)
        write_matrix(self.root / "raw", POOL_BARCODES, ENTRIES)
        result = self.run_split("--raw", self.root / "raw")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("AAAAAAAGTAAAAAAA", result.stderr)

    def test_dimension_mismatch_rejected(self):
        write_matrix(self.root / "raw", POOL_BARCODES, ENTRIES, ncols=7)
        result = self.run_split("--raw", self.root / "raw")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("barcodes", result.stderr)

    def test_entry_out_of_range_rejected(self):
        write_matrix(self.root / "raw", POOL_BARCODES, ENTRIES + [(1, 9, 1)])
        result = self.run_split("--raw", self.root / "raw")
        self.assertNotEqual(result.returncode, 0)

    def test_existing_output_refused(self):
        write_matrix(self.root / "raw", POOL_BARCODES, ENTRIES)
        (self.root / "out" / "A_ctrl_1").mkdir(parents=True)
        result = self.run_split("--raw", self.root / "raw")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("exists", result.stderr)


if __name__ == "__main__":
    unittest.main()
