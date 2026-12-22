#!/usr/bin/env python3
"""Tests for the optional OCM column of docker/scripts/python/checkSampleSheet.py."""

import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CHECKER = REPO / "docker" / "scripts" / "python" / "checkSampleSheet.py"

HEADER = "SampleName,Condition,Replicate,Lane,LibraryType,R1,R2,CellNumber,Chemistry"
HEADER_OCM = HEADER + ",OCM"

# {d} is replaced by a temporary directory in which every referenced FASTQ is created
POOL = [
    "A,ctrl,1,1,GEX,{d}/pool_S1_L001_R1_001.fastq.gz,{d}/pool_S1_L001_R2_001.fastq.gz,5000,10Xv4OCM,OB1",
    "A,ctrl,1,2,GEX,{d}/pool_S1_L002_R1_001.fastq.gz,{d}/pool_S1_L002_R2_001.fastq.gz,5000,10Xv4OCM,OB1",
    "B,trt,1,1,GEX,{d}/pool_S1_L001_R1_001.fastq.gz,{d}/pool_S1_L001_R2_001.fastq.gz,4000,10Xv4OCM,OB2",
    "B,trt,1,2,GEX,{d}/pool_S1_L002_R1_001.fastq.gz,{d}/pool_S1_L002_R2_001.fastq.gz,4000,10Xv4OCM,OB2",
]


class SamplesheetOcmTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.data = self.root / "data"
        self.data.mkdir()
        (self.data / "cellranger_out").mkdir()

    def tearDown(self):
        self.tmp.cleanup()

    def check(self, header, rows):
        rows = [row.format(d=self.data) for row in rows]
        for row in rows:
            for field in row.split(","):
                if field.endswith(".fastq.gz") and not Path(field).exists():
                    with gzip.open(field, "wt") as handle:
                        handle.write("@r\nACGT\n+\nFFFF\n")
        sheet = self.root / "sheet.csv"
        sheet.write_text("\n".join([header] + rows) + "\n")
        return subprocess.run(
            [sys.executable, str(CHECKER), str(sheet)], capture_output=True, text=True, cwd=self.root
        )

    def assertValid(self, header, rows):
        result = self.check(header, rows)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def assertInvalid(self, header, rows, message):
        result = self.check(header, rows)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn(message, result.stdout + result.stderr)

    def test_sheet_without_ocm_column_still_valid(self):
        self.assertValid(HEADER, ["Day0,Day0,1,1,GEX,{d}/S2_R1.fastq.gz,{d}/S2_R2.fastq.gz,7500!,10X"])

    def test_ocm_pool_valid(self):
        self.assertValid(HEADER_OCM, POOL)

    def test_ocm_column_may_mix_with_other_chemistries(self):
        self.assertValid(
            HEADER_OCM,
            POOL
            + [
                "C,ctrl,1,1,GEX,{d}/c_R1.fastq.gz,{d}/c_R2.fastq.gz,NA,10Xv3,NA",
                "D,ctrl,1,1,GEX,{d}/d_R1.fastq.gz,{d}/d_R2.fastq.gz,NA,10Xv3,",
                "E,ctrl,1,1,CellRanger,{d}/cellranger_out,,NA,10Xv3,NA",
            ],
        )

    def test_lowercase_ocm_id_accepted(self):
        rows = [r.replace(",OB1", ",ob1") for r in POOL]
        self.assertValid(HEADER_OCM, rows)

    def test_ocm_chemistry_without_ocm_column_rejected(self):
        rows = [r.rsplit(",", 1)[0] for r in POOL]
        self.assertInvalid(HEADER, rows, "OCM column")

    def test_ocm_chemistry_without_ocm_value_rejected(self):
        rows = [POOL[0].replace(",OB1", ",NA")] + POOL[1:]
        self.assertInvalid(HEADER_OCM, rows, "requires an OCM barcode")

    def test_invalid_ocm_value_rejected(self):
        rows = [r.replace(",OB2", ",CMO302") for r in POOL]
        self.assertInvalid(HEADER_OCM, rows, "CMO302")

    def test_ocm_value_on_non_ocm_chemistry_rejected(self):
        self.assertInvalid(
            HEADER_OCM,
            ["C,ctrl,1,1,GEX,{d}/c_R1.fastq.gz,{d}/c_R2.fastq.gz,NA,10Xv3,OB1"],
            "only allowed for OCM chemistries",
        )

    def test_inconsistent_ocm_per_sample_rejected(self):
        rows = list(POOL)
        rows[1] = rows[1].replace(",OB1", ",OB3")
        self.assertInvalid(HEADER_OCM, rows, "mixes OCM barcodes")

    def test_duplicate_ocm_in_pool_rejected(self):
        rows = [r.replace(",OB2", ",OB1") for r in POOL]
        self.assertInvalid(HEADER_OCM, rows, "share OCM barcode OB1")

    def test_partially_shared_lanes_rejected(self):
        self.assertInvalid(HEADER_OCM, POOL[:3], "pool_S1_L001_R1_001.fastq.gz")

    def test_ocm_requires_paired_fastq(self):
        rows = [POOL[0].replace("{d}/pool_S1_L001_R2_001.fastq.gz", "")] + POOL[1:]
        self.assertInvalid(HEADER_OCM, rows, "R2")

    def test_ocm_precomputed_cellranger_rejected(self):
        rows = ["A,ctrl,1,1,CellRanger,{d}/cellranger_out,,NA,10Xv4OCM,OB1"]
        self.assertInvalid(HEADER_OCM, rows, "not supported for On-Chip Multiplexing")


if __name__ == "__main__":
    unittest.main()
