#!/usr/bin/env python3
"""
Split a pooled 10x On-Chip Multiplexing (OCM) count matrix into one matrix per sample.

A pooled OCM GEM well holds up to four samples. Each sample is tagged with one OCM barcode
(OB1-OB4), which 10x encodes in the cell barcode itself, so every cell barcode belongs to the
inclusion list of exactly one OCM barcode. This script assigns every barcode (column) of a
MatrixMarket feature-barcode matrix (STARsolo or Cell Ranger layout) to the sample whose list
contains it and writes one gzipped matrix directory per sample:

    <outdir>/<sample>/<sample>_raw_feature_bc_matrix/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}
    <outdir>/<sample>/<sample>_filtered_feature_bc_matrix/...      (only with --filtered)

Barcodes keep their original spelling (a Cell Ranger "-1" suffix is ignored for the lookup only)
and their original column order. Barcodes that are in no member list (unused OCM barcodes,
barcodes outside the inclusion lists) are dropped and reported as "unassigned" in the summary.
"""

import argparse
import gzip
import logging
import os
import re
import shutil
import sys
import tempfile
from array import array
from pathlib import Path

logger = logging.getLogger("splitOcmMatrix")

SUFFIX = re.compile(r"-\d+$")
UNASSIGNED = -1


def open_text(path, mode="rt"):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode)
    return open(path, mode)


def find_file(directory, names):
    for name in names:
        for candidate in (directory / f"{name}.gz", directory / name):
            if candidate.is_file():
                return candidate
    raise SystemExit(f"ERROR: none of {', '.join(names)} (.gz) found in {directory}")


def load_lists(members):
    """Map every barcode of every member list to the member index."""
    owner = {}
    for index, (sample, ocm, path) in enumerate(members):
        count = 0
        with open_text(path) as handle:
            for line in handle:
                barcode = line.strip()
                if not barcode:
                    continue
                previous = owner.get(barcode)
                if previous is not None and previous != index:
                    raise SystemExit(
                        f"ERROR: barcode {barcode} is listed for {members[previous][1]} and {ocm}, "
                        "OCM inclusion lists must not overlap"
                    )
                owner[barcode] = index
                count += 1
        if count == 0:
            raise SystemExit(f"ERROR: inclusion list {path} of {ocm} is empty")
        logger.info("%s (%s): %d barcodes in %s", sample, ocm, count, path)
    return owner


def split_matrix(kind, matrix_dir, members, owner, outdir, summary_rows):
    matrix_dir = Path(matrix_dir)
    barcodes_path = find_file(matrix_dir, ("barcodes.tsv",))
    features_path = find_file(matrix_dir, ("features.tsv", "genes.tsv"))
    matrix_path = find_file(matrix_dir, ("matrix.mtx",))

    # Column -> member, new 1-based column index within that member.
    column_owner = array("b")
    column_new = array("l")
    member_barcodes = [[] for _ in members]
    unassigned_barcodes = 0
    with open_text(barcodes_path) as handle:
        for line in handle:
            barcode = line.rstrip("\n")
            index = owner.get(SUFFIX.sub("", barcode.split("\t")[0]), UNASSIGNED)
            column_owner.append(index)
            if index == UNASSIGNED:
                column_new.append(0)
                unassigned_barcodes += 1
            else:
                member_barcodes[index].append(barcode)
                column_new.append(len(member_barcodes[index]))

    targets = []
    for (sample, _, _), _barcodes in zip(members, member_barcodes):
        target = outdir / sample / f"{sample}_{kind}_feature_bc_matrix"
        target.mkdir(parents=True)
        targets.append(target)

    header = []
    entries = [0] * len(members)
    counts = [0] * len(members)
    unassigned_entries = 0
    unassigned_counts = 0
    with tempfile.TemporaryDirectory(dir=outdir) as scratch:
        bodies = [open(Path(scratch) / f"{index}.body", "w") for index in range(len(members))]
        try:
            with open_text(matrix_path) as handle:
                dims = None
                for line in handle:
                    if dims is None:
                        if line.startswith("%"):
                            header.append(line.rstrip("\n"))
                            continue
                        dims = [int(x) for x in line.split()]
                        if len(dims) != 3:
                            raise SystemExit(f"ERROR: malformed dimension line in {matrix_path}: {line.strip()}")
                        if dims[1] != len(column_owner):
                            raise SystemExit(
                                f"ERROR: {matrix_path} has {dims[1]} columns but {barcodes_path} lists "
                                f"{len(column_owner)} barcodes"
                            )
                        continue
                    fields = line.split()
                    if not fields:
                        continue
                    column = int(fields[1])
                    if column < 1 or column > len(column_owner):
                        raise SystemExit(f"ERROR: column {column} out of range in {matrix_path}")
                    index = column_owner[column - 1]
                    value = float(fields[2]) if len(fields) > 2 else 1.0
                    if index == UNASSIGNED:
                        unassigned_entries += 1
                        unassigned_counts += value
                        continue
                    bodies[index].write(f"{fields[0]} {column_new[column - 1]} {' '.join(fields[2:])}".rstrip() + "\n")
                    entries[index] += 1
                    counts[index] += value
            if dims is None:
                raise SystemExit(f"ERROR: {matrix_path} has no dimension line")
        finally:
            for body in bodies:
                body.close()

        if not header or not header[0].startswith("%%MatrixMarket"):
            header.insert(0, "%%MatrixMarket matrix coordinate integer general")
        for index, target in enumerate(targets):
            with gzip.open(target / "matrix.mtx.gz", "wt") as out:
                for line in header:
                    out.write(line + "\n")
                out.write(f"{dims[0]} {len(member_barcodes[index])} {entries[index]}\n")
                with open(Path(scratch) / f"{index}.body") as body:
                    shutil.copyfileobj(body, out)
            with gzip.open(target / "barcodes.tsv.gz", "wt") as out:
                for barcode in member_barcodes[index]:
                    out.write(barcode + "\n")
            with open_text(features_path) as source, gzip.open(target / "features.tsv.gz", "wt") as out:
                shutil.copyfileobj(source, out)

    for index, (sample, ocm, _) in enumerate(members):
        summary_rows.append([kind, sample, ocm, len(member_barcodes[index]), entries[index], format_count(counts[index])])
        if not member_barcodes[index]:
            logger.warning("%s matrix: sample %s (%s) has no barcodes", kind, sample, ocm)
        else:
            logger.info("%s matrix: %s (%s) %d barcodes", kind, sample, ocm, len(member_barcodes[index]))
    summary_rows.append([kind, "unassigned", "NA", unassigned_barcodes, unassigned_entries, format_count(unassigned_counts)])


def format_count(value):
    return str(int(value)) if float(value).is_integer() else f"{value:g}"


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--raw", required=True, type=Path, help="Pooled raw matrix directory (barcodes/features/matrix, optionally gzipped)")
    parser.add_argument("--filtered", type=Path, help="Pooled filtered matrix directory, split as well when given")
    parser.add_argument(
        "--member",
        nargs=3,
        action="append",
        required=True,
        metavar=("SAMPLE", "OCM", "LIST"),
        help="Sample id, its OCM barcode id (e.g. OB1) and the inclusion list of that OCM barcode; repeat per sample",
    )
    parser.add_argument("--outdir", required=True, type=Path, help="Output directory, one sub directory per sample")
    parser.add_argument("--summary", required=True, type=Path, help="TSV summary of barcodes, entries and counts per sample")
    parser.add_argument("-l", "--log-level", default="INFO", choices=("ERROR", "WARNING", "INFO", "DEBUG"))
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    logging.basicConfig(level=args.log_level, format="[%(levelname)s] %(message)s", stream=sys.stderr)

    members = [(sample, ocm, Path(path)) for sample, ocm, path in args.member]
    for position, name in ((0, "sample"), (1, "OCM barcode")):
        seen = set()
        for member in members:
            if member[position] in seen:
                raise SystemExit(f"ERROR: {name} {member[position]} is given more than once")
            seen.add(member[position])
    for sample, _, _ in members:
        if os.sep in sample or sample in ("", ".", ".."):
            raise SystemExit(f"ERROR: invalid sample id '{sample}'")
        if (args.outdir / sample).exists():
            raise SystemExit(f"ERROR: output {args.outdir / sample} already exists")
    args.outdir.mkdir(parents=True, exist_ok=True)

    owner = load_lists(members)
    summary_rows = []
    split_matrix("raw", args.raw, members, owner, args.outdir, summary_rows)
    if args.filtered is not None:
        split_matrix("filtered", args.filtered, members, owner, args.outdir, summary_rows)

    with open(args.summary, "w") as out:
        out.write("\t".join(["matrix", "sample", "ocm", "barcodes", "entries", "counts"]) + "\n")
        for row in summary_rows:
            out.write("\t".join(str(x) for x in row) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
