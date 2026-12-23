#!/usr/bin/env python3
"""Collects the non-empty result files from a screen and tabulates them.

Reads <root>/<chunk>/RESULTS/<FAMILY>/ and writes per-accession and per-family tables.
"""

from pathlib import Path
import csv
import argparse
from collections import defaultdict

def accession_from_filename(filename: str, family: str) -> str:
    suffix = f"_{family}_output.tsv"
    if filename.endswith(suffix):
        return filename[:-len(suffix)]
    return filename.replace("_output.tsv", "")


def count_data_rows(path: Path) -> int:
    """Number of data rows in a result TSV, excluding the header.

    Emptiness is decided by row count rather than file size so that adding or
    renaming a column cannot change which files count as hits.
    """
    with path.open("r", newline="", encoding="utf-8", errors="replace") as fh:
        return sum(1 for _ in csv.DictReader(fh, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(
        description="Collect non-empty SaPhARI result files and summarize flags by accession/family."
    )
    parser.add_argument(
        "root",
        help="Results root laid out <root>/<chunk>/RESULTS/<FAMILY>/"
    )
    parser.add_argument(
        "--min-rows",
        type=int,
        default=1,
        help=(
            "Minimum number of data rows for a result file to count as a hit. "
            "Default: 1 (any gene reported)."
        )
    )
    parser.add_argument(
        "--outdir",
        default="compiled_flags",
        help="Output directory for summary files"
    )
    parser.add_argument(
        "--batches",
        nargs="+",
        default=None,
        help=(
            "Only compile these batch folders under root (e.g. 012, or "
            "001 002 ... to keep the phage negative set separate). "
            "Default: every batch folder."
        )
    )
    parser.add_argument(
        "--accessions",
        default=None,
        help=(
            "File with one accession per line; only these are compiled. "
            "Listed accessions with no result files in any batch are written "
            "to missing_from_results.txt. Default: every accession found."
        )
    )
    args = parser.parse_args()

    keep = None
    if args.accessions:
        with open(args.accessions, encoding="utf-8") as fh:
            keep = {line.split()[0] for line in fh if line.strip()}

    root = Path(args.root).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    family_hits = defaultdict(list)
    accession_to_families = defaultdict(set)
    accession_to_files = defaultdict(list)
    # every accession with a result file, hit or not, so a listed genome that
    # was never run can be told apart from one that ran and was not flagged
    seen = set()

    batch_dirs = sorted(p for p in root.iterdir() if p.is_dir())
    if args.batches:
        missing = sorted(set(args.batches) - {p.name for p in batch_dirs})
        if missing:
            parser.error(f"batch folder(s) not found under {root}: {', '.join(missing)}")
        batch_dirs = [p for p in batch_dirs if p.name in args.batches]

    # expected structure: root/<batch>/RESULTS/<FAMILY>/*.tsv
    for batch_dir in batch_dirs:
        results_dir = batch_dir / "RESULTS"
        if not results_dir.is_dir():
            continue

        for family_dir in sorted(p for p in results_dir.iterdir() if p.is_dir()):
            family = family_dir.name

            for tsv in sorted(family_dir.glob("*_output.tsv")):
                acc = accession_from_filename(tsv.name, family)
                if keep is not None and acc not in keep:
                    continue
                seen.add(acc)

                n_rows = count_data_rows(tsv)
                if n_rows < args.min_rows:
                    continue

                family_hits[family].append({
                    "accession": acc,
                    "batch": batch_dir.name,
                    "family": family,
                    "file": str(tsv),
                    "n_rows": n_rows,
                })

                accession_to_families[acc].add(family)
                accession_to_files[acc].append({
                    "family": family,
                    "batch": batch_dir.name,
                    "file": str(tsv),
                    "n_rows": n_rows,
                })

    # 1) one row per flagged file
    all_flagged_file = outdir / "all_flagged_files.tsv"
    with all_flagged_file.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "family", "batch", "n_rows", "file"])
        for family in sorted(family_hits):
            for row in sorted(family_hits[family], key=lambda x: (x["accession"], x["batch"], x["file"])):
                writer.writerow([
                    row["accession"],
                    row["family"],
                    row["batch"],
                    row["n_rows"],
                    row["file"]
                ])

    # 2) one row per accession with all families
    accession_summary_file = outdir / "accession_family_summary.tsv"
    with accession_summary_file.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "n_families", "families"])
        for acc in sorted(accession_to_families):
            fams = sorted(accession_to_families[acc])
            writer.writerow([acc, len(fams), ",".join(fams)])

    # 3) only multi-family hits
    multi_file = outdir / "multi_family_hits.tsv"
    with multi_file.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "n_families", "families"])
        for acc in sorted(accession_to_families):
            fams = sorted(accession_to_families[acc])
            if len(fams) > 1:
                writer.writerow([acc, len(fams), ",".join(fams)])

    # 4) family-specific accession lists
    family_lists_dir = outdir / "family_lists"
    family_lists_dir.mkdir(exist_ok=True)
    # Only families with hits get a list, so a list left by an earlier run into
    # the same outdir would otherwise survive and report stale hits.
    for stale in family_lists_dir.glob("*_accessions.txt"):
        stale.unlink()

    for family in sorted(family_hits):
        fam_file = family_lists_dir / f"{family}_accessions.txt"
        accessions = sorted({row["accession"] for row in family_hits[family]})
        with fam_file.open("w") as f:
            for acc in accessions:
                f.write(acc + "\n")

    # 5) detailed per-accession breakdown
    detailed_file = outdir / "accession_detailed_breakdown.tsv"
    with detailed_file.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "family", "batch", "n_rows", "file"])
        for acc in sorted(accession_to_files):
            for row in sorted(accession_to_files[acc], key=lambda x: (x["family"], x["batch"], x["file"])):
                writer.writerow([
                    acc,
                    row["family"],
                    row["batch"],
                    row["n_rows"],
                    row["file"]
                ])

    # 6) quick stats
    stats_file = outdir / "summary_stats.txt"
    with stats_file.open("w") as f:
        # once per accession: a genome annotated in two batches has two files
        total_flagged_files = sum(len({row["accession"] for row in v})
                                  for v in family_hits.values())
        duplicate_files = sum(len(v) - len({row["accession"] for row in v})
                              for v in family_hits.values())
        total_unique_accessions = len(accession_to_families)
        total_multi = sum(1 for v in accession_to_families.values() if len(v) > 1)

        f.write(f"Root: {root}\n")
        f.write(f"Batches: {' '.join(p.name for p in batch_dirs)}\n")
        if keep is not None:
            missing = sorted(keep - seen)
            with (outdir / "missing_from_results.txt").open("w") as mf:
                mf.writelines(acc + "\n" for acc in missing)
            f.write(f"Accession list: {Path(args.accessions).resolve()} ({len(keep)} accessions)\n")
            f.write(f"Listed accessions with results: {len(seen)}\n")
            f.write(f"Listed accessions with no results: {len(missing)} "
                    f"(see missing_from_results.txt)\n")
        f.write(f"Accessions with results: {len(seen)}\n")
        f.write(f"Min rows: {args.min_rows}\n")
        f.write(f"Total flagged files: {total_flagged_files}\n")
        if duplicate_files:
            f.write(f"Duplicate result files from multi-batch genomes "
                    f"(excluded from the count above): {duplicate_files}\n")
        f.write(f"Total unique flagged accessions: {total_unique_accessions}\n")
        f.write(f"Accessions flagged in multiple families: {total_multi}\n\n")

        f.write("Per-family unique accession counts:\n")
        for family in sorted(family_hits):
            count = len({row['accession'] for row in family_hits[family]})
            f.write(f"{family}\t{count}\n")

    print(f"Done. Output written to: {outdir}")
    print(f"Main files:")
    print(f"  {all_flagged_file}")
    print(f"  {accession_summary_file}")
    print(f"  {multi_file}")
    print(f"  {detailed_file}")
    print(f"  {stats_file}")

if __name__ == "__main__":
    main()
