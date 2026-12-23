#!/usr/bin/env python3
"""Lists the genes inside each flagged region and in the flanking sequence either side.

Joins result files back to the per-genome annotation. Flanks stop at a record edge.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

ANNOT_SUFFIX = "_prot_orfed_cleaned_b_diamond_filtered.tsv"
RESULT_SUFFIX = "_output.tsv"

# <orf id>|<start>|<stop>|<strand>|ID=...
ORF_FIELD = re.compile(r"^(?P<orf>[^|]+)\|(?P<start>\d+)\|(?P<stop>\d+)\|(?P<strand>-?\d+)\|")
# An ORF id is the record name plus an index.
ORF_INDEX = re.compile(r"^(?P<record>.+)_(?P<n>\d+)$")


def record_of(orf_id: str) -> str:
    m = ORF_INDEX.match(orf_id.strip())
    return m.group("record") if m else orf_id.strip()


def index_annotations(roots: list[Path]) -> dict[str, Path]:
    """Genome unit -> its annotation TSV. A later root wins on collision."""
    out: dict[str, Path] = {}
    for root in roots:
        if not root.is_dir():
            raise SystemExit("ERROR: annotation source is not a directory: %s" % root)
        for chunk in sorted(p for p in root.iterdir() if p.is_dir()):
            d = chunk / "annotated"
            if not d.is_dir():
                continue
            for f in d.glob("*%s" % ANNOT_SUFFIX):
                out[f.name[: -len(ANNOT_SUFFIX)]] = f
    return out


def load_orfs(path: Path) -> dict[str, list[dict]]:
    """Record -> ORFs sorted by start."""
    by_record: dict[str, list[dict]] = defaultdict(list)
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            m = ORF_FIELD.match(parts[0])
            if not m:
                continue
            hit = parts[1].strip()
            acc, _, name = hit.partition(" ")
            orf = m.group("orf")
            by_record[record_of(orf)].append({
                "orf_id": orf,
                "start": int(m.group("start")),
                "stop": int(m.group("stop")),
                "strand": m.group("strand"),
                "protein_id": acc,
                "protein_name": name.strip(),
                "pct_id": parts[2].strip() if len(parts) > 2 else "",
                "pct_cov": parts[3].strip() if len(parts) > 3 else "",
                "evalue": parts[4].strip() if len(parts) > 4 else "",
            })
    for v in by_record.values():
        v.sort(key=lambda r: r["start"])
    return by_record


def orf_id_of(row: dict, accession: str) -> str:
    """The row's ORF id, rebuilt from ORF No. when the column is absent."""
    orf = (row.get("ORF ID") or "").strip()
    if orf:
        return orf
    n = (row.get("ORF No.") or "").strip()
    return "%s_%s" % (accession, n) if n else ""


def is_core_row(row: dict) -> bool:
    flag = (row.get("Is Core") or "").strip()
    if flag:
        return flag == "1"
    return (row.get("Section") or "").strip().lower() == "core"


def regions_from_result(path: Path, family: str, accession: str) -> list[dict]:
    """One entry per reported region, with its bounds and its marker genes."""
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    grouped: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        grouped[(r.get("Region") or "").strip()].append(r)

    out = []
    for label, rs in grouped.items():
        starts, stops = [], []
        for r in rs:
            try:
                starts.append(int((r.get("Start") or "").strip()))
                stops.append(int((r.get("Stop") or "").strip()))
            except ValueError:
                continue
        if not starts:
            continue
        core_orfs = {orf_id_of(r, accession) for r in rs if is_core_row(r)}
        recs = {record_of(orf_id_of(r, accession))
                for r in rs if orf_id_of(r, accession)}
        out.append({
            "family": family,
            "region": label,
            "start": min(starts),
            "stop": max(stops),
            "core_orfs": core_orfs,
            "record": sorted(recs)[0] if recs else "",
            "n_records": len(recs),
        })
    out.sort(key=lambda r: r["start"])
    return out


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Proteins in each flagged region and its flanking windows."
    )
    ap.add_argument("--results", action="append", required=True,
                    help="results root laid out as <root>/<chunk>/RESULTS/<FAMILY>/; repeatable")
    ap.add_argument("--annotations", action="append", required=True,
                    help="root holding <chunk>/annotated/; repeatable")
    ap.add_argument("--out-dir", required=True, help="destination for the two TSVs")
    ap.add_argument("--flank-bp", type=int, default=5000,
                    help="flank to report either side of a region (default: 5000)")
    ap.add_argument("--per-accession-dir", default=None,
                    help="also write one TSV per accession, named <accession>.tsv, "
                         "holding every flagged region in that genome across families")
    args = ap.parse_args()

    results = [Path(p).resolve() for p in args.results]
    annots = [Path(p).resolve() for p in args.annotations]
    out_dir = Path(args.out_dir).resolve()
    flank = args.flank_bp
    if flank < 0:
        raise SystemExit("ERROR: --flank-bp cannot be negative")

    annot_index = index_annotations(annots)
    print("annotation files indexed: %d" % len(annot_index))

    orf_cache: dict[str, dict[str, list[dict]]] = {}
    long_rows, summary_rows = [], []
    missing_annot, multi_record = set(), []
    no_orfs = []
    # One result file per accession and family; the first chunk wins.
    seen_pairs: set[tuple[str, str]] = set()
    duplicate_files: list[tuple[str, str, str]] = []

    for root in results:
        if not root.is_dir():
            raise SystemExit("ERROR: results root is not a directory: %s" % root)
        for chunk in sorted(p for p in root.iterdir() if p.is_dir()):
            res = chunk / "RESULTS"
            if not res.is_dir():
                continue
            for fam_dir in sorted(p for p in res.iterdir() if p.is_dir()):
                family = fam_dir.name
                for f in sorted(fam_dir.glob("*%s" % RESULT_SUFFIX)):
                    acc = f.name[: -len("_%s%s" % (family, RESULT_SUFFIX))]
                    if (acc, family) in seen_pairs:
                        duplicate_files.append((acc, family, chunk.name))
                        continue
                    seen_pairs.add((acc, family))
                    regions = regions_from_result(f, family, acc)
                    if not regions:
                        continue
                    if acc not in annot_index:
                        missing_annot.add(acc)
                        continue
                    if acc not in orf_cache:
                        orf_cache[acc] = load_orfs(annot_index[acc])
                    by_record = orf_cache[acc]

                    for reg in regions:
                        if reg["n_records"] > 1:
                            multi_record.append((acc, family, reg["region"]))
                        orfs = by_record.get(reg["record"], [])
                        if not orfs and len(by_record) == 1:
                            # Single-record annotation whose record name differs
                            # from the file stem; match core genes by index.
                            only = next(iter(by_record))
                            idx = {ORF_INDEX.match(c).group("n")
                                   for c in reg["core_orfs"] if ORF_INDEX.match(c)}
                            reg["core_orfs"] = {"%s_%s" % (only, n) for n in idx}
                            reg["record"] = only
                            orfs = by_record[only]
                        if not orfs:
                            # Record named by the result rows is absent from
                            # the annotation.
                            no_orfs.append((acc, family, reg["region"], reg["record"]))
                            continue
                        # Furthest annotated gene stands in for the record end,
                        # since record lengths need the assembly.
                        rec_extent = max((o["stop"] for o in orfs), default=0)
                        lo = max(1, reg["start"] - flank)
                        hi = reg["stop"] + flank

                        counts = {"upstream": 0, "region": 0, "downstream": 0}
                        n_core = 0
                        core_ids: list[float] = []
                        flank_ids: list[float] = []
                        for o in orfs:
                            if o["stop"] < lo or o["start"] > hi:
                                continue
                            if o["stop"] < reg["start"]:
                                zone, dist = "upstream", reg["start"] - o["stop"]
                            elif o["start"] > reg["stop"]:
                                zone, dist = "downstream", o["start"] - reg["stop"]
                            else:
                                zone, dist = "region", 0
                            counts[zone] += 1
                            is_core = o["orf_id"] in reg["core_orfs"]
                            if is_core:
                                n_core += 1
                            try:
                                pid_val = float((o["pct_id"] or "").strip())
                            except ValueError:
                                pid_val = None
                            if pid_val is not None:
                                if is_core:
                                    core_ids.append(pid_val)
                                if zone != "region":
                                    flank_ids.append(pid_val)
                            long_rows.append({
                                "family": family,
                                "accession": acc,
                                "record": reg["record"],
                                "region": reg["region"],
                                "zone": zone,
                                "distance_to_region_bp": dist,
                                "orf_id": o["orf_id"],
                                "start": o["start"],
                                "stop": o["stop"],
                                "strand": o["strand"],
                                "is_core_marker": 1 if is_core else 0,
                                "protein_id": o["protein_id"],
                                "pct_id": o["pct_id"],
                                "pct_cov": o["pct_cov"],
                                "evalue": o["evalue"],
                                "protein_name": o["protein_name"],
                            })

                        def _med(xs):
                            xs = sorted(xs)
                            return round(xs[len(xs) // 2], 1) if xs else ""

                        core_med, flank_med = _med(core_ids), _med(flank_ids)
                        delta = (round(core_med - flank_med, 1)
                                 if core_med != "" and flank_med != "" else "")

                        summary_rows.append({
                            "family": family,
                            "accession": acc,
                            "record": reg["record"],
                            "region": reg["region"],
                            "core_median_id": core_med,
                            "flank_median_id": flank_med,
                            "core_minus_flank_id": delta,
                            "region_start": reg["start"],
                            "region_stop": reg["stop"],
                            "region_len_bp": reg["stop"] - reg["start"] + 1,
                            "flank_bp": flank,
                            "window_start": lo,
                            "window_stop": hi,
                            "upstream_truncated_at_record_start": 1 if reg["start"] - flank < 1 else 0,
                            "downstream_beyond_last_annotated_gene": 1 if hi > rec_extent else 0,
                            "n_core_markers": n_core,
                            "n_genes_in_region": counts["region"],
                            "n_genes_upstream": counts["upstream"],
                            "n_genes_downstream": counts["downstream"],
                        })

    out_dir.mkdir(parents=True, exist_ok=True)
    long_path = out_dir / "region_neighbourhood_proteins.tsv"
    sum_path = out_dir / "region_neighbourhood_summary.tsv"

    long_rows.sort(key=lambda r: (r["family"], r["accession"], r["region"], r["start"]))
    summary_rows.sort(key=lambda r: (r["family"], r["accession"], r["region_start"]))

    with long_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(long_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(long_rows)
    with sum_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(summary_rows)

    if args.per_accession_dir:
        per_dir = Path(args.per_accession_dir).resolve()
        per_dir.mkdir(parents=True, exist_ok=True)
        grouped: dict[str, list[dict]] = defaultdict(list)
        for r in long_rows:
            grouped[r["accession"]].append(r)
        for acc, rows in grouped.items():
            rows.sort(key=lambda r: (r["family"], r["region"], r["start"]))
            # A file name has to survive a filesystem; accessions contain dots,
            # which are fine, but a record-derived name may not be.
            safe = re.sub(r"[^A-Za-z0-9._-]+", "_", acc)
            with (per_dir / ("%s.tsv" % safe)).open(
                    "w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=list(long_rows[0].keys()),
                                   delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
        print("per-accession files: %d in %s" % (len(grouped), per_dir))

    print("regions:        %d" % len(summary_rows))
    print("protein rows:   %d" % len(long_rows))
    print("  in region:    %d" % sum(1 for r in long_rows if r["zone"] == "region"))
    print("  upstream:     %d" % sum(1 for r in long_rows if r["zone"] == "upstream"))
    print("  downstream:   %d" % sum(1 for r in long_rows if r["zone"] == "downstream"))
    print("wrote %s" % long_path)
    print("wrote %s" % sum_path)

    if duplicate_files:
        print()
        print("NOTE: %d result file(s) skipped as a repeat of an accession and "
              "family already reported from an earlier chunk:" % len(duplicate_files))
        for a, f, c in duplicate_files[:10]:
            print("   %s %s (chunk %s)" % (a, f, c))
    if missing_annot:
        print()
        print("WARNING: no annotation file for %d flagged accessions, skipped:"
              % len(missing_annot))
        for a in sorted(missing_annot)[:10]:
            print("   %s" % a)
    if multi_record:
        print()
        print("WARNING: %d regions span more than one record; the first was used:"
              % len(multi_record))
        for a, f, r in multi_record[:10]:
            print("   %s %s %s" % (a, f, r))
    if no_orfs:
        print()
        print("WARNING: %d regions name a record absent from the annotation, skipped:"
              % len(no_orfs))
        for a, f, r, rec in no_orfs[:10]:
            print("   %s %s %s (record %r)" % (a, f, r, rec))


if __name__ == "__main__":
    main()
