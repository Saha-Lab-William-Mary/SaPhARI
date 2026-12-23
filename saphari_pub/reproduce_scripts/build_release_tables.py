#!/usr/bin/env python3
"""Builds the per-region hits table and the flat per-family collection of result files.

Reads a results root laid out <root>/<chunk>/RESULTS/<FAMILY>/ and a taxonomy TSV.
"""

import argparse, csv, os, re, shutil, sys
from collections import defaultdict

FAMILIES = ["CFPICI", "EPIP", "MFMR", "P4", "PHANIE", "PICI"]
HITS_COLS = ["accession", "organism", "phylum", "class", "order", "family", "genus",
             "species", "target_group", "satellite_family", "region", "core_start",
             "core_end", "core_len_bp", "region_start", "region_end", "n_core_genes",
             "n_upstream_genes", "n_downstream_genes", "core_strand_plus",
             "core_strand_minus", "core_ORF_range", "overlap_class",
             "other_family_nearest", "other_family_gap_bp",
             "other_family_shared_core_genes", "chunk"]
PAIR_COLS = ["accession", "genus", "family_pair", "core_gap_bp", "shared_core_orfs", "class"]
# The phage set carries no taxonomy ranks; it reports the host-free phage length
# and the full organism description instead (the shipped 21-column schema).
PHAGE_HITS_COLS = (["accession", "organism", "phage_length_bp", "satellite_family", "region"]
                   + HITS_COLS[11:])
NEAR_KB = 50_000


def target_group(tax):
    if tax.get("genus") == "Acinetobacter":
        return "Acinetobacter"
    if tax.get("genus") == "Streptomyces":
        return "Streptomyces"
    if tax.get("family") == "Mycobacteriaceae":
        return "Mycobacteriaceae"
    return "other"


def discover(root):
    """-> {(accession, family): [(chunk, path), ...]}"""
    found = defaultdict(list)
    for dirpath, _d, filenames in os.walk(root):
        fam = os.path.basename(dirpath)
        if fam not in FAMILIES:
            continue
        parts = dirpath.rstrip("/").split("/")
        chunk = parts[-3] if len(parts) >= 3 and parts[-2] == "RESULTS" else ""
        for fn in sorted(filenames):
            suffix = f"_{fam}_output.tsv"
            if fn.endswith(suffix):
                found[(fn[: -len(suffix)], fam)].append((chunk, os.path.join(dirpath, fn)))
    for k in found:
        found[k].sort()
    return found


def read_regions(path):
    """-> {region_number: {...region facts...}} for one result file."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_region = defaultdict(list)
    for r in rows:
        by_region[r["Region"].strip()].append(r)
    out = {}
    for label, rs in by_region.items():
        m = re.search(r"REGION\s+(\d+)", label)
        if not m:
            sys.exit(f"cannot parse region label {label!r} in {path}")
        num = int(m.group(1))
        core = [r for r in rs if r["Section"] == "Core"]
        if not core:
            continue
        starts = [int(r["Start"]) for r in rs]
        stops = [int(r["Stop"]) for r in rs]
        c_start, c_end = min(int(r["Start"]) for r in core), max(int(r["Stop"]) for r in core)
        orfs = sorted(int(r["ORF No."]) for r in core)
        out[num] = {
            "region": num, "label": label,
            "core_start": c_start, "core_end": c_end,
            "core_len_bp": c_end - c_start + 1,
            "region_start": min(starts), "region_end": max(stops),
            "n_core_genes": len(core),
            "n_upstream_genes": sum(1 for r in rs if r["Section"] == "Upstream"),
            "n_downstream_genes": sum(1 for r in rs if r["Section"] == "Downstream"),
            "core_strand_plus": sum(1 for r in core if r["Strand"].strip() == "1"),
            "core_strand_minus": sum(1 for r in core if r["Strand"].strip() == "-1"),
            "core_ORF_range": f"{orfs[0]}-{orfs[-1]}",
            "core_orfs": set(orfs),
        }
    return out


def gap_bp(a, b):
    """Distance between the two cores; negative when they overlap."""
    return max(a["core_start"], b["core_start"]) - min(a["core_end"], b["core_end"])


def classify(gap, shared):
    if shared > 0 or gap <= 0:
        return "same locus"
    return "within 50 kb" if gap <= NEAR_KB else "separate (>50 kb)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-root", required=True)
    ap.add_argument("--taxonomy", required=True, help="taxonomy TSV from classify_accessions.py")
    ap.add_argument("--accessions", help="restrict to these accessions, one per line")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--mode", default="bacteria", choices=["bacteria", "phage"],
                    help="which hits_table schema to write")
    ap.add_argument("--phage-metadata",
                    help="headerless accession/length_bp/organism TSV, required for --mode phage")
    args = ap.parse_args()
    if args.mode == "phage" and not args.phage_metadata:
        sys.exit("--mode phage needs --phage-metadata")

    with open(args.taxonomy, newline="") as fh:
        tax = {r["accession"]: r for r in csv.DictReader(fh, delimiter="\t")}
    phage = {}
    if args.phage_metadata:
        with open(args.phage_metadata, newline="") as fh:
            for r in csv.reader(fh, delimiter="\t"):
                if len(r) >= 3:
                    phage[r[0]] = (r[1], r[2])
    keep = None
    if args.accessions:
        keep = {l.split()[0] for l in open(args.accessions) if l.strip()}

    found = discover(args.results_root)
    if not found:
        sys.exit(f"no per-genome result TSVs under {args.results_root}")

    # regions[accession][family] = {region_number: facts}; chunks per accession
    regions, chunks, copied = defaultdict(dict), defaultdict(set), defaultdict(list)
    for (acc, fam), entries in sorted(found.items()):
        if keep is not None and acc not in keep:
            continue
        chunk, path = entries[0]
        # A result file counts as a hit when it holds at least one data row.
        with open(path, newline="") as fh:
            has_hits = sum(1 for _ in csv.DictReader(fh, delimiter="\t")) > 0
        for c, _p in entries:
            if c:
                chunks[acc].add(c)
        if not has_hits:
            continue
        regions[acc][fam] = read_regions(path)
        copied[fam].append((acc, path))

    # flat per-family collection of the flagged result files
    coll = os.path.join(args.out_dir, "saphari_results")
    for fam, items in copied.items():
        d = os.path.join(coll, fam)
        os.makedirs(d, exist_ok=True)
        for acc, path in items:
            shutil.copy2(path, os.path.join(d, f"{acc}_{fam}_output.tsv"))

    hits, pairs = [], []
    for fam in FAMILIES:
        for acc in sorted(a for a in regions if fam in regions[a]):
            t = tax.get(acc, {})
            chunk = ",".join(sorted(chunks[acc]))
            fams = regions[acc]
            others = [(f2, r2) for f2 in sorted(fams) if f2 != fam for r2 in fams[f2].values()]
            for num in sorted(fams[fam]):
                r = fams[fam][num]
                if others:
                    # Nearest other-family region, then most shared core genes, then lowest region.
                    scored = [(gap_bp(r, r2), -len(r["core_orfs"] & r2["core_orfs"]),
                               f2, r2["region"], r2)
                              for f2, r2 in others]
                    gap, negshared, f2, _num, r2 = min(scored, key=lambda t: t[:4])
                    shared = -negshared
                    row_tail = [classify(gap, shared), f"{f2} R{r2['region']}", gap, shared]
                else:
                    row_tail = ["single family in genome", "", "", ""]
                if args.mode == "phage":
                    length, organism = phage.get(acc, ("", t.get("organism", "")))
                    head = [acc, organism, length, fam, num]
                else:
                    head = [acc, t.get("organism", ""), t.get("phylum", ""), t.get("class", ""),
                            t.get("order", ""), t.get("family", ""), t.get("genus", ""),
                            t.get("species", ""), target_group(t), fam, num]
                hits.append(head + [
                    r["core_start"], r["core_end"], r["core_len_bp"],
                    r["region_start"], r["region_end"], r["n_core_genes"],
                    r["n_upstream_genes"], r["n_downstream_genes"],
                    r["core_strand_plus"], r["core_strand_minus"],
                    r["core_ORF_range"]] + row_tail + [chunk])
    for acc in sorted(regions):
        t = tax.get(acc, {})
        fams = regions[acc]
        fam_list = sorted(fams)
        for i, fa in enumerate(fam_list):
            for fb in fam_list[i + 1:]:
                for ra in fams[fa].values():
                    for rb in fams[fb].values():
                        g = gap_bp(ra, rb)
                        s = len(ra["core_orfs"] & rb["core_orfs"])
                        pairs.append([acc, t.get("genus", ""), f"{fa}+{fb}", g, s, classify(g, s)])
    # within an accession and family pair, rows run from nearest to furthest
    pairs.sort(key=lambda r: (r[0], r[2], r[3], r[4]))

    os.makedirs(args.out_dir, exist_ok=True)
    hits_cols = PHAGE_HITS_COLS if args.mode == "phage" else HITS_COLS
    # LF line endings.
    for name, cols, rows in (("hits_table.tsv", hits_cols, hits),
                             ("multi_family_region_pairs.tsv", PAIR_COLS, pairs)):
        with open(os.path.join(args.out_dir, name), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(cols)
            w.writerows(rows)
        print(f"{name}: {len(rows)} rows")
    print(f"saphari_results/: " + ", ".join(f"{f} {len(v)}" for f, v in sorted(copied.items())))


if __name__ == "__main__":
    main()
