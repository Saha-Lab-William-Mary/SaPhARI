#!/usr/bin/env python3
"""Compares SaPhARI and SatelliteFinder calls locus by locus.

Writes one row per locus and a summary of agreement for the families both tools model.
"""

import argparse
import ast
import csv
import os
from collections import defaultdict

PAIRS = {"CFPICI": "cfPICI", "PICI": "PICI", "P4": "P4"}
SF_MODELS = ["cfPICI", "PICI", "P4", "PLE"]


def saphari_regions(flag_dir, accessions):
    regions = []
    # One flagged row per accession and family.
    seen = set()
    with open(os.path.join(flag_dir, "all_flagged_files.tsv")) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["accession"] not in accessions:
                continue
            key = (row["accession"], row["family"])
            if key in seen:
                continue
            seen.add(key)
            spans = defaultdict(list)
            with open(row["file"]) as rf:
                for r in csv.DictReader(rf, delimiter="\t"):
                    if r["Section"] == "Core":
                        spans[r["Region"]].append((int(r["Start"]), int(r["Stop"])))
            for name, coords in spans.items():
                regions.append({
                    "tool": "SaPhARI", "accession": row["accession"], "family": row["family"],
                    "id": name, "start": min(c[0] for c in coords),
                    "end": max(c[1] for c in coords), "type": "", "n_genes": len(coords),
                })
    return regions


def gene_coords(faa):
    # >NC-000913.3_00012 # 337 # 2799 # 1 # ID=...
    coords = {}
    with open(faa) as fh:
        for line in fh:
            if line.startswith(">"):
                f = line[1:].split(" # ")
                rec, n = f[0].rsplit("_", 1)
                coords[(rec, int(n))] = (int(f[1]), int(f[2]))
    return coords


def sf_satellites(work, accessions):
    sats, missing = [], []
    for acc in sorted(accessions):
        faa = os.path.join(work, "proteins", f"{acc}.faa")
        if not all(os.path.exists(os.path.join(work, "results", acc, m, ".done")) for m in SF_MODELS):
            missing.append(acc)
            continue
        coords = None
        for model in SF_MODELS:
            path = os.path.join(work, "results", acc, model, f"{model}_TestGalaxy.csv")
            if not os.path.exists(path):
                continue
            with open(path) as fh:
                for r in csv.DictReader(fh):
                    if coords is None:
                        coords = gene_coords(faa)
                    rec = r["genome"]
                    genes = [c[0] for c in ast.literal_eval(r["full_set_components"])]
                    pos = [coords[(rec, int(g))] for g in genes]
                    sats.append({
                        "tool": "SatelliteFinder", "accession": rec.replace("-", "_"),
                        "family": model, "id": r["set_id"],
                        "start": min(p[0] for p in pos), "end": max(p[1] for p in pos),
                        "type": r["full_type_set"], "n_genes": len(genes),
                    })
    return sats, missing


def gap(a, b):
    """bp between two spans; 0 if they overlap."""
    return max(0, max(a["start"], b["start"]) - min(a["end"], b["end"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--saphari", required=True, help="compiled_flags_* directory")
    ap.add_argument("--out", required=True)
    ap.add_argument("--near", type=int, default=10000,
                    help="spans within this many bp also count as the same locus")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    with open(os.path.join(a.work, "lists", "all_1000.txt")) as fh:
        accessions = {l.strip() for l in fh if l.strip()}
    sap = saphari_regions(a.saphari, accessions)
    sf, missing = sf_satellites(a.work, accessions)
    done = accessions - set(missing)
    sap = [r for r in sap if r["accession"] in done]  # compare like with like

    by_acc = defaultdict(list)
    for x in sf:
        by_acc[x["accession"]].append(x)
    sap_by_acc = defaultdict(list)
    for x in sap:
        sap_by_acc[x["accession"]].append(x)

    # One row per locus call, with its nearest partner(s) from the other tool.
    rows = []
    for x in sap + sf:
        others = by_acc[x["accession"]] if x["tool"] == "SaPhARI" else sap_by_acc[x["accession"]]
        hits = [o for o in others if gap(x, o) <= a.near]
        partner = PAIRS.get(x["family"]) if x["tool"] == "SaPhARI" else \
            next((k for k, v in PAIRS.items() if v == x["family"]), None)
        same = [o for o in hits if o["family"] == partner]
        rows.append({**x,
                     "same_family_overlap": ";".join(o["id"] + ("" if not o["type"] else f"[{o['type']}]")
                                                     for o in same if gap(x, o) == 0),
                     "same_family_near": ";".join(o["id"] for o in same if gap(x, o) > 0),
                     "other_family_overlap": ";".join(f"{o['family']}:{o['id']}" for o in hits
                                                      if o["family"] != partner and gap(x, o) == 0)})
    cols = ["tool", "accession", "family", "id", "type", "start", "end", "n_genes",
            "same_family_overlap", "same_family_near", "other_family_overlap"]
    with open(os.path.join(a.out, "loci.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r["accession"], r["start"])))

    lines = [f"Genomes compared: {len(done)} of {len(accessions)}"
             + (f" ({len(missing)} without complete SatelliteFinder results; see missing.txt)" if missing else ""),
             f"Locus match: spans overlap (or lie within {a.near} bp, reported separately)", ""]
    hdr = ["pair", "SaPhARI_loci", "SF_loci", "SF_TypeA", "SaPhARI_matched", "SaPhARI_only",
           "SF_matched", "SF_only", "SF_only_TypeA", "genomes_SaPhARI", "genomes_SF", "genomes_both"]
    table = [hdr]
    for s_fam, f_fam in PAIRS.items():
        S = [r for r in rows if r["tool"] == "SaPhARI" and r["family"] == s_fam]
        F = [r for r in rows if r["tool"] == "SatelliteFinder" and r["family"] == f_fam]
        hit = lambda r: bool(r["same_family_overlap"] or r["same_family_near"])
        typeA = lambda r: r["type"].startswith("TypeA")
        gS, gF = {r["accession"] for r in S}, {r["accession"] for r in F}
        table.append([f"{s_fam}~{f_fam}", len(S), len(F), sum(map(typeA, F)),
                      sum(map(hit, S)), sum(not hit(r) for r in S),
                      sum(map(hit, F)), sum(not hit(r) for r in F),
                      sum(typeA(r) and not hit(r) for r in F),
                      len(gS), len(gF), len(gS & gF)])
    for fam in ["EPIP", "MFMR", "PHANIE"]:
        S = [r for r in rows if r["tool"] == "SaPhARI" and r["family"] == fam]
        table.append([f"{fam} (SaPhARI only)", len(S)] + ["-"] * (len(hdr) - 2))
    F = [r for r in rows if r["tool"] == "SatelliteFinder" and r["family"] == "PLE"]
    table.append(["PLE (SF only)", "-", len(F)] + ["-"] * (len(hdr) - 3))
    lines += ["\t".join(map(str, t)) for t in table]

    lines += ["", "SatelliteFinder calls by type (TypeA = all core components present):"]
    types = defaultdict(lambda: defaultdict(int))
    for r in sf:
        types[r["family"]][r["type"].split(".")[0]] += 1
    for fam in SF_MODELS:
        lines.append(f"  {fam}: " + ", ".join(f"{t}={n}" for t, n in sorted(types[fam].items())))

    with open(os.path.join(a.out, "summary.tsv"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    with open(os.path.join(a.out, "missing.txt"), "w") as fh:
        fh.write("\n".join(missing) + ("\n" if missing else ""))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
