#!/usr/bin/env python3
"""Resolves NCBI taxonomic lineages for a list of nucleotide accessions.

Writes a per-accession taxonomy TSV and a count table at every rank.
"""

import argparse
import os
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

try:
    from Bio import Entrez
except ImportError:  # only fatal once we actually need the network
    Entrez = None


# Reported ranks, in order. 'domain' covers NCBI 'domain' and legacy
# 'superkingdom'; 'kingdom' is blank for bacteria and archaea.
RANKS = ["domain", "kingdom", "phylum", "class", "order",
         "family", "genus", "species"]
TOP_RANK_ALIASES = {"domain", "superkingdom"}
UNRESOLVED = "(unresolved)"


# ---------- small helpers ---------------------------------------------------

def chunks(seq, n):
    for i in range(0, len(seq), n):
        yield seq[i:i + n]


def wgs_root(acc):
    a = acc.replace("NZ_", "")
    m = re.match(r"^([A-Z]{4,6}\d{2})\d{6,}\.\d+$", a)
    return m.group(1) if m else None


def base_acc(acc):
    """Accession without version suffix: NZ_CP012345.2 -> NZ_CP012345."""
    return acc.split(".")[0]


def normalize_taxid(t):
    if t is None or t == "":
        return ""
    try:
        return str(int(t))
    except (ValueError, TypeError):
        m = re.search(r"\d+", str(t))
        return m.group(0) if m else ""


def parse_binomial(title_or_organism):
    if not title_or_organism:
        return None, None
    s = re.sub(r"^(MAG:|TPA:|UNVERIFIED:)\s*", "",
               str(title_or_organism).strip(), flags=re.I)
    toks = s.split()
    if len(toks) < 2:
        return None, None
    genus, ep = toks[0], toks[1]
    if not re.match(r"^[A-Z][a-z]+$", genus):
        return None, None
    if ep.lower() in {"sp.", "sp", "cf.", "aff."}:
        return genus, f"{genus} {ep}"
    if not re.match(r"^[a-z][a-z\-]+$", ep):
        return genus, None
    return genus, f"{genus} {ep}"


def pct(n, total):
    return f"{100.0 * n / total:.2f}" if total else "0.00"


def taxon_match(info, terms):
    """Does this organism match any exclusion term?

    Compares against every rank plus scientific_name, case-insensitively.
    A term matches exactly, or as a whitespace-delimited prefix, so
    'Mycobacterium intracellulare' also catches
    'Mycobacterium intracellulare subsp. chimaera', and a bare genus term
    catches every species in that genus.

    Returns (matched_term, matched_field) or None.
    """
    if not terms:
        return None
    for field in RANKS + ["scientific_name"]:
        val = (info.get(field) or "").strip().lower()
        if not val:
            continue
        for t in terms:
            tl = t.strip().lower()
            if val == tl or val.startswith(tl + " "):
                return t, field
    return None


# ---------- NCBI fetchers ---------------------------------------------------

def entrez_call(fn, *args, tries=3, backoff=2.0, what="request", **kwargs):
    """Run an Entrez call with retries.  Returns handle or raises last error."""
    last = None
    for attempt in range(1, tries + 1):
        try:
            return fn(*args, **kwargs)
        except Exception as exc:            # noqa: BLE001 - network is messy
            last = exc
            if attempt < tries:
                wait = backoff * attempt
                print(f"[retry {attempt}/{tries - 1}] {what}: {exc} "
                      f"(waiting {wait:.0f}s)", file=sys.stderr)
                time.sleep(wait)
    raise last


def fetch_summaries(accessions, batch_size, sleep):
    for batch in chunks(accessions, batch_size):
        try:
            handle = entrez_call(Entrez.esummary, db="nuccore",
                                 id=",".join(batch),
                                 what=f"esummary batch @{batch[0]}")
            records = Entrez.read(handle)
            handle.close()
        except Exception as exc:            # noqa: BLE001
            print(f"[warn] esummary failed for batch starting {batch[0]}: {exc}",
                  file=sys.stderr)
            time.sleep(2)
            continue
        for rec in records:
            acc = str(rec.get("AccessionVersion") or rec.get("Caption") or "")
            if not acc:
                continue
            yield (acc, normalize_taxid(rec.get("TaxId")),
                   str(rec.get("Title", "")))
        time.sleep(sleep)


def fetch_lineage(taxids, batch_size, sleep, debug=True):
    out = {}
    taxids = [t for t in (normalize_taxid(t) for t in taxids) if t]
    first = True
    for batch in chunks(taxids, batch_size):
        try:
            handle = entrez_call(Entrez.efetch, db="taxonomy",
                                 id=",".join(batch), retmode="xml",
                                 what=f"taxonomy batch @{batch[0]}")
            records = Entrez.read(handle)
            handle.close()
        except Exception as exc:            # noqa: BLE001
            print(f"[warn] taxonomy fetch failed for batch starting {batch[0]}: "
                  f"{exc}", file=sys.stderr)
            time.sleep(2)
            continue
        for rec in records:
            tid = normalize_taxid(rec.get("TaxId"))
            if not tid:
                continue
            info = {r: "" for r in RANKS}
            info["scientific_name"] = str(rec.get("ScientificName", ""))
            info["lineage_string"] = str(rec.get("Lineage", ""))

            for entry in (rec.get("LineageEx", []) or []):
                r = str(entry.get("Rank", ""))
                name = str(entry.get("ScientificName", ""))
                if r in TOP_RANK_ALIASES:
                    info["domain"] = name
                elif r in RANKS:
                    info[r] = name

            self_rank = str(rec.get("Rank", ""))
            if self_rank in TOP_RANK_ALIASES and not info["domain"]:
                info["domain"] = info["scientific_name"]
            elif self_rank in RANKS and not info[self_rank]:
                info[self_rank] = info["scientific_name"]

            # strain-level records: derive species from the binomial prefix
            if not info["species"] and info["genus"]:
                toks = info["scientific_name"].split()
                if len(toks) >= 2 and toks[0] == info["genus"]:
                    info["species"] = f"{toks[0]} {toks[1]}"

            out[tid] = info

            if debug and first:
                print("--- sample parsed taxonomy record ---")
                print(f"  taxid:           {tid}")
                print(f"  scientific_name: {info['scientific_name']}")
                print(f"  self rank:       {self_rank}")
                for r in RANKS:
                    print(f"  {r:14s}: {info[r]}")
                print("-------------------------------------")
                first = False
        time.sleep(sleep)
    return out


# --- GenBank-header fallback (per-accession, resilient) ---------------------

GB_VERSION_RE = re.compile(r"^VERSION\s+(\S+)", re.M)
GB_ORGANISM_RE = re.compile(r"^\s*ORGANISM\s+(.+)$", re.M)
GB_TAXON_RE = re.compile(r'/db_xref="taxon:(\d+)"')


def _parse_gb_block(text):
    org = GB_ORGANISM_RE.search(text)
    tax = GB_TAXON_RE.search(text)
    return (tax.group(1) if tax else "",
            org.group(1).strip() if org else "")


def fetch_genbank_one(acc, sleep):
    try:
        handle = Entrez.efetch(db="nuccore", id=acc, rettype="gb",
                               retmode="text", seq_start=1, seq_stop=1)
        text = handle.read()
        handle.close()
    except Exception as exc:                # noqa: BLE001
        return "", "", f"gb fetch failed: {exc}"
    taxid, organism = _parse_gb_block(text)
    time.sleep(sleep)
    if not (taxid or organism):
        return "", "", "gb header had no organism/taxon"
    return taxid, organism, ""


def fetch_genbank_organism(accessions, batch_size, sleep, verbose=True):
    """Batch first; on failure or partial result, retry one at a time."""
    bsize = max(1, min(batch_size, 50))
    seen = set()
    for batch in chunks(accessions, bsize):
        text = ""
        try:
            handle = Entrez.efetch(db="nuccore", id=",".join(batch),
                                   rettype="gb", retmode="text",
                                   seq_start=1, seq_stop=1)
            text = handle.read()
            handle.close()
        except Exception as exc:            # noqa: BLE001
            if verbose:
                print(f"[info] gb batch failed ({exc}); retrying one at a time",
                      file=sys.stderr)
            text = ""
        time.sleep(sleep)

        if text:
            for block in re.split(r"^(?=LOCUS\s)", text, flags=re.M):
                if not block.strip():
                    continue
                m = GB_VERSION_RE.search(block)
                if not m:
                    continue
                acc = m.group(1).strip()
                taxid, organism = _parse_gb_block(block)
                seen.add(acc)
                seen.add(base_acc(acc))
                yield acc, taxid, organism, ""

        for a in [x for x in batch
                  if x not in seen and base_acc(x) not in seen]:
            taxid, organism, err = fetch_genbank_one(a, sleep)
            if taxid or organism:
                seen.add(a)
                yield a, taxid, organism, ""
            else:
                yield a, "", "", err or "no data"


# ---------- input reading with duplicate accounting -------------------------

def read_accessions(path):
    """Return (unique_accessions, dup_rows, stats).

    Collapses exact repeats and version-variant repeats (X.1 / X.2), keeping
    the first spelling seen as canonical.
    """
    raw_count = 0
    skipped = []
    first_spelling = {}          # base accession -> canonical spelling
    occurrences = defaultdict(list)   # base accession -> [spellings, in order]
    order = []

    with open(path) as f:
        for line in f:
            a = line.strip()
            if not a or a.startswith("#"):
                continue
            raw_count += 1
            if not re.match(r"^[A-Za-z_]+\d", a):
                skipped.append(a)
                continue
            b = base_acc(a)
            if b not in first_spelling:
                first_spelling[b] = a
                order.append(b)
            occurrences[b].append(a)

    unique = [first_spelling[b] for b in order]

    dup_rows = []
    n_exact = n_version = 0
    for b in order:
        spellings = occurrences[b]
        if len(spellings) < 2:
            continue
        distinct = sorted(set(spellings))
        kind = "version-variant" if len(distinct) > 1 else "exact-repeat"
        if kind == "exact-repeat":
            n_exact += 1
        else:
            n_version += 1
        dup_rows.append([first_spelling[b], kind, len(spellings),
                         "; ".join(distinct)])

    stats = {
        "lines": raw_count,
        "skipped": skipped,
        "assembly_like": [a for a in unique if re.match(r"^GC[AF]_", a)],
        "unique": len(unique),
        "dup_groups": len(dup_rows),
        "exact_groups": n_exact,
        "version_groups": n_version,
        "redundant_lines": sum(r[2] for r in dup_rows) - len(dup_rows),
    }
    return unique, dup_rows, stats


# ---------- lineage paths -------------------------------------------------

def lineage_path(info, ranks):
    """Return [(name, rank), ...] for one organism.

    Ranks NCBI does not define (kingdom for bacteria, order for many archaea)
    are skipped, not padded. If the lineage stops before the last rank, a
    terminal node is added so the count stays visible.
    """
    path = []
    for r in ranks:
        v = (info.get(r) or "").strip()
        if v:
            path.append((v, r))
    if not path:
        return [("unclassified (no lineage)", "unassigned")]
    last_rank = path[-1][1]
    if last_rank != ranks[-1]:
        path.append((f"unclassified {path[-1][0]}", f"below {last_rank}"))
    return path


def active_ranks(per_rep):
    """Ranks with at least one real value anywhere in the dataset."""
    keep = [r for r in RANKS if any((i.get(r) or "").strip() for i in per_rep)]
    return keep or RANKS


def build_lineage_counts(per_rep_weighted, ranks):
    counter = Counter()
    for info, weight in per_rep_weighted:
        counter[tuple(lineage_path(info, ranks))] += weight
    return counter


# ---------- I/O -------------------------------------------------------------

def write_tsv(path, header, rows):
    with path.open("w") as f:
        f.write("\t".join(header) + "\n")
        for row in rows:
            f.write("\t".join("" if c is None else str(c) for c in row) + "\n")


# ---------- main ------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(
        description="Classify NCBI nucleotide accessions at every taxonomic rank.")
    p.add_argument("input", nargs="?", help="text file, one accession per line")
    p.add_argument("--email", help="required by NCBI E-utilities")
    p.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    p.add_argument("--batch", type=int, default=200)
    p.add_argument("--outdir", default="results")
    p.add_argument("--collapse-wgs", action="store_true",
                   help="treat all contigs of one WGS project as one genome")
    p.add_argument("--no-fallback", action="store_true",
                   help="skip the GenBank-header rescue for missing TaxIds")
    p.add_argument("--count-by", choices=["genomes", "accessions"],
                   default="genomes",
                   help="weight summary counts by representative genomes "
                        "(default) or by every input accession")
    p.add_argument("--exclude-taxon", action="append", default=[],
                   metavar="NAME",
                   help="drop genomes matching this taxon at any rank "
                        "(repeatable; matches subspecies/strains beneath it). "
                        "e.g. --exclude-taxon 'Mycobacterium intracellulare'")
    args = p.parse_args()

    outdir = Path(args.outdir)

    if not args.input or not args.email:
        p.error("input file and --email are required")
    if Entrez is None:
        sys.exit("biopython is required. Install with:  pip install biopython")

    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key
    sleep = 0.11 if args.api_key else 0.34

    outdir.mkdir(parents=True, exist_ok=True)

    # 1. read, dedupe, report ------------------------------------------------
    accessions, dup_rows, dstats = read_accessions(args.input)
    print(f"Read {dstats['lines']} accession lines -> "
          f"{dstats['unique']} unique accessions")
    if dstats["skipped"]:
        print(f"  [skip] {len(dstats['skipped'])} lines did not look like "
              f"accessions, e.g. {dstats['skipped'][:3]}", file=sys.stderr)
    if dstats["assembly_like"]:
        print(f"  [warn] {len(dstats['assembly_like'])} entries look like assembly "
              f"accessions (e.g. {dstats['assembly_like'][0]}). These live in the "
              f"'assembly' database, not 'nuccore', and will come back unresolved.",
              file=sys.stderr)
    if dup_rows:
        print(f"  duplicates: {dstats['redundant_lines']} redundant lines across "
              f"{dstats['dup_groups']} accessions "
              f"({dstats['exact_groups']} exact repeats, "
              f"{dstats['version_groups']} version variants) -> duplicates.tsv")
        write_tsv(outdir / "duplicates.tsv",
                  ["kept_accession", "duplicate_type", "times_seen",
                   "spellings_seen"], dup_rows)
    else:
        print("  duplicates: none")

    # 2. collapse WGS --------------------------------------------------------
    if args.collapse_wgs:
        groups = defaultdict(list)
        for a in accessions:
            r = wgs_root(a)
            groups[r if r else a].append(a)
        reps = [v[0] for v in groups.values()]
        rep_to_members = {v[0]: v for v in groups.values()}
        collapsed = [(k, v) for k, v in groups.items() if len(v) > 1]
        print(f"Collapsed WGS contigs: {len(accessions)} accessions -> "
              f"{len(reps)} genomes ({len(collapsed)} multi-contig projects)")
        if collapsed:
            write_tsv(outdir / "wgs_groups.tsv",
                      ["wgs_prefix", "representative", "n_contigs", "members"],
                      [[k, v[0], len(v), ";".join(v)]
                       for k, v in sorted(collapsed, key=lambda x: -len(x[1]))])
    else:
        reps = list(accessions)
        rep_to_members = {a: [a] for a in accessions}

    def norm(a):
        return base_acc(a)

    # 3. esummary ------------------------------------------------------------
    print("Fetching esummary records ...")
    acc_to_tax, acc_to_title = {}, {}
    for acc, taxid, title in fetch_summaries(reps, args.batch, sleep):
        acc_to_tax[acc] = taxid
        acc_to_title[acc] = title
    acc_to_tax_norm = {norm(a): t for a, t in acc_to_tax.items()}
    acc_to_title_norm = {norm(a): t for a, t in acc_to_title.items()}

    n_with_taxid = sum(1 for v in acc_to_tax.values() if v)
    print(f"esummary returned records for {len(acc_to_tax)} / {len(reps)}")
    print(f"  ... of which {n_with_taxid} carried a TaxId")

    # 4. GenBank-header fallback --------------------------------------------
    fallback_errors = {}
    if not args.no_fallback:
        unresolved_reps = [r for r in rep_to_members
                           if not (acc_to_tax.get(r) or acc_to_tax_norm.get(norm(r)))]
        if unresolved_reps:
            print(f"Falling back to GenBank header for {len(unresolved_reps)} "
                  f"accessions ...")
            n_recovered = 0
            for acc, taxid, organism, err in fetch_genbank_organism(
                    unresolved_reps, args.batch, sleep):
                if taxid:
                    acc_to_tax[acc] = normalize_taxid(taxid)
                if organism and not acc_to_title.get(acc):
                    acc_to_title[acc] = organism
                if taxid or organism:
                    n_recovered += 1
                else:
                    fallback_errors[acc] = err
            print(f"Recovered {n_recovered} / {len(unresolved_reps)} "
                  f"via GenBank header")
            acc_to_tax_norm = {norm(a): t for a, t in acc_to_tax.items()}
            acc_to_title_norm = {norm(a): t for a, t in acc_to_title.items()}

    # 5. taxonomy ------------------------------------------------------------
    unique_taxids = sorted({t for t in acc_to_tax.values() if t})
    print(f"Fetching taxonomy for {len(unique_taxids)} unique TaxIDs ...")
    tax_info = fetch_lineage(unique_taxids, args.batch, sleep)
    print(f"Got lineage for {len(tax_info)} / {len(unique_taxids)} taxids")

    # 6. assemble per-representative info ------------------------------------
    def rep_info(rep):
        taxid = acc_to_tax.get(rep) or acc_to_tax_norm.get(norm(rep), "")
        info = dict(tax_info.get(taxid, {r: "" for r in RANKS})) if taxid \
            else {r: "" for r in RANKS}
        info.setdefault("scientific_name", "")
        if not info.get("genus"):
            sci = (acc_to_title.get(rep) or acc_to_title_norm.get(norm(rep), ""))
            g, sp = parse_binomial(sci)
            if g:
                info["genus"] = g
                if sp and not info.get("species"):
                    info["species"] = sp
        if not info["scientific_name"]:
            info["scientific_name"] = (acc_to_title.get(rep) or
                                       acc_to_title_norm.get(norm(rep), ""))
        return taxid, info

    rep_cache = {r: rep_info(r) for r in rep_to_members}

    # 6b. exclusions ---------------------------------------------------------
    excluded_rows = []
    if args.exclude_taxon:
        drop = set()
        for r in rep_to_members:
            hit = taxon_match(rep_cache[r][1], args.exclude_taxon)
            if hit:
                term, field = hit
                drop.add(r)
                excluded_rows.append([
                    r, len(rep_to_members[r]), rep_cache[r][0],
                    rep_cache[r][1].get("scientific_name", ""),
                    term, field, ";".join(rep_to_members[r]),
                ])
        n_acc_dropped = sum(row[1] for row in excluded_rows)
        for r in drop:
            del rep_to_members[r]
            del rep_cache[r]
        print(f"Excluded {len(excluded_rows)} genomes "
              f"({n_acc_dropped} accessions) matching "
              f"{', '.join(repr(t) for t in args.exclude_taxon)} "
              f"-> excluded.tsv")
        write_tsv(outdir / "excluded.tsv",
                  ["representative", "n_accessions", "taxid", "organism",
                   "matched_term", "matched_rank", "members"], excluded_rows)
        if not rep_to_members:
            sys.exit("Every genome was excluded; nothing left to summarise.")

    # 7. per-accession TSV ---------------------------------------------------
    rows = []
    for rep, members in rep_to_members.items():
        taxid, info = rep_cache[rep]
        title = acc_to_title.get(rep, "") or acc_to_title_norm.get(norm(rep), "")
        for m in members:
            rows.append([m, rep, taxid, info["scientific_name"]]
                        + [info.get(r, "") for r in RANKS] + [title])
    write_tsv(outdir / "accessions_with_taxonomy.tsv",
              ["accession", "representative", "taxid", "organism"]
              + RANKS + ["title"], rows)

    # 8. per-rank summaries --------------------------------------------------
    per_rep = [rep_cache[r][1] for r in rep_to_members]
    weights = {r: len(rep_to_members[r]) for r in rep_to_members}
    n_genomes = len(per_rep)
    n_accessions = sum(weights.values())

    for rank in RANKS + ["scientific_name"]:
        g_counter, a_counter = Counter(), Counter()
        for r in rep_to_members:
            info = rep_cache[r][1]
            key = (info.get(rank) or "").strip() or UNRESOLVED
            g_counter[key] += 1
            a_counter[key] += weights[r]
        ranked = sorted(g_counter.items(), key=lambda x: (-x[1], x[0]))
        write_tsv(outdir / f"summary_by_{rank}.tsv",
                  [rank, "n_genomes", "pct_genomes", "n_accessions",
                   "pct_accessions"],
                  [[name, n, pct(n, n_genomes), a_counter[name],
                    pct(a_counter[name], n_accessions)] for name, n in ranked])

    # 9. lineage counts ------------------------------------------------------
    ranks_used = active_ranks(per_rep)
    weighted = [(rep_cache[r][1],
                 weights[r] if args.count_by == "accessions" else 1)
                for r in rep_to_members]
    lin_counts = build_lineage_counts(weighted, ranks_used)
    lin_rows = []
    for path_tuple, n in sorted(lin_counts.items(), key=lambda x: (-x[1], x[0])):
        by_rank = {rank: name for name, rank in path_tuple}
        lin_rows.append([by_rank.get(r, "") for r in ranks_used]
                        + [path_tuple[-1][0], n])
    write_tsv(outdir / "lineage_counts.tsv",
              ranks_used + ["deepest_assignment", "count"], lin_rows)

    # 10. unresolved with reasons -------------------------------------------
    unresolved_rows = []
    for r in rep_to_members:
        taxid, info = rep_cache[r]
        if not info.get("genus"):
            unresolved_rows.append([
                r, len(rep_to_members[r]), taxid,
                fallback_errors.get(r, "no organism info available"),
                acc_to_title.get(r, "") or acc_to_title_norm.get(norm(r), ""),
            ])
    write_tsv(outdir / "unresolved.tsv",
              ["representative", "n_accessions", "taxid", "reason", "title"],
              unresolved_rows)

    # 11. overview -----------------------------------------------------------
    with (outdir / "summary_overview.txt").open("w") as f:
        f.write(f"Input file:          {args.input}\n")
        f.write(f"Accession lines:     {dstats['lines']}\n")
        f.write(f"Unique accessions:   {dstats['unique']} "
                f"({dstats['redundant_lines']} duplicate lines removed across "
                f"{dstats['dup_groups']} accessions)\n")
        f.write(f"Genomes analysed:    {n_genomes} "
                f"({'WGS collapsed' if args.collapse_wgs else 'one per accession'})\n")
        if args.exclude_taxon:
            f.write(f"Excluded taxa:       {', '.join(args.exclude_taxon)}\n")
            f.write(f"Genomes excluded:    {len(excluded_rows)} "
                    f"({sum(r[1] for r in excluded_rows)} accessions) "
                    f"-- see excluded.tsv\n")
        f.write(f"Resolved taxids:     {sum(1 for v in acc_to_tax.values() if v)}\n")
        f.write(f"Unique taxids:       {len(unique_taxids)}\n")
        f.write(f"Lineage retrieved:   {len(tax_info)}\n")
        f.write(f"Unresolved genomes:  {len(unresolved_rows)}\n")
        f.write(f"Distinct lineages:   {len(lin_counts)}\n")
        f.write(f"Ranks with data:     {', '.join(ranks_used)}\n\n")
        for rank in RANKS + ["scientific_name"]:
            counter = Counter()
            for info in per_rep:
                counter[(info.get(rank) or "").strip() or UNRESOLVED] += 1
            f.write(f"=== Top 15 by {rank} "
                    f"({len(counter)} distinct) ===\n")
            for name, n in counter.most_common(15):
                f.write(f"  {n:6d}  {pct(n, n_genomes):>6s}%  {name}\n")
            f.write("\n")

    print(f"Done. See {outdir}/summary_overview.txt")


if __name__ == "__main__":
    main()