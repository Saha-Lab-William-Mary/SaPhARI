#!/usr/bin/env python3
"""Downloads one nucleotide FASTA per accession from NCBI.

Stdlib only, resumable and rate-limited. Payloads are checked to be real FASTA.
"""

from __future__ import annotations

import argparse
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ACCESSION = re.compile(
    r"^(?:[A-Z]{2}_[A-Z]{0,6}\d{5,9}|[A-Z]{1,6}\d{5,9})(?:\.\d+)?$")


def read_accessions(path: Path) -> list[str]:
    """First token of each line, under any of comma, tab or space."""
    out: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        token = re.split(r"[,\t ]+", line, maxsplit=1)[0].strip()
        if token:
            out.append(token)
    if out and out[0].lower() in {"accession", "accessions", "acc", "id"}:
        out = out[1:]
    return list(dict.fromkeys(out))


def looks_like_fasta(text: str, accession: str) -> str | None:
    """Return a reason the payload is unusable, or None if it looks right."""
    if not text.strip():
        return "empty response"
    if not text.lstrip().startswith(">"):
        snippet = text.strip().replace("\n", " ")[:80]
        return f"not FASTA ({snippet!r})"
    header = text.lstrip().splitlines()[0]
    bare = accession.split(".")[0]
    if bare.lower() not in header.lower():
        return f"accession absent from header ({header[:70]!r})"
    sequence = "".join(l.strip() for l in text.splitlines()[1:] if not l.startswith(">"))
    if len(sequence) < 1000:
        return f"suspiciously short ({len(sequence)} bp)"
    return None


def fetch(accession: str, api_key: str | None, timeout: int) -> str:
    params = {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"}
    if api_key:
        params["api_key"] = api_key
    url = f"{EFETCH}?{urllib.parse.urlencode(params)}"
    request = urllib.request.Request(url, headers={"User-Agent": "SaPhARI-fetch/1.0"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read().decode("utf-8", errors="replace")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--accessions", required=True, help="accession list file")
    ap.add_argument("--out-dir", required=True, help="where to write <accession>.fasta")
    ap.add_argument("--api-key", default=None,
                    help="NCBI API key; raises the rate limit from 3/s to 10/s")
    ap.add_argument("--rate", type=float, default=None,
                    help="requests per second (default: 3, or 10 with --api-key)")
    ap.add_argument("--retries", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=120)
    ap.add_argument("--overwrite", action="store_true",
                    help="re-download accessions that already have a valid file")
    args = ap.parse_args()

    accessions = read_accessions(Path(args.accessions))
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rate = args.rate if args.rate else (10.0 if args.api_key else 3.0)
    interval = 1.0 / rate

    malformed = [a for a in accessions if not ACCESSION.match(a)]
    accessions = [a for a in accessions if ACCESSION.match(a)]
    print(f"{len(accessions)} accessions to fetch into {out_dir}")
    if malformed:
        print(f"skipping {len(malformed)} entries that are not accession-shaped: "
              f"{malformed[:5]}{' ...' if len(malformed) > 5 else ''}")
    print(f"rate {rate}/s, {args.retries} retries, timeout {args.timeout}s")
    print()

    downloaded = skipped = 0
    failures: list[tuple[str, str]] = []

    for index, accession in enumerate(accessions, 1):
        target = out_dir / f"{accession}.fasta"
        if target.exists() and not args.overwrite:
            problem = looks_like_fasta(
                target.read_text(encoding="utf-8", errors="replace"), accession)
            if problem is None:
                skipped += 1
                continue
            print(f"[{index}/{len(accessions)}] {accession}: existing file is bad "
                  f"({problem}); re-fetching")

        last = "unknown"
        for attempt in range(1, args.retries + 1):
            try:
                text = fetch(accession, args.api_key, args.timeout)
                problem = looks_like_fasta(text, accession)
                if problem is None:
                    target.write_text(text, encoding="utf-8")
                    downloaded += 1
                    size = len(text) // 1024
                    print(f"[{index}/{len(accessions)}] {accession}: {size} KB")
                    last = ""
                    break
                last = problem
            except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as exc:
                last = f"{type(exc).__name__}: {exc}"
            if attempt < args.retries:
                time.sleep(min(30.0, interval * (2 ** attempt)))
        if last:
            failures.append((accession, last))
            print(f"[{index}/{len(accessions)}] {accession}: FAILED: {last}")
        time.sleep(interval)

    print()
    print(f"downloaded : {downloaded}")
    print(f"already ok : {skipped}")
    print(f"failed     : {len(failures)}")
    for accession, reason in failures:
        print(f"    {accession}: {reason}")
    if failures:
        print()
        print("Re-run to retry only the failures; valid files are skipped.")
        print("Nothing was written for the failures, so Prodigal will not be handed "
              "an empty or HTML file.")
        sys.exit(1)


if __name__ == "__main__":
    main()
