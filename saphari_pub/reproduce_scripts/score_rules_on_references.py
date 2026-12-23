#!/usr/bin/env python3
"""Scores a families JSON against the annotated reference elements, one family versus the rest.

Runs the detector itself. --sweep varies the minimum marker count for one family.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src"))

from saphari.cli import (                      # noqa: E402
    _group_proteins, _group_specific_distances, load_families_from_json,
)
from saphari.satellite import Satellite        # noqa: E402


def build(title, spec, minnumber=None):
    return Satellite().add_family(
        title=title,
        proteins=_group_proteins(spec.get("proteins", [])),
        length=spec.get("length"),
        minnumber=spec.get("minnumber") if minnumber is None else minnumber,
        forbidden=spec.get("forbidden", []),
        specific_distances=_group_specific_distances(spec.get("specific_distances", [])),
    )


def fires(family, path):
    return any("REGION" in line for line in family.find_it(str(path)))


def elements(root: Path, title: str):
    return sorted((root / title / "annotated").glob("*.tsv"))


def confusion(title, spec, root, titles, minnumber=None):
    family = build(title, spec, minnumber)
    tp = fn = fp = tn = 0
    by_source = {}
    for other in titles:
        hits = sum(1 for p in elements(root, other) if fires(family, p))
        total = len(elements(root, other))
        if other == title:
            tp, fn = hits, total - hits
        else:
            fp += hits
            tn += total - hits
            if hits:
                by_source[other] = hits
    return tp, fp, fn, tn, by_source


def div(a, b):
    return a / b if b else 0.0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--families-json", required=True)
    ap.add_argument("--annotated-root", required=True)
    ap.add_argument("--sweep", default=None,
                    help="sweep minnumber for this one family instead of scoring all")
    args = ap.parse_args()

    root = Path(args.annotated_root)
    specs = {f["title"]: f for f in load_families_from_json(args.families_json)}
    titles = [t for t in specs if (root / t / "annotated").is_dir()]

    if args.sweep:
        title = args.sweep
        if title not in specs:
            raise SystemExit(f"{title} not in {args.families_json}")
        spec = specs[title]
        k = len(spec.get("proteins", []))
        print(f"{title}: minnumber sweep (k={k}, {len(elements(root, title))} own elements, "
              f"{sum(len(elements(root, t)) for t in titles if t != title)} other-family elements)")
        print(f"{'m':>4}{'TP':>5}{'FP':>5}{'FN':>5}{'TN':>5}"
              f"{'recall':>9}{'precision':>11}{'F1':>8}   FP sources")
        print("-" * 72)
        for m in range(2, k + 1):
            tp, fp, fn, tn, src = confusion(title, spec, root, titles, m)
            rec, prec = div(tp, tp + fn), div(tp, tp + fp)
            f1 = div(2 * prec * rec, prec + rec)
            mark = "  <- current" if m == spec.get("minnumber") else ""
            srcs = ", ".join(f"{s}:{n}" for s, n in sorted(src.items())) or "-"
            print(f"{m:>4}{tp:>5}{fp:>5}{fn:>5}{tn:>5}{rec:>9.3f}{prec:>11.3f}"
                  f"{f1:>8.3f}   {srcs}{mark}")
        return

    print(f"Scoring {args.families_json} against {len(titles)} families, "
          f"{sum(len(elements(root, t)) for t in titles)} reference elements")
    print(f"{'family':9}{'m':>4}{'TP':>5}{'FP':>5}{'FN':>5}{'TN':>6}"
          f"{'recall':>9}{'precision':>11}{'F1':>8}   FP sources")
    print("-" * 80)
    T = [0, 0, 0, 0]
    for title in titles:
        tp, fp, fn, tn, src = confusion(title, specs[title], root, titles)
        T = [T[0] + tp, T[1] + fp, T[2] + fn, T[3] + tn]
        rec, prec = div(tp, tp + fn), div(tp, tp + fp)
        f1 = div(2 * prec * rec, prec + rec)
        srcs = ", ".join(f"{s}:{n}" for s, n in sorted(src.items())) or "-"
        print(f"{title:9}{specs[title].get('minnumber'):>4}{tp:>5}{fp:>5}{fn:>5}{tn:>6}"
              f"{rec:>9.3f}{prec:>11.3f}{f1:>8.3f}   {srcs}")
    print("-" * 80)
    rec, prec = div(T[0], T[0] + T[2]), div(T[0], T[0] + T[1])
    print(f"{'TOTAL':9}{'':>4}{T[0]:>5}{T[1]:>5}{T[2]:>5}{T[3]:>6}"
          f"{rec:>9.3f}{prec:>11.3f}{div(2*prec*rec, prec+rec):>8.3f}")


if __name__ == "__main__":
    main()
