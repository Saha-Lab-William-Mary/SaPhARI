#!/usr/bin/env python3
"""Rewrites a hand-curated families JSON into a form SaPhARI can match, without
changing any rule. Optionally checks every marker against the reference annotations.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

# Names whose qualifier does not appear in the annotation text. Each entry needs
# a reason, because silently rewriting a curator's marker is otherwise opaque.
RENAMES = {
    # "P27 family" is a classification prefix absent from these DIAMOND hits;
    # the unqualified name matches the same gene.
    "P27 family phage terminase small subunit": "terminase small subunit",
}

JUSTIFICATION = re.compile(r"\s*\[([^\]]*)\]\s*$")
PARENTHETICAL = re.compile(r"\s*\([^)]*\)")


def split_names(raw: str) -> tuple[list[str], str | None]:
    """-> (matchable names, justification text or None)"""
    match = JUSTIFICATION.search(raw)
    justification = match.group(1).strip() if match else None
    stem = raw[: match.start()] if match else raw
    stem = PARENTHETICAL.sub("", stem)
    names = [part.strip() for part in stem.split(" / ") if part.strip()]
    names = [RENAMES.get(name, name) for name in names]
    # de-duplicate, keep order
    return list(dict.fromkeys(names)), justification


def clean_family(family: dict, drop_justifications: bool = False) -> tuple[dict, list[str]]:
    """-> (cleaned family, human-readable list of what changed)"""
    out = dict(family)
    changes: list[str] = []
    notes: dict[str, str] = {}

    groups = []
    for group in family.get("proteins", []):
        raw_names = group if isinstance(group, list) else [group]
        cleaned: list[str] = []
        for raw in raw_names:
            names, justification = split_names(raw)
            if not names:
                changes.append(f"dropped an empty marker entry: {raw!r}")
                continue
            if justification:
                notes[names[0]] = justification
                changes.append(f"moved justification out of {names[0]!r}")
            if len(names) > 1:
                changes.append(f"split into synonyms: {names}")
            if raw.strip() in RENAMES:
                changes.append(f"renamed {raw.strip()!r} -> {RENAMES[raw.strip()]!r}")
            cleaned.extend(names)
        if cleaned:
            groups.append(list(dict.fromkeys(cleaned)))
    out["proteins"] = groups

    forbidden = []
    for raw in family.get("forbidden", []):
        names, justification = split_names(raw)
        if not names:
            continue
        if justification:
            notes[names[0]] = justification
            changes.append(f"moved justification out of forbidden {names[0]!r}")
        forbidden.extend(names)
    out["forbidden"] = list(dict.fromkeys(forbidden))

    if notes and not drop_justifications:
        out["marker_notes"] = notes
    return out, changes


def verify(families: list[dict], annotated_root: Path) -> None:
    print("\nVerification against the reference annotations:")
    print(f"{'family':9}{'m':>4}{'markers':>9}{'matchable':>11}  status")
    print("-" * 52)
    for family in families:
        title = family["title"]
        directory = annotated_root / title / "annotated"
        if not directory.is_dir():
            print(f"{title:9}{'':>4}{'':>9}{'':>11}  no reference directory, skipped")
            continue
        text = "\n".join(
            line.lower()
            for path in directory.glob("*.tsv")
            for line in path.open(errors="replace")
        )
        groups = family.get("proteins", [])
        dead = [
            g for g in groups
            if not any(name.lower() in text for name in (g if isinstance(g, list) else [g]))
        ]
        live = len(groups) - len(dead)
        minnumber = family.get("minnumber")
        ok = isinstance(minnumber, int) and minnumber <= live
        print(f"{title:9}{minnumber:>4}{len(groups):>9}{live:>11}  "
              f"{'reachable' if ok else 'NOT REACHABLE'}")
        for g in dead:
            names = g if isinstance(g, list) else [g]
            print(f"{'':9}  still matches nothing: {names}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--in", dest="src", required=True, help="curated families JSON")
    parser.add_argument("--out", dest="dst", required=True, help="where to write the cleaned file")
    parser.add_argument("--annotated-root", default=None,
                        help="reference elements root, to verify markers still match")
    parser.add_argument("--drop-justifications", action="store_true",
                        help="discard the [...] text instead of keeping it in marker_notes "
                             "(use when the reasoning is recorded elsewhere, e.g. in Methods)")
    args = parser.parse_args()

    families = json.loads(Path(args.src).read_text(encoding="utf-8"))
    if not isinstance(families, list):
        raise SystemExit("expected a list of family objects")

    cleaned = []
    for family in families:
        family_out, changes = clean_family(family, args.drop_justifications)
        cleaned.append(family_out)
        print(f"=== {family.get('title')} ===")
        if changes:
            for line in changes:
                print(f"  {line}")
        else:
            print("  no encoding changes needed")

    Path(args.dst).write_text(
        json.dumps(cleaned, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nWrote {args.dst}")

    if args.annotated_root:
        verify(cleaned, Path(args.annotated_root))


if __name__ == "__main__":
    main()
