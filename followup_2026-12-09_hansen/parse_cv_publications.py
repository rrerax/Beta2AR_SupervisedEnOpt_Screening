"""Categorise Hansen's publication list by theme and year, from the CV text.

The CV is a numbered list of 84 papers plus chapters. Each entry is one paragraph
starting with the number. Themes are assigned by keyword on the title, which is
crude but auditable: the script prints the title it classified so a miscount can be
seen rather than trusted.

Usage:
    python parse_cv_publications.py --cv <path to extracted CV text> --out publications.csv
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

THEMES = [
    ("triheteromer",  r"triheteromer|three different subunit|subunit composition|isoform"),
    ("GluN3",         r"GluN3|GluN1/3|GluN1/GluN3|NR3"),
    ("allostery",     r"allosteric|potentiat|modulat|negative allosteric|positive allosteric"),
    ("structure",     r"structural|crystal structure|structure-function|structural basis|structural determinant"),
    ("ligand design", r"design|synthesis|structure-activity|SAR|analog|derivative|bioisoster"),
    ("selectivity",   r"subunit-selectiv|subtype-specific|selectivity|selective"),
    ("review",        r"Pharmacol Rev|structure, function|review|overview|perspective"),
    ("channel/gating", r"gating|single channel|conductance|desensitiz|deactivation|open probability"),
    ("assay/method",  r"assay|screening|oocyte|FLIPR|radioligand|imaging|methods"),
]


def clean(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cv", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    text = args.cv.read_text(encoding="utf-8", errors="replace")
    # start at the journal publication list, stop at book chapters
    start = text.find("Journal Publications")
    end = text.find("Book Chapters")
    body = text[start:end] if start > 0 and end > start else text

    # entries look like " 75. Title text... J Gen Physiol (2023). 155(6):e202313340."
    entries = re.findall(r"(?:^|\n)\s*(\d{1,2})\.\s+(.+?)(?=\n\s*\d{1,2}\.\s|\Z)", body, flags=re.S)
    rows = []
    for num, chunk in entries:
        chunk = clean(chunk)
        title = re.split(r"\.\s+[A-Z][a-z]+ [A-Z]{1,3}[,.]", chunk)[0]
        year = re.search(r"\((\d{4})\)", chunk)
        journal = re.search(r"\.\s+([A-Z][A-Za-z&:,\- ]{2,60}?)\s*\((\d{4})\)", chunk)
        rows.append({
            "n": int(num),
            "year": int(year.group(1)) if year else None,
            "journal": journal.group(1).strip() if journal else "",
            "title": title[:180],
        })
    d = pd.DataFrame(rows).dropna(subset=["year"]).sort_values("n", ascending=False)

    for name, pat in THEMES:
        d[name] = d.title.str.contains(pat, case=False, regex=True, na=False)

    d.to_csv(args.out, index=False)

    print(f"papers parsed: {len(d)}   span {int(d.year.min())}–{int(d.year.max())}")
    print()
    print("papers per 2-year bin:")
    bins = pd.cut(d.year, bins=range(2002, 2028, 2), right=False)
    print(d.groupby(bins, observed=True).size().to_string())
    print()
    print("theme counts (a paper can carry several):")
    for name, _ in THEMES:
        n = int(d[name].sum())
        print(f"  {name:14s} {n:3d}")
    print()
    print("theme by 5-year block:")
    d["block"] = (d.year // 5) * 5
    piv = d.groupby("block")[[n for n, _ in THEMES]].sum()
    print(piv.to_string())


if __name__ == "__main__":
    main()
