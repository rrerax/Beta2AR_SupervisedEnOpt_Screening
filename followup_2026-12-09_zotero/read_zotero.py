"""Read the Zotero library into a flat table.

Zotero's SQLite schema is stable but not documented as an API, so this reads only
what it needs and copies the database first rather than opening the live file: the
Zotero client keeps it open, and a write lock from here would be a bad way to lose
someone's library.

Fields collected per item: key, item type, title, the creators, year, publication,
DOI, abstract, tags, collections, and whether an attachment exists locally.

Usage:
    python read_zotero.py --out zotero_items.csv
"""

from __future__ import annotations

import argparse
import json
import shutil
import sqlite3
import tempfile
from pathlib import Path

DEFAULT_DB = Path.home() / "Zotero" / "zotero.sqlite"


def read(db_path: Path) -> tuple[list[dict], list[dict]]:
    tmpdir = Path(tempfile.mkdtemp(prefix="zotero_"))
    copied = tmpdir / "zotero.sqlite"
    shutil.copy2(db_path, copied)
    # The write-ahead log carries recent edits; copy it too so the snapshot is
    # consistent with what the client shows.
    for suffix in ("-wal", "-shm"):
        side = Path(str(db_path) + suffix)
        if side.exists():
            shutil.copy2(side, Path(str(copied) + suffix))

    con = sqlite3.connect(f"file:{copied}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row

    # Zotero stores fields as (fieldID, value) rows keyed by a small dictionary.
    fields = {r["fieldID"]: r["fieldName"] for r in con.execute(
        "SELECT fieldID, fieldName FROM fieldsCombined")}

    rows = con.execute(
        """
        SELECT i.itemID, i.key, it.typeName
        FROM items i
        JOIN itemTypes it ON it.itemTypeID = i.itemTypeID
        WHERE i.itemID NOT IN (SELECT itemID FROM deletedItems)
        """
    ).fetchall()

    item_by_id = {r["itemID"]: r for r in rows}

    # Data fields
    data: dict[int, dict] = {}
    for r in con.execute(
        """
        SELECT id.itemID, id.fieldID, v.value
        FROM itemData id
        JOIN itemDataValues v ON v.valueID = id.valueID
        """
    ):
        if r["itemID"] not in item_by_id:
            continue
        fname = fields.get(r["fieldID"])
        if fname:
            data.setdefault(r["itemID"], {})[fname] = r["value"]

    # Creators, in order
    creators: dict[int, list[str]] = {}
    for r in con.execute(
        """
        SELECT ic.itemID, ic.orderIndex, ct.creatorType,
               c.firstName, c.lastName, c.fieldMode
        FROM itemCreators ic
        JOIN creators c ON c.creatorID = ic.creatorID
        JOIN creatorTypes ct ON ct.creatorTypeID = ic.creatorTypeID
        ORDER BY ic.itemID, ic.orderIndex
        """
    ):
        if r["itemID"] not in item_by_id:
            continue
        last = r["lastName"] or ""
        first = r["firstName"] or ""
        name = last if not first else (f"{last}, {first}" if last else first)
        if r["fieldMode"] == 1 and not last:
            name = first
        creators.setdefault(r["itemID"], []).append(name)

    # Tags
    tags: dict[int, list[str]] = {}
    for r in con.execute(
        "SELECT it.itemID, t.name FROM itemTags it JOIN tags t ON t.tagID = it.tagID"
    ):
        tags.setdefault(r["itemID"], []).append(r["name"])

    # Collections
    collections: dict[int, list[str]] = {}
    cols = {r["collectionID"]: r["collectionName"] for r in con.execute(
        "SELECT collectionID, collectionName FROM collections")}
    for r in con.execute("SELECT collectionID, itemID FROM collectionItems"):
        if r["itemID"] in item_by_id:
            collections.setdefault(r["itemID"], []).append(cols.get(r["collectionID"], ""))

    # Attachments with a local path
    attachments: dict[int, int] = {}
    for r in con.execute(
        """
        SELECT ia.parentItemID, COUNT(*) AS n
        FROM itemAttachments ia
        WHERE ia.parentItemID IS NOT NULL AND ia.path IS NOT NULL
        GROUP BY ia.parentItemID
        """
    ):
        attachments[r["parentItemID"]] = r["n"]

    out = []
    for item_id, meta in item_by_id.items():
        d = data.get(item_id, {})
        title = d.get("title") or ""
        if not title and meta["typeName"] in ("note", "attachment"):
            continue
        out.append({
            "key": meta["key"],
            "item_type": meta["typeName"],
            "title": title,
            "date": d.get("date", ""),
            "publication": d.get("publicationTitle") or d.get("bookTitle") or d.get("conferenceName") or "",
            "doi": d.get("DOI", ""),
            "url": d.get("url", ""),
            "volume": d.get("volume", ""),
            "pages": d.get("pages", ""),
            "abstract": (d.get("abstractNote") or "").replace("\n", " "),
            "creators": "; ".join(creators.get(item_id, [])),
            "n_creators": len(creators.get(item_id, [])),
            "tags": "; ".join(sorted(tags.get(item_id, []))),
            "collections": "; ".join(sorted(collections.get(item_id, []))),
            "n_attachments": attachments.get(item_id, 0),
        })

    con.close()
    shutil.rmtree(tmpdir, ignore_errors=True)
    return out, [{"collectionID": k, "name": v} for k, v in cols.items()]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    if not args.db.exists():
        raise SystemExit(f"no Zotero database at {args.db}")

    items, cols = read(args.db)
    import csv
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(items[0].keys()))
        w.writeheader()
        w.writerows(items)

    print(f"items: {len(items)}")
    print(f"collections: {len(cols)}")
    from collections import Counter
    print("types:", dict(Counter(i["item_type"] for i in items)))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
