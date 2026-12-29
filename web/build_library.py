#!/usr/bin/env python3
"""Generate web/library.js: an offline puzzle library for RNAnvil.

Two tiers, so searching 28k puzzles costs almost nothing at startup:

  window.RNANVIL_LIB.indexBlob - base64(gzip(JSON)), one compact row per puzzle,
                                 [id, title, author, folder, length].
                                 Decompressed on the first keystroke in the
                                 search box.
  window.RNANVIL_LIB.defsBlob  - base64(gzip(NDJSON)) of the definitions, in the
                                 same order as the index. Decompressed once, on
                                 the first puzzle the user actually opens, via
                                 DecompressionStream("gzip") - the same mechanism
                                 the standalone bundle already uses for its WASM.

Keeping the definitions compressed until needed is the whole point: the index
for ~28k puzzles is well under a megabyte, while eagerly parsing every
definition into JS objects would cost tens of megabytes of heap.

A definition line leaves out whatever the index row or the structure already
determines (see pack_def), so it is only readable together with its index row.
unpackLibDef() in app.js is the inverse. Run verify_library.py after every
build: it checks that the pair still reproduces the CSVs exactly.

Usage (any number of --csv, each with the columns listed in the repo README):
  python3 build_library.py --csv ../examples/sample_puzzles.csv
  python3 build_library.py --csv /path/to/eterna_all_puzzles.csv --out library.js
"""
from __future__ import annotations

import argparse
import base64
import collections
import csv
import gzip
import json
import sys
from pathlib import Path

try:
    import zopfli.gzip as zopfli_gzip
except ImportError:
    zopfli_gzip = None

WEB_DIR = Path(__file__).resolve().parent

# Engines the WASM actually ships AND index.html offers in #engineSelect.
# A puzzle whose folder is not in this list must be excluded: setting
# select.value to an absent option silently leaves the select blank, the
# payload goes out with an empty folder, and the worker then solves it with
# Vienna - producing a confidently wrong answer for, say, a NuPACK puzzle.
SUPPORTED_ENGINES = ("Vienna", "Vienna2", "EternaFold", "EternaFoldThreshknot", "LinearFoldE")

# Everything loadPuzzleObject() needs to run a puzzle with no network at all.
DEF_FIELDS = [
    "puzzle_id", "title", "author", "folder", "structure", "constraints",
    "locks", "begin_sequence", "states",
]


def gzip_b64(text: str) -> str:
    # Zopfli emits ordinary gzip, just searched harder, so the browser side does
    # not change. It is slow, but only the build pays for that.
    data = text.encode("utf-8")
    gz = zopfli_gzip.compress(data) if zopfli_gzip else gzip.compress(data, compresslevel=9, mtime=0)
    return base64.b64encode(gz).decode("ascii")


def pack_def(r: dict) -> dict:
    """Drop every field that unpackLibDef() in app.js can rebuild exactly.

    A field is left out only when it equals its default to the byte, and an
    absent field means that one default and nothing else. Anything unusual,
    including an empty or wrong-length locks string, is stored verbatim.
    """
    s = r["structure"]
    d = {"structure": s}
    if r["constraints"] != "SHAPE,0":
        d["constraints"] = r["constraints"]
    if r["locks"] != "o" * len(s):
        d["locks"] = r["locks"]
    if r["begin_sequence"] != "A" * len(s):
        d["begin_sequence"] = r["begin_sequence"]
    # Two different "nothing to add" cases exist, so they need two encodings:
    # absent = the source had no states at all, 1 = Eterna's single-state
    # pseudoknot wrapper around this same structure.
    if r["states"] == '[{"type":"pseudoknot","secstruct":"' + s + '","annotations":[]}]':
        d["states"] = 1
    elif r["states"]:
        d["states"] = r["states"]
    return d


def build(csv_paths: list[Path], out_path: Path) -> None:
    seen: dict[str, dict] = {}
    dropped: "collections.Counter[str]" = collections.Counter()
    for p in csv_paths:
        with p.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                pid = (row.get("puzzle_id") or "").strip()
                struct = (row.get("structure") or "").strip()
                if not pid or not struct:
                    continue
                eng = (row.get("folder") or "").strip()
                if eng not in SUPPORTED_ENGINES:
                    dropped[eng or "(blank)"] += 1
                    continue
                seen[pid] = {k: (row.get(k) or "").strip() for k in DEF_FIELDS}

    # Ascending by id. app.js depends on this: it scans the index backwards so
    # search shows the most recent puzzles first, and bisects it for an exact id.
    recs = sorted(seen.values(), key=lambda r: int(r["puzzle_id"]))
    if not recs:
        raise SystemExit("No usable rows found - check the CSV has puzzle_id and structure columns.")

    # rnanvil/fetch_all_eterna_specs_v2.py writes a CSV whose FIELDS list has no
    # "author" column, and csv.DictReader silently yields None for it. Without
    # this check the library would build fine and search-by-player would just
    # quietly return nothing for every name.
    if dropped:
        tot = sum(dropped.values())
        print(f"Excluded {tot:,} puzzles on engines this build cannot run: "
              + ", ".join(f"{k}={v:,}" for k, v in dropped.most_common()))

    missing = sum(1 for r in recs if not r["author"])
    if missing:
        pct = 100.0 * missing / len(recs)
        msg = f"{missing:,}/{len(recs):,} rows ({pct:.1f}%) have no author"
        if pct > 50:
            raise SystemExit(
                f"REFUSING TO BUILD: {msg}. Search-by-player would silently fail.\n"
                "Join the author column in by puzzle_id before building."
            )
        print(f"WARNING: {msg} - those puzzles will not be findable by player name.")
    index = [
        [int(r["puzzle_id"]), r["title"], r["author"], r["folder"], len(r["structure"])]
        for r in recs
    ]
    ndjson = "\n".join(json.dumps(pack_def(r), separators=(",", ":"), ensure_ascii=False) for r in recs)
    b64 = gzip_b64(ndjson)

    idx_json = json.dumps(index, separators=(",", ":"), ensure_ascii=False)
    idx_b64 = gzip_b64(idx_json)

    out = (
        "// Generated by build_library.py - do not edit by hand.\n"
        "window.RNANVIL_LIB = {\n"
        f"  built: {json.dumps(__import__('datetime').date.today().isoformat())},\n"
        f"  count: {len(recs)},\n"
        f"  indexBlob: \"{idx_b64}\",\n"
        f"  defsBlob: \"{b64}\"\n"
        "};\n"
    )
    out_path.write_text(out, encoding="utf-8")

    n = len(recs)
    tot = len(out)
    print(f"LIBRARY_OK: {out_path.name}  {n:,} puzzles")
    print(f"  compressor       : {'zopfli' if zopfli_gzip else 'gzip -9 (zopfli module not installed, output ~10% larger)'}")
    print(f"  index  raw JSON  : {len(idx_json):>10,} B  = {len(idx_json)/n:6.1f} B/puzzle")
    print(f"  index  gz+base64 : {len(idx_b64):>10,} B  = {len(idx_b64)/n:6.1f} B/puzzle")
    print(f"  defs   raw NDJSON: {len(ndjson):>10,} B  = {len(ndjson)/n:6.1f} B/puzzle")
    print(f"  defs   gz+base64 : {len(b64):>10,} B  = {len(b64)/n:6.1f} B/puzzle")
    print(f"  library.js total : {tot:>10,} B  = {tot/2**20:.2f} MiB  ({tot/n:.1f} B/puzzle)")
    print(f"  -> projected 27,753 puzzles @ this mean length: {tot/n*27753/2**20:.2f} MiB")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", action="append", required=True)
    ap.add_argument("--out", default=str(WEB_DIR / "library.js"))
    a = ap.parse_args()
    build([Path(c) for c in a.csv], Path(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
