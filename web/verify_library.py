#!/usr/bin/env python3
"""Check that library.js reproduces its source CSVs exactly, field by field.

Two independent decodes, because the encoding has two halves that can drift:

  python  - a decoder written here from the format rules. It deliberately does
            not import build_library.py, so a bug there cannot hide itself.
  app.js  - the shipped library code, run under node. openLibPuzzle(i) is called
            for every puzzle from a cold start (no search first), and the record
            it hands to loadPuzzleObject() is what gets compared.

"Exact" means equal to the CSV value with surrounding whitespace stripped, which
is what the builder has always stored. Exits non-zero on any mismatch.

Usage (same --csv arguments, in the same order, as the build):
  python3 verify_library.py --csv ../examples/sample_puzzles.csv
  python3 verify_library.py --csv /path/to/eterna_all_puzzles.csv --lib library.js
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import json
import re
import subprocess
import sys
from pathlib import Path

WEB_DIR = Path(__file__).resolve().parent

FIELDS = [
    "puzzle_id", "title", "author", "folder", "structure", "constraints",
    "locks", "begin_sequence", "states",
]

# Deliberately duplicated from build_library.py rather than imported: this
# script exists to catch a bug in that file, so it must not share its
# definitions. If the two lists drift, that is itself worth a failure.
SUPPORTED_ENGINES = ("Vienna", "Vienna2", "EternaFold", "EternaFoldThreshknot", "LinearFoldE")

# Only the DOM and loadPuzzleObject are stubbed; everything else is app.js.
NODE_HARNESS = r"""
const window = {};
%(library)s
const el = { textContent: "", value: "", classList: { add() {}, remove() {} } };
const $ = () => el;
let got = null;
const loadPuzzleObject = (p) => { got = p; };
%(app)s
(async () => {
  const out = [];
  for (let i = 0; i < window.RNANVIL_LIB.count; i++) {
    got = null;
    await openLibPuzzle(i);
    if (!got) throw new Error("row " + i + ": " + el.textContent);
    out.push(got);
  }
  process.stdout.write(JSON.stringify(out));
})().catch((e) => { console.error(e); process.exit(1); });
"""


def read_source(csv_paths: list[Path]) -> dict[str, dict]:
    want: dict[str, dict] = {}
    for p in csv_paths:
        with p.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                rec = {k: (row.get(k) or "").strip() for k in FIELDS}
                if rec["folder"] not in SUPPORTED_ENGINES:
                    continue  # excluded from the library on purpose
                if rec["puzzle_id"] and rec["structure"]:
                    want[rec["puzzle_id"]] = rec
    return want


def decode_python(library_js: str) -> list[dict]:
    def blob(name: str) -> str:
        m = re.search(name + r': "([A-Za-z0-9+/=]+)"', library_js)
        if not m:
            raise SystemExit(f"FAIL: no {name} in library.js")
        return gzip.decompress(base64.b64decode(m.group(1))).decode("utf-8")

    index = json.loads(blob("indexBlob"))
    lines = blob("defsBlob").split("\n")
    if len(index) != len(lines):
        raise SystemExit(f"FAIL: {len(index)} index rows but {len(lines)} definitions")

    out = []
    for (pid, title, author, folder, length), line in zip(index, lines):
        d = json.loads(line)
        s = d["structure"]
        if len(s) != length:
            raise SystemExit(f"FAIL: puzzle {pid}: index length {length}, structure length {len(s)}")
        states = d.get("states", "")
        if states == 1:
            states = f'[{{"type":"pseudoknot","secstruct":"{s}","annotations":[]}}]'
        out.append({
            "puzzle_id": str(pid), "title": title, "author": author, "folder": folder,
            "structure": s,
            "constraints": d.get("constraints", "SHAPE,0"),
            "locks": d.get("locks", "o" * length),
            "begin_sequence": d.get("begin_sequence", "A" * length),
            "states": states,
        })
    return out


def decode_app_js(library_js: str) -> list[dict]:
    app = (WEB_DIR / "app.js").read_text(encoding="utf-8")
    m = re.search(r"  // ---- Offline puzzle library.*?(?=  \(function wireLibrary\(\))", app, re.S)
    if not m:
        raise SystemExit("FAIL: could not find the offline library section in app.js")
    script = NODE_HARNESS % {"library": library_js, "app": m.group(0)}
    r = subprocess.run(["node", "-"], input=script, capture_output=True, text=True, encoding="utf-8")
    if r.returncode:
        raise SystemExit("FAIL: app.js decode failed under node\n" + r.stderr)
    return json.loads(r.stdout)


def compare(label: str, got: list[dict], want: dict[str, dict]) -> bool:
    bad = 0
    seen = set()
    for rec in got:
        pid = rec.get("puzzle_id")
        seen.add(pid)
        src = want.get(pid)
        if rec == src:
            continue
        bad += 1
        diff = [k for k in FIELDS if src is None or rec.get(k) != src[k]]
        print(f"  MISMATCH [{label}] puzzle {pid!r}: {'not in the CSVs' if src is None else diff}")
    missing = want.keys() - seen
    if missing:
        print(f"  MISSING [{label}] {len(missing)} puzzles, e.g. {sorted(missing)[:5]}")
    dupes = len(got) - len(seen)
    if dupes:
        print(f"  DUPLICATE [{label}] {dupes} repeated puzzle ids")
    ok = not (bad or missing or dupes)
    print(f"{label:<7}: {len(got) - bad}/{len(want)} {'EXACT' if ok else 'FAIL'}  ({bad} mismatches)")
    return ok


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", action="append", required=True)
    ap.add_argument("--lib", default=str(WEB_DIR / "library.js"))
    a = ap.parse_args()
    want = read_source([Path(c) for c in a.csv])
    library_js = Path(a.lib).read_text(encoding="utf-8")
    ok = compare("python", decode_python(library_js), want)
    ok = compare("app.js", decode_app_js(library_js), want) and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
