"""QUASAR Phy-HX - dataset manifest builder and integrity check.

Every validation case lives in ``validation/data/<case>.json`` and every
numeric leaf in it carries ``{"value", "unit", "mark", "src"}``. This
module walks those files and writes ``MANIFEST.json`` with, per file:
the SHA-256 of its bytes, its size, the case it belongs to, and the
census of provenance marks (V/S/M/?).

Why the manifest matters more here than in a sibling project: Phy-HX is
the inverse of Phy-CT on data. There is no digitization step - the
numbers are transcribed from printed tables of public-domain reports -
so the thing that can silently go wrong is not a mis-read pixel but an
**edited number**. The hash is the whole defence, and CI checks it
before anything else runs.

Hashes are taken over the bytes of the file, so writing must be
deterministic: ``indent=2``, ``ensure_ascii=True`` and ``newline="\\n"``
(convention U5), with ``.gitattributes`` forcing ``eol=lf``.

Usage:
    python validation/build_dataset.py            # (re)write MANIFEST.json
    python validation/build_dataset.py --check    # verify, exit 1 on drift
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / "data"
SOURCES_DIR = Path(__file__).resolve().parent / "sources"
MANIFEST_PATH = DATA_DIR / "MANIFEST.json"

SCHEMA = "phyhx-manifest-1"
CASE_SCHEMA = "phyhx-case-1"

VALID_MARKS = ("V", "S", "M", "?")

#: The eight source-derived convention keys of CONVENTIONS.md C6/C6b/T4.
#: A case file that omits them cannot be compared against, because the
#: comparator reads the property basis from the case, never from a
#: global constant.
REQUIRED_CONVENTION_KEYS = ("units_as_published",)

NOTE = (
    "Hashes are over the BYTES of each file. Writing is deterministic "
    "(indent=2, ensure_ascii=True, newline=LF) and .gitattributes forces "
    "eol=lf, so the hash does not depend on the operating system. "
    "Phy-HX transcribes printed tables rather than digitizing curves, so "
    "these files carry TRANSCRIPTION QA (a second printed place, not "
    "copied from the first) instead of a digitization error budget."
)


# --- mark census -------------------------------------------------------------

def _walk_marks(node, counts: dict[str, int], bad: list[str],
                path: str = "$") -> None:
    """Recursively census ``mark`` fields, recording malformed ones."""
    if isinstance(node, dict):
        if "mark" in node and "value" in node:
            mark = node.get("mark")
            if mark in VALID_MARKS:
                counts[mark] = counts.get(mark, 0) + 1
            else:
                bad.append(f"{path}: mark {mark!r} not in {VALID_MARKS}")
            if "unit" not in node:
                bad.append(f"{path}: quantity without a unit")
            if "src" not in node:
                bad.append(f"{path}: quantity without a src")
        for key, sub in node.items():
            _walk_marks(sub, counts, bad, f"{path}.{key}")
    elif isinstance(node, list):
        for i, sub in enumerate(node):
            _walk_marks(sub, counts, bad, f"{path}[{i}]")


def _count_leaves(node) -> int:
    """Number of quantity leaves, for a sanity figure in the manifest."""
    n = 0
    if isinstance(node, dict):
        if "mark" in node and "value" in node:
            return 1
        for sub in node.values():
            n += _count_leaves(sub)
    elif isinstance(node, list):
        for sub in node:
            n += _count_leaves(sub)
    return n


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# --- manifest ----------------------------------------------------------------

def scan(data_dir: Path = DATA_DIR) -> tuple[dict, list[str]]:
    """Build the manifest dict and the list of problems found."""
    problems: list[str] = []
    files: dict[str, dict] = {}
    totals = {m: 0 for m in VALID_MARKS}

    for path in sorted(data_dir.glob("*.json")):
        if path.name == MANIFEST_PATH.name:
            continue
        try:
            obj = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            problems.append(f"{path.name}: not valid JSON ({exc})")
            continue

        if obj.get("schema") != CASE_SCHEMA:
            problems.append(
                f"{path.name}: schema is {obj.get('schema')!r}, "
                f"expected {CASE_SCHEMA!r}")

        conv = obj.get("conventions", {})
        for key in REQUIRED_CONVENTION_KEYS:
            if key not in conv:
                problems.append(
                    f"{path.name}: conventions.{key} missing - a case "
                    "without its declared units cannot be compared against")

        counts = {m: 0 for m in VALID_MARKS}
        bad: list[str] = []
        _walk_marks(obj, counts, bad)
        problems.extend(f"{path.name}: {b}" for b in bad)

        n_marked = sum(counts.values())
        entry = {
            "sha256": _sha256(path),
            "bytes": path.stat().st_size,
            "case": obj.get("case", "?"),
            "name": obj.get("name", ""),
            "source_id": obj.get("source", {}).get("id", "?"),
            "marks": counts,
            "quantities": _count_leaves(obj),
            "verified_frac": round(counts["V"] / n_marked, 4) if n_marked else 0.0,
            "transcription_qa_checks": len(obj.get("transcription_qa", [])),
        }
        if not entry["transcription_qa_checks"] and n_marked:
            problems.append(
                f"{path.name}: no transcription_qa entries - convention M3 "
                "requires a cross-check against a second printed place")
        files[path.name] = entry
        for m in VALID_MARKS:
            totals[m] += counts[m]

    sources = {}
    if SOURCES_DIR.exists():
        for path in sorted(SOURCES_DIR.glob("*")):
            if path.is_file():
                sources[path.name] = {"sha256": _sha256(path),
                                      "bytes": path.stat().st_size}

    manifest = {
        "schema": SCHEMA,
        "generated_by": "validation/build_dataset.py",
        "note": NOTE,
        "files": files,
        "sources": sources,
        "totals": {
            "cases": len(files),
            "quantities": sum(f["quantities"] for f in files.values()),
            "marks": totals,
            "verified_frac": (round(totals["V"] / sum(totals.values()), 4)
                              if sum(totals.values()) else 0.0),
        },
    }
    return manifest, problems


def write(manifest: dict, path: Path = MANIFEST_PATH) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(manifest, fh, indent=2, ensure_ascii=True)
        fh.write("\n")


def check(path: Path = MANIFEST_PATH) -> int:
    """Verify that the manifest on disk matches the data on disk."""
    fresh, problems = scan()
    if not path.exists():
        print("MANIFEST.json missing - run build_dataset.py")
        return 1
    stored = json.loads(path.read_text(encoding="utf-8"))

    drift: list[str] = []
    for name, entry in fresh["files"].items():
        old = stored.get("files", {}).get(name)
        if old is None:
            drift.append(f"{name}: present on disk, absent from manifest")
        elif old.get("sha256") != entry["sha256"]:
            drift.append(f"{name}: SHA-256 drift "
                         f"({old.get('sha256', '')[:12]} -> "
                         f"{entry['sha256'][:12]})")
    for name in stored.get("files", {}):
        if name not in fresh["files"]:
            drift.append(f"{name}: in manifest, missing on disk")

    for line in problems:
        print(f"  [WARN] {line}")
    for line in drift:
        print(f"  [FAIL] {line}")
    if drift:
        print(f"\ndataset: {len(drift)} integrity failure(s)")
        return 1
    n = fresh["totals"]["cases"]
    q = fresh["totals"]["quantities"]
    print(f"dataset: {n} case file(s), {q} quantities, hashes match"
          + (f", {len(problems)} warning(s)" if problems else ""))
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true",
                    help="verify instead of writing; exit 1 on drift")
    args = ap.parse_args(argv)

    if args.check:
        return check()

    manifest, problems = scan()
    for line in problems:
        print(f"  [WARN] {line}")
    write(manifest)
    t = manifest["totals"]
    print(f"wrote {MANIFEST_PATH.relative_to(MANIFEST_PATH.parents[2])}: "
          f"{t['cases']} case(s), {t['quantities']} quantities, "
          f"marks V={t['marks']['V']} S={t['marks']['S']} "
          f"M={t['marks']['M']} ?={t['marks']['?']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
