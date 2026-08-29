"""QUASAR Phy-HX - make the transcribed unit strings machine-readable.

Transcription writes what the source prints, which is right. But sources
print unit fields like ``"kN/m2 vs 4.33 predicted overall"`` or
``"percent of 0.006 in. sheet"``, and a caption in a unit field breaks
every consumer downstream while looking perfectly reasonable to a human
reader.

This pass canonicalises the spelling and splits the caption out into
``unit_note``. It is deliberately narrow:

  * **No numeric value is ever touched.** Only ``unit`` strings change,
    and only into a spelling that means the same thing.
  * Every change is printed, and the script is idempotent: running it
    twice changes nothing the second time.
  * Anything it cannot resolve confidently is listed for review rather
    than guessed. A unit guessed wrong is a wrong number wearing a
    confident face.

One judgement call is recorded rather than hidden: the sources write
inches of water without saying which water. The 4 degC and 60 degF
definitions differ by about 0.1 %, so the leaves are set to the 60 degF
definition - US engineering practice of the period - and each one gets a
``unit_note`` saying the source did not state it and what the
alternative would cost.

Usage:
    python validation/normalize_units.py            # dry run, prints all
    python validation/normalize_units.py --write    # apply
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import units as un  # noqa: E402

DATA_DIR = Path(__file__).resolve().parent / "data"

#: Water-column decision, applied to every bare "in H2O" spelling.
WATER_COLUMN = "inH2O_60F"
WATER_NOTE = ("source does not state the water temperature of the inch "
              "of water; set to the 60 degF definition (US engineering "
              "practice of the period). The 4 degC definition would give "
              "a value 0.10 % larger.")

#: Extra spellings that appear only inside captions.
_EXTRA_ALIASES = {
    "in H2O": WATER_COLUMN,
    "inH2O": WATER_COLUMN,
    "inHgA": "inHg_0C",
    "std cc He/s": "std-cc/s",
    "std cc/s": "std-cc/s",
    # A proof pressure IS the differential across the wall, so gauge is
    # the physically right reading here and psid is its unambiguous
    # spelling. The global converter still refuses a bare "psig",
    # because adding a gauge reading to an absolute is the classic way
    # to lose one atmosphere without noticing.
    "psig": "psid",
}

#: Notes attached when a spelling change also records a judgement.
_DECISION_NOTES = {
    "psig": ("published as psig; a proof pressure is the difference "
             "across the wall, so it is stored as psid"),
}

#: Separators that introduce a caption after a perfectly good unit.
_SPLITTERS = (" vs ", " at ", " of ", " above ", " below ", " (", " x ",
              " increase ", " abs", " UA", " gauge")


def _canonical(unit: str) -> tuple[str | None, str | None, str]:
    """Return (canonical_unit, note, reason).

    ``canonical_unit`` is None when nothing defensible could be found.
    """
    raw = unit.strip()

    if raw in _EXTRA_ALIASES:
        target = _EXTRA_ALIASES[raw]
        note = _DECISION_NOTES.get(raw)
        if target == WATER_COLUMN:
            note = WATER_NOTE
        return target, note, "alias"

    try:
        return un.resolve(raw), None, "already canonical"
    except un.UnitError:
        pass

    # Peel a caption off the front-most unit-looking token.
    best = raw
    for sep in _SPLITTERS:
        idx = best.find(sep)
        if idx > 0:
            best = best[:idx]
    best = best.strip().rstrip(".,;")
    if best and best != raw:
        if best in _EXTRA_ALIASES:
            target = _EXTRA_ALIASES[best]
            note = WATER_NOTE if target == WATER_COLUMN else None
            return target, (note or f"published as {raw!r}"), "caption split"
        try:
            return un.resolve(best), f"published as {raw!r}", "caption split"
        except un.UnitError:
            pass
    return None, None, f"cannot resolve {raw!r}"


def process(write: bool = False, data_dir: Path = DATA_DIR) -> int:
    changes: Counter = Counter()
    unresolved: Counter = Counter()
    touched_files: list[str] = []

    for path in sorted(data_dir.glob("*.json")):
        if path.name == "MANIFEST.json":
            continue
        obj = json.loads(path.read_text(encoding="utf-8"))
        n_before = [0]

        def walk(node):
            if isinstance(node, dict):
                if "value" in node and "unit" in node:
                    raw = str(node["unit"])
                    canon, note, reason = _canonical(raw)
                    if canon is None:
                        unresolved[raw] += 1
                    elif canon != raw:
                        node["unit"] = canon
                        if note and "unit_note" not in node:
                            node["unit_note"] = note
                        changes[f"{raw!r} -> {canon!r} ({reason})"] += 1
                        n_before[0] += 1
                for sub in node.values():
                    walk(sub)
            elif isinstance(node, list):
                for sub in node:
                    walk(sub)

        walk(obj)
        if n_before[0]:
            touched_files.append(f"{path.name} ({n_before[0]})")
            if write:
                with open(path, "w", encoding="utf-8", newline="\n") as fh:
                    json.dump(obj, fh, indent=2, ensure_ascii=True)
                    fh.write("\n")

    print("unit normalisation" + ("" if write else "  [DRY RUN]"))
    print("-" * 72)
    for line, count in sorted(changes.items(), key=lambda kv: -kv[1]):
        print(f"  {count:4d}x  {line}")
    print(f"\n  {sum(changes.values())} leaves in "
          f"{len(touched_files)} file(s): {', '.join(touched_files) or '-'}")

    if unresolved:
        print("\n  NEEDS REVIEW - not guessed:")
        for unit, count in sorted(unresolved.items(), key=lambda kv: -kv[1]):
            print(f"    {count:4d}x  {unit!r}")
    else:
        print("\n  nothing left unresolved")

    if write:
        print("\n  rerun validation/build_dataset.py to refresh the hashes")
    return 1 if unresolved else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true",
                    help="apply the changes (default is a dry run)")
    args = ap.parse_args(argv)
    return process(write=args.write)


if __name__ == "__main__":
    raise SystemExit(main())
