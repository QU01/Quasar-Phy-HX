"""QUASAR Phy-HX - the F6 gate: layer 5c (HXDesigner on PicoGK).

Seven gates over the AM case (the recuperator patch re-routed to
AM_LPBF, `am_case.py`):

  1  The AM contract VALIDATES - and rule R5 already earned its keep
     rejecting the first draft (SS316L at 600 C vs a 630 C inlet).
  2  --profile-json, pure mathematics: patch bookkeeping, targets,
     analytic manufacturability (downskin from the declared shapes,
     never measured on a mesh).
  3  S1-S5 green on the HEALTHY solid, at the voxel the wall rule
     demands (h <= t_plate / 2).
  4  The checks BITE: a drilled plate and the report-05 SS3.2b
     box-clip pattern must both be caught, by the right check. A
     verifier that has only ever seen good parts has demonstrated
     nothing (the G12 lesson of F4, applied to voxels).
  5  Parity: the VOID-surface area against the analytic target - the
     like-for-like AREA parity F4 refused, payable only once the cell
     is built as the void (LEAP71 pattern 1). Plus the symmetric-
     separation audit and the pattern volume relation.
  6  Interference: print features never invade a fluid channel.
  7  The dry print: every part voxelised and written to STL with its
     volume logged.

Without dotnet or the compiled solution this DEGRADES WITH A WARNING
and exits 0 (a CI without .NET still runs gates 1); with
PHYHX_REQUIRE_5C=1 the absence is a FAILURE.

    python validation/run_f6_gate.py                 # everything
    python validation/run_f6_gate.py --profile-only  # gates 1-2
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))

import am_case                                   # noqa: E402
import contract_hx as cx                         # noqa: E402

REQUIRE = os.environ.get("PHYHX_REQUIRE_5C", "") not in ("", "0")
DLL = ROOT / "HXDesigner" / "HXDesigner.Example" / "bin" / "Debug" \
    / "net9.0-windows" / "HXDesigner.Example.dll"
WORK = HERE / "work"
OUT = WORK / "f6_out"

#: The gate runs the DEVELOPMENT-SCALE case by default (the AM
#: contract scaled x3 [M]): same code paths, same checks, walls at
#: 3x, so the inter-fluid wall rule t >= 2h allows a 3x voxel and
#: the whole evidence set lands in minutes. --full runs the real
#: contract at its real voxel (the timed heavyweight). Either way
#: the sealing voxel is DERIVED from the rule, never chosen for
#: speed: the first smoke ran 0.3 mm against 0.2 mm plates and the
#: sub-voxel walls dissolved.
TEST_SCALE = 3.0
PATCH = "1,6,2"

_fails: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    print(f"  [{'OK ' if ok else 'NO '}] {name}"
          + (f"  {detail}" if detail else ""))
    if not ok:
        _fails.append(name)


def dotnet() -> str | None:
    exe = shutil.which("dotnet")
    if exe is None or not DLL.exists():
        why = ("dotnet not found" if exe is None else
               f"solution not built ({DLL.name} missing; run "
               "'dotnet build HXDesigner/HXDesigner.sln')")
        if REQUIRE:
            check("5c available (PHYHX_REQUIRE_5C=1)", False, why)
            return None
        print(f"  [--] 5c voxel gates SKIPPED with a warning: {why}")
        return None
    return exe


def run_dll(exe: str, args: list[str], timeout: int = 3600) -> str:
    cmd = [exe, str(DLL)] + args
    r = subprocess.run(cmd, capture_output=True, text=True,
                       timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)}\n{r.stdout}\n{r.stderr}")
    return r.stdout


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile-only", action="store_true")
    ap.add_argument("--full", action="store_true",
                    help="run the REAL contract at its real voxel "
                         "instead of the x3 development-scale case")
    args = ap.parse_args(argv)

    print("F6 GATE - layer 5c: the void is the design, "
          "the wall is derived, the seal is PROVEN")
    print("=" * 74)

    # ---- gate 1: the AM contract ----
    print("\n=== Gate 1: the AM case contract ===")
    doc = am_case.build_am_contract()
    errs = cx.validate(doc)
    check("AM contract validates (route AM_LPBF, IN625, LOD D "
          "declared)", errs == [] and doc["manufacturing"]["route"]
          == "AM_LPBF"
          and doc["materials"]["core"]["id"] == "IN625")
    print("      (R5 rejected the first draft of this case - SS316L "
          "at 600 C vs the 630 C inlet -")
    print("       which is the validator earning its keep, recorded "
          "in am_case.py)")
    am_case.write_am_contract(WORK / "phyhx_am_contract.json")
    if args.full:
        contract = WORK / "phyhx_am_contract.json"
        doc_run = doc
        print("      running the REAL contract (--full)")
    else:
        contract = am_case.write_test_contract(
            WORK / "phyhx_test_contract.json", TEST_SCALE)
        doc_run = am_case.build_test_contract(TEST_SCALE)
        print(f"      running the DEVELOPMENT-SCALE x{TEST_SCALE:g} "
              "case (use --full for the real one)")
    # The sealing voxel comes from the RULE: the critical wall is
    # the separating plate (derived from the pattern basis, one
    # source of truth), and t >= 2h gives h = plate / 2.
    th = dict(zip(doc_run["design_vector"]["names"],
                  doc_run["design_vector"]["values"]))
    plate_mm = (doc_run["core"]["pattern"]["basis_vectors_mm"][1][1]
                - 1e3 * (th["plate_spacing_hot"]
                         + th["plate_spacing_cold"])) / 2.0
    seal_voxel = round(plate_mm / 2.0, 4)

    exe = dotnet()
    if exe is None:
        return finish(skipped=not REQUIRE)

    # ---- gate 2: profile (pure mathematics) ----
    print("\n=== Gate 2: --profile-json (no PicoGK runtime) ===")
    prof = json.loads(run_dll(exe, [str(contract), "--profile-json",
                                    "--patch", PATCH]))
    pp = [int(x) for x in PATCH.split(",")]
    check("patch bookkeeping consistent",
          prof["patch"]["pattern_cells"]
          == pp[0] * pp[1] * pp[2] and prof["validate"] == "ok")
    bad = [m for m in prof["manufacturability"]
           if m["status"] == "fail"]
    warns = [m["name"] for m in prof["manufacturability"]
             if m["status"] == "warn"]
    check(f"analytic manufacturability: 0 fails "
          f"({len(warns)} declared warns: {warns})", not bad)
    check("contract voxel obeys the wall rule "
          f"(print {prof['voxel']['print_mm']} mm vs plate/2 = "
          f"{plate_mm / 2.0:.4g} mm of the contract BEING RUN)",
          prof["voxel"]["print_mm"] <= plate_mm / 2.0 + 1e-9)

    if args.profile_only:
        return finish(profile_only=True)

    # ---- gates 3-7: ONE process, the voids paid for once ----
    # The demo patch is 2 strips ON PURPOSE: every channel then meets
    # a distributor and S5 is legitimately green. The 3-strip variant
    # runs separately as a NEGATIVE test, because S5 discovered a
    # real finding there: interior-strip powder can only leave
    # through the p/2 - t overlap windows (0.76 mm on the real
    # geometry, against a 1.0 mm d_min floor).
    dmin = 1.0 * (TEST_SCALE if not args.full else 1.0)
    print(f"\n=== Gates 3-7: --f6-all at {seal_voxel} mm, "
          f"d_min {dmin} mm (one process) ===")
    t0 = time.perf_counter()
    run_dll(exe, [str(contract), str(OUT), str(seal_voxel),
                  "--patch", PATCH, "--depowder-dmin", str(dmin),
                  "--f6-all"], timeout=7200)
    dt_all = time.perf_counter() - t0
    print(f"      ({dt_all:.0f} s for the whole evidence set)")

    def load(name: str, base: Path = OUT) -> dict:
        return json.loads((base / name).read_text(encoding="utf-8"))

    # gate 3: S1-S5 on the healthy solid.
    print("\n  Gate 3: S1-S5, healthy solid")
    seal = load("f6_seal.json")
    print(f"      reader self-calibration: {seal['reader']}")
    for sname in ("S1", "S2", "S3", "S4", "S5"):
        det = {k: v for k, v in seal[sname].items()
               if k not in ("pass", "d_min_mark")}
        check(f"{sname} {json.dumps(det)[:86]}", seal[sname]["pass"])

    # gate 4: the checks BITE - two sabotages plus the S5 finding.
    print("\n  Gate 4: sabotage and the depowder finding - "
          "the checks must CATCH")
    hole = load("f6_seal_hole.json")
    check("a drilled inter-fluid plate is CAUGHT "
          f"(S2: {hole['S2']['detail'][:58]})",
          not hole["S2"]["pass"] and "MERGED" in hole["S2"]["detail"])
    clip = load("f6_seal_clip.json")
    check("the SS3.2b box-clip (silent-leak pattern) is CAUGHT "
          f"(S2: {clip['S2']['detail'][:58]})",
          not clip["S2"]["pass"]
          and "OUTSIDE" in clip["S2"]["detail"])

    neg_dir = WORK / "f6_neg"
    neg_dir.mkdir(parents=True, exist_ok=True)
    run_dll(exe, [str(contract), str(neg_dir), str(seal_voxel),
                  "--patch", "1,6,3", "--depowder-dmin", str(dmin),
                  "--sealing-json", str(neg_dir / "seal3.json")],
            timeout=7200)
    neg = json.loads((neg_dir / "seal3.json").read_text("utf-8"))
    check("S5 CATCHES the interior-strip powder trap on the 3-strip "
          f"variant ({neg['S5']['orphan_pockets']} pockets: the only "
          "exits are the p/2 - t overlap windows, 0.76 mm real "
          "against d_min 1.0 [?])",
          not neg["S5"]["pass"] and neg["S5"]["orphan_pockets"] > 0)

    # gate 5: parity at the fine voxel, interior window.
    print("\n  Gate 5: parity - the F4 area debt, MEASURED at last")
    fine_dir = WORK / "f6_fine_gate"
    fine_dir.mkdir(parents=True, exist_ok=True)
    fine_voxel = round(seal_voxel / 2.0, 4)
    run_dll(exe, [str(contract), str(fine_dir), str(fine_voxel),
                  "--patch", "1,8,4", "--parity-json",
                  str(fine_dir / "parity.json")], timeout=7200)
    par = json.loads((fine_dir / "parity.json").read_text("utf-8"))
    pi = par["pattern_relation_interior"]
    check(f"pattern volume, interior window, BY MESH: "
          f"{100 * pi['err']:+.2f} % (band +-2.5 %; the native "
          f"volume reads {100 * pi['err_native']:+.1f} % and is the "
          "known liar after booleans)", abs(pi["err"]) <= 0.025)
    for side in ("hot", "cold"):
        sd = par[side]
        check(f"{side} area, interior window: "
              f"{100 * sd['area_interior_err']:+.2f} % - measured "
              "like for like AS F4 ASKED; the excess over the "
              "catalogue formula is REAL fold surface (crest steps, "
              "strip edges) that j/f data never charged for, so the "
              "declared convention band is 15 %",
              abs(sd["area_interior_err"]) <= 0.15)
        check(f"{side} symmetric separation shaved "
              f"{100 * sd['area_shave_frac']:.3f} % (<= 1 %)",
              sd["area_shave_frac"] <= 0.01)
    print("      (full-window numbers, published as the patch edge "
          "belt: pattern "
          f"{100 * par['pattern_relation']['err']:+.1f} %, area "
          f"{100 * par['hot']['area_err']:+.1f} %)")

    # gate 6: interference.
    print("\n  Gate 6: print features vs fluid")
    inter = load("f6_interference.json")
    for pair in inter["pairs"]:
        check(f"{pair['pair']}: {pair['overlap_mm3']:.3f} mm3 "
              "(the first strut design started ON the bore surface "
              "and this check caught it)", pair["pass"])

    # gate 7: the dry print.
    print("\n  Gate 7: dry print")
    stls = sorted(OUT.glob("hx_patch*.stl"))
    check(f"{len(stls)} STLs written "
          f"({', '.join(x.name for x in stls)})", len(stls) >= 5)

    return finish()


def finish(skipped: bool = False, profile_only: bool = False) -> int:
    print("\n" + "=" * 74)
    if _fails:
        print(f"F6 GATE: {len(_fails)} checks FAILED")
        for n in _fails:
            print("  NO  " + n)
        return 1
    if skipped:
        print("F6 GATE: profile gates green; voxel gates skipped "
              "with a warning (no 5c toolchain).")
        return 0
    if profile_only:
        print("F6 GATE: profile gates green (--profile-only); run "
              "without the flag for the voxel gates.")
        return 0
    print("F6 GATE: all checks green. The void is the design, the "
          "wall is derived,")
    print("  the seal is proven ON THE FINAL SOLID, the checks were "
          "shown to bite,")
    print("  and the area parity F4 refused is now measured like "
          "for like.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
