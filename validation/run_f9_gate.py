"""QUASAR Phy-HX - the F9 gate, which IS the v0.1 release gate.

The rule, transcribed from the roadmap and not softened:

  * every A and H criterion **green, or amber with a NAMED cause**;
  * **A5, A9 and H13 admit no amber**;
  * a criterion with no measurement behind it is BLOCKED, and BLOCKED is
    not met - silence is not a pass;
  * plus the structural half: at least 300 verification checks, a finite
    `g` over the degenerate populations, bit-reproducibility, and
    `--strict` turning an announced degradation into a failure.

**This gate is expected to fail until the conditions are met, and that
is what a release gate is for.** A gate that passes the day it is
written is measuring the author's optimism. Run it, read the blockers,
and fix them - or decide, in the open, that v0.1 ships without them.

Usage:
    python validation/run_f9_gate.py            # the report
    python validation/run_f9_gate.py --quick    # skip the fuzzing sweep
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))

import campaign as cp               # noqa: E402
import cases as cs                  # noqa: E402

#: The three that may not be amber. Each for its own reason, and none of
#: them is severity theatre.
NO_AMBER = {
    "A5": "the whole point of A5 is that the total can be hit by "
          "compensation. An amber A5 means the breakdown was not "
          "established, which means the total means nothing",
    "A9": "A9 is the geometric half of the premise. Amber here says the "
          "constants may not travel between families, and everything "
          "downstream assumed they do",
    "H13": "H13 IS the premise. If it is not green this is not one "
           "system with many mechanisms",
}

#: The structural bar of A10/H14 at the release.
MIN_CHECKS = 300

CHECKS: list = []


def chk(name: str, ok: bool, detail: str = "") -> bool:
    CHECKS.append((name, bool(ok)))
    print(f"    [{'ok  ' if ok else 'FAIL'}] {name}"
          + (f"   {detail}" if detail else ""))
    return bool(ok)


# =============================================================================


def gate_1_campaign() -> dict:
    print("\n[1] the acceptance campaign, criterion by criterion")
    scores = cp.score_all()
    by_verdict = {}
    for s in scores:
        by_verdict.setdefault(s.verdict, []).append(s)
    for s in scores:
        mark = {"GREEN": "ok  ", "AMBER": "ok  ", "INFO": "ok  ",
                "RED": "FAIL", "BLOCKED": "FAIL"}[s.verdict]
        line = f"{s.criterion.cid:4s} {s.verdict:8s} {s.criterion.what}"
        print(f"    [{mark}] {line}")
        if s.verdict == "BLOCKED":
            waits = ", ".join(s.waits_on) or "-"
            print(f"            waits on {waits}")
    n = len(scores)
    counts = {k: len(v) for k, v in sorted(by_verdict.items())}
    print(f"\n    {n} criteria: " + "  ".join(
        f"{k} {v}" for k, v in counts.items()))
    return {"scores": scores, "counts": counts}


def gate_2_release_rule(scores: list) -> None:
    print("\n[2] the release rule")
    blockers = []
    for s in scores:
        cid = s.criterion.cid
        if s.verdict in ("GREEN", "INFO"):
            continue
        if s.verdict == "AMBER":
            named = bool(s.cause and len(s.cause) > 40)
            chk(f"{cid} amber carries a named cause", named,
                (s.cause[:70] + "...") if s.cause else "no cause given")
            if not named:
                blockers.append((cid, "amber with no named cause"))
            if cid in NO_AMBER:
                chk(f"{cid} is not amber", False, NO_AMBER[cid][:70] + "...")
                blockers.append((cid, "amber, and this criterion admits "
                                      "none"))
            continue
        if s.verdict == "BLOCKED":
            chk(f"{cid} is measured", False,
                "BLOCKED on " + (", ".join(s.waits_on) or "no named data"))
            blockers.append((cid, "blocked: "
                             + (", ".join(s.waits_on) or "no data")))
            continue
        chk(f"{cid} is not red", False, s.cause[:70])
        blockers.append((cid, "red"))
    chk("no criterion is RED",
        not any(s.verdict == "RED" for s in scores))
    return blockers


def gate_3_structural(quick: bool) -> None:
    print("\n[3] the structural half")
    structural = cp._measure_structural(cp.BY_ID["A10"])
    n_checks = structural.detail.get("checks", 0)
    chk(f"at least {MIN_CHECKS} verification checks",
        n_checks >= MIN_CHECKS, f"{n_checks}")
    l0_ms = structural.detail.get("l0_ms_per_point", 99.0)
    chk("L0 stays inside its 1 ms budget", l0_ms <= 1.0,
        f"{l0_ms:.3f} ms/point")
    l1_s = structural.detail.get("l1_s_per_point", 99.0)
    chk("L1 stays inside its 5 s budget", l1_s <= 5.0,
        f"{l1_s:.3f} s/point")
    import contract_hx as ct
    broken = ct._broken_cases()
    rejected = 0
    for _cid, _rule, mutate in broken:
        doc = ct.minimal_valid()
        mutate(doc)
        if ct.validate(doc):
            rejected += 1
    chk("the contract validator rejects every broken case it ships",
        rejected == len(broken) and len(broken) >= 6,
        f"{rejected}/{len(broken)} rejected")

    if quick:
        print("    [--] fuzzing SKIPPED (--quick); the release gate does "
              "not accept a skipped fuzz")
        CHECKS.append(("fuzzing ran", False))
        return
    import fuzz
    t0 = time.perf_counter()
    rep = fuzz.run(n_lhs=500, n_perturb=120, verbose=False)
    chk("every degenerate point rates with finite g or refuses typed",
        rep["clean"],
        f"{rep['n_total']} points in {time.perf_counter() - t0:.1f} s")


def gate_4_reproducible() -> None:
    print("\n[4] bit-reproducibility and honest failure")
    import design_space_hx as ds
    import optimizer_hx as op
    a = op.NSGA2(ds.PlateFinOSF(), ds.recuperator_spec(), pop=16,
                 generations=4, seed=op.SEED).run()
    b = op.NSGA2(ds.PlateFinOSF(), ds.recuperator_spec(), pop=16,
                 generations=4, seed=op.SEED).run()
    same = all(abs(x.f[0] - y.f[0]) == 0.0
               for x, y in zip(a["population"], b["population"]))
    chk("the same seed gives bit-identical objectives", same,
        f"{len(a['population'])} individuals")

    # --strict must turn an announced degradation into a non-zero exit.
    argv = [sys.executable, str(ROOT / "phyhx_cli.py"),
            "--mechanism", "recuperator", "--cycle", "c30",
            "--effectiveness", "0.88", "--dp-budget", "0.03",
            "--envelope", "0.46,0.46,0.34", "--life-hours", "60000",
            "--quick", "--quiet", "--no-color", "--strict"]
    proc = subprocess.run(argv, cwd=str(ROOT), capture_output=True,
                          text=True, timeout=600)
    chk("--strict fails on an announced degradation",
        proc.returncode == 4, f"exit {proc.returncode}")

    blocked = cs.blocked_criteria()
    chk("the case registry still reports what has no data",
        isinstance(blocked, dict),
        ", ".join(sorted(blocked)) or "nothing blocked")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    print("=" * 74)
    print("Phy-HX F9 gate - the v0.1 RELEASE gate")
    print("=" * 74)

    camp = gate_1_campaign()
    blockers = gate_2_release_rule(camp["scores"])
    gate_3_structural(a.quick)
    gate_4_reproducible()

    passed = sum(1 for _, ok in CHECKS if ok)
    print("\n" + "=" * 74)
    print(f"F9 GATE: {passed}/{len(CHECKS)} checks in "
          f"{time.perf_counter() - t0:.1f} s")
    if blockers:
        print("\nRELEASE BLOCKED. What stands between here and v0.1:")
        for cid, why in blockers:
            print(f"  {cid:5s} {why}")
        print("\nEach of these is a decision, not an accident: fix it, or "
              "ship v0.1 with it declared in the README.")
    else:
        print("\nRELEASE RULE MET.")
    print("=" * 74)
    return 0 if (passed == len(CHECKS) and not blockers) else 1


if __name__ == "__main__":                              # pragma: no cover
    sys.exit(main())
