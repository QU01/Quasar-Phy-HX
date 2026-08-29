"""QUASAR Phy-HX - the F3 gate, run.

Three things have to be true before layers 2-4 are used for anything,
and this script measures all three rather than asserting them:

  1. **The quality gate passes per Mondrian cell, and the conformal
     coverage is the coverage it claims.** Measured on a synthetic
     benchmark, because F3 has no L1 or L2 to be a truth yet - that is
     F5 and F7 - and calibrating against the model being calibrated
     would produce a coverage number that means nothing.

  2. **A first end-to-end L0 run exists**: both v0.1 families posed the
     SAME frozen sizing problem, optimised inside each family, then one
     joint non-dominated sort. What comes out of stage 1 includes the
     map report 04 asks for - which families cannot meet the spec at all
     - and on this spec that map has an entry.

  3. **Report 04's [?]-4 is answered with data.** The report proposes
     ordering the joint front on the pessimistic merit and then says
     plainly that nobody has measured whether that CHANGES the front -
     which family wins - or merely SHIFTS it. It asks for a SYNTHETIC
     case of two families with very different bands, and that is what
     section 3 builds: one real population, relabelled into two
     populations that differ only in declared band and in mean merit,
     with the band ratio swept until the winner flips.

Usage:
    python validation/run_f3_gate.py
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
for extra in (str(ROOT), str(ROOT / "validation")):
    if extra not in sys.path:
        sys.path.insert(0, extra)

import design_space_hx as ds                  # noqa: E402
import guardrails_hx as gr                    # noqa: E402
import optimizer_hx as op                     # noqa: E402

POP = 48
GENERATIONS = 30


def rule(title: str) -> None:
    print("\n" + "=" * 74)
    print(title)
    print("=" * 74)


# --- 1. the Mondrian gate on the synthetic benchmark -------------------------


def mondrian_gate() -> dict:
    rng = np.random.default_rng(op.SEED)
    cells = op._synthetic_cells(rng, n_per_cell=300)
    per_cell = {}
    for cell, blob in cells.items():
        sur = op.EnsembleSurrogate(seed=op.SEED)
        met = sur.fit(blob["X"], blob["y"],
                      rng=np.random.default_rng(op.SEED))
        mu, sd = sur.predict(blob["X"])
        per_cell[cell] = {
            "residuals": blob["y"] - mu,
            "sigmas": op.combined_sigma(sd, mu, blob["band"]),
            "r2": met["r2"], "band": blob["band"]}
    mc = op.MondrianConformal().fit(per_cell)
    gate = mc.gate()

    print(f"  cells: {len(mc.reports)}   global quantile "
          f"{mc.global_quantile:.3f}")
    for cell, rep in mc.reports.items():
        print(f"    {str(cell):26s} n={rep.n:4d}  q={rep.q_conformal:5.3f}  "
              f"R2={np.round(rep.r2, 4).tolist()}  "
              f"coverage={rep.coverage:.3f}  reliability "
              f"{rep.reliability_gap_raw:.3f} -> {rep.reliability_gap:.3f}  "
              f"[{rep.status}]")
    for k, v in mc.dilution().items():
        print(f"    a global quantile would charge {k} {v:.2f}x its own")
    print(f"  GATE: {'PASS' if gate['passed'] else 'FAIL'}"
          + ("" if gate["passed"] else f"  blocking {gate['blocking_cells']}"))
    return {"mc": mc, "gate": gate}


# --- 2. the end-to-end run ---------------------------------------------------


def families_for(spec):
    plate = ds.PlateFinOSF()
    plate.metal = "aluminium_3003"
    coil = ds.LouveredFinTube("dry", n_circuits=None)
    return [plate, coil]


def optimise(spec, families) -> dict:
    out = {}
    for fam in families:
        t0 = time.perf_counter()
        run = op.NSGA2(fam, spec, pop=POP, generations=GENERATIONS,
                       seed=op.SEED, use_pessimistic=True).run()
        dt = time.perf_counter() - t0
        feas = [i for i in run["population"] if i.feasible]
        line = (f"    {fam.family_id:22s} {run['evaluations']:5d} L0 evals "
                f"in {dt:5.1f} s   feasible {len(feas):3d}/"
                f"{len(run['population'])}")
        if feas:
            best = min(feas, key=lambda i: i.f[0])
            line += (f"   best UA {best.rec['ua']:6.0f} W/K  "
                     f"mass {best.f[2]:5.2f} kg")
        else:
            worst = min(run["population"], key=lambda i: i.v)
            names = ds.constraint_names(fam, spec)
            binding = [n for n, v in zip(names, worst.g) if v > 0]
            line += (f"   NONE - min violation {worst.v:.4f} on "
                     f"{', '.join(binding)}")
            line += (f"\n{'':26s}reached UA {worst.rec['ua']:.0f} W/K "
                     f"against {spec.ua_required:.0f} required")
        print(line)
        out[fam.family_id] = run
    return out


def describe(ind) -> str:
    r = ind.rec
    return (f"{ind.family:22s} deficit {ind.f[0]:+.4f}  "
            f"W_b {ind.f[1]:8.1f} W  mass {ind.f[2]:6.2f} kg  "
            f"UA {r['ua']:7.1f}  band(UA) {100*r['bands']['ua']:5.1f} %")


# --- 3. the controlled [?]-4 experiment --------------------------------------


def relabel(individuals, family: str, band_factor: float,
            merit_gain: float = 0.0):
    """Copies of one real population under a declared band and a mean.

    `merit_gain` makes a population strictly BETTER on every objective by
    that fraction, which is what sets up report 04's contrarian claim:
    a narrow-banded surface can dominate a wide-banded one that has the
    better central value. Without a mean advantage the experiment is
    trivial - of course the narrow band wins - and it would answer
    nothing.
    """
    out = []
    for i in individuals:
        f = i.f - merit_gain * np.abs(i.f)
        out.append(op.Individual(theta=i.theta, rec=i.rec, f=f,
                                 b=i.b * float(band_factor), g=i.g, v=i.v,
                                 family=family, mode=i.mode))
    return out


def crossover_sweep(population, gains=(0.02, 0.05, 0.10),
                    ratios=(1.0, 1.1, 1.2, 1.4, 1.7, 2.0, 3.0, 4.6)) -> dict:
    rows = {}
    for gain in gains:
        row = []
        for k in ratios:
            pool = (relabel(population, "narrow_band", 1.0, 0.0)
                    + relabel(population, "wide_band", k, gain))
            cmp = op.front_comparison(pool)
            share = cmp["composition_pessimistic"].get("narrow_band", 0.0)
            row.append((k, cmp["winner_pessimistic"], share))
        rows[gain] = row
    return rows


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    rule("F3 GATE 1 - quality gate and conformal coverage, per Mondrian cell")
    print("  The truth here is SYNTHETIC and that is a declaration, not a")
    print("  shortcut: F3 has no L1 or L2 to calibrate against.")
    m = mondrian_gate()

    rule("F3 GATE 2 - first end-to-end L0 run, two families, ONE frozen spec")
    spec = ds.intercooler_spec()
    families = families_for(spec)
    print(f"  spec: {spec.name}   UA_req {spec.ua_required:.0f} W/K   "
          f"Dp budgets {spec.dp_budget_hot:.0f} / "
          f"{spec.dp_budget_cold:.0f} Pa")
    print(f"  envelope {spec.envelope} m   inventory axis "
          f"{spec.inventory_axis}   mass limit {spec.mass_max:.0f} kg")
    print("\n  stage 2 - NSGA-II inside each family, PESSIMISTIC merit:")
    runs = optimise(spec, families)

    pool = [i for r in runs.values() for i in r["population"] if i.feasible]
    front = op.joint_front(pool, use_pessimistic=True)
    present = sorted({i.family for i in front})
    print(f"\n  stage 3 - joint front over {len(pool)} feasible designs: "
          f"{len(front)} points, families {present}")
    for ind in sorted(front, key=lambda i: i.f[0])[:5]:
        print("    " + describe(ind))
    if len(present) < 2:
        print("\n  STAGE 1 MAP - the entry report 04 asks for: a family that")
        print("  cannot meet the spec anywhere in its box. It is not a")
        print("  failure of the comparison, it IS the comparison: a")
        print("  round-tube fin coil is a liquid-to-air machine, its")
        print("  in-tube gas coefficient and its in-tube area are both")
        print("  small, and no correlation band is involved in that")
        print("  verdict. Posing the two families one spec is what made")
        print("  the statement checkable.")

    rule("F3 GATE 3 - report 04 [?]-4: does the pessimistic front REORDER?")
    print("  Controlled synthetic case, as the report asks for. ONE real")
    print("  population of feasible designs is relabelled twice: a")
    print("  narrow-band family, and a wide-band family that is strictly")
    print("  BETTER on every objective by a declared margin. Only the")
    print("  band ratio moves. If the pessimistic front merely shifted,")
    print("  the wide family would keep the front at every ratio.\n")
    base = [i for i in pool if i.feasible]
    sweep = crossover_sweep(base)
    print(f"    {'mean advantage':>16s} | "
          + "  ".join(f"x{k:<4.1f}" for k, _, _ in sweep[0.02]))
    for gain, row in sweep.items():
        cells = []
        for k, winner, share in row:
            tag = "N" if winner == "narrow_band" else "W"
            cells.append(f"{tag}{100*share:3.0f}%")
        print(f"    {100*gain:14.0f} % | " + "  ".join(f"{c:<6s}"
                                                      for c in cells))
    print("\n    N = the narrow-banded family holds the pessimistic front")
    print("    W = the wide-banded one does; the % is the narrow family's")
    print("    share of the front.")

    crossovers = {}
    for gain, row in sweep.items():
        flip = [k for k, w, _ in row if w == "narrow_band"]
        crossovers[gain] = min(flip) if flip else None

    rule("F3 GATE 3b - the value of reducing the uncertainty")
    v = op.value_of_reducing_uncertainty(pool)
    for name, rel, absg in zip(v["objectives"], v["relative_gap"],
                               v["absolute_gap"]):
        print(f"    {name:22s} optimistic-to-pessimistic gap "
              f"{absg:10.3f} ({100*rel:5.1f} % of the axis)")
    print("    band attribution over the recommended front:")
    for k, val in sorted(v["band_attribution"].items(),
                         key=lambda kv: -kv[1]):
        print(f"      {k:12s} {100*val:5.1f} % of the width")

    rule("F3 GATE 4 - the guardrail panels for the recommended design")
    best = sorted(front, key=lambda i: i.f[0])[0]
    print(gr.render(gr.all_panels([best.rec])))

    rule("VERDICT")
    ok_gate = m["gate"]["passed"]
    ok_run = len(front) >= 3 and len(pool) >= 20
    answered = any(c is not None for c in crossovers.values())
    print(f"  1. per-cell quality gate and conformal coverage   : "
          f"{'PASS' if ok_gate else 'FAIL'}")
    print(f"  2. first end-to-end L0 run, two families, one spec: "
          f"{'PASS' if ok_run else 'FAIL'}")
    print(f"  3. [?]-4 answered with data                       : "
          f"{'ANSWERED' if answered else 'NOT ANSWERED'}")
    for gain, k in sorted(crossovers.items()):
        if k is None:
            print(f"     - at a {100*gain:.0f} % mean advantage the wide "
                  "family keeps the front at every ratio tested: within "
                  "this range the")
            print("       pessimistic merit only SHIFTS.")
        else:
            print(f"     - at a {100*gain:.0f} % mean advantage the front "
                  f"REORDERS once the band ratio passes {k:.1f}x.")
    ratio_table = 0.349 / 0.0755
    print(f"\n     The frozen band table contains a ratio of "
          f"{ratio_table:.1f}x between a boiling correlation on a foreign")
    print("     basis and a louvered single-phase one. Compared with the "
          "crossovers above,")
    smallest = [k for k in crossovers.values() if k is not None]
    if smallest and min(smallest) <= ratio_table:
        print("     that ratio is PAST the crossover, so pessimistic "
              "dominance changes which")
        print("     family wins and stays the DEFAULT - it is not a "
              "secondary panel.")
    else:
        print("     that ratio is BELOW every crossover measured, so on "
              "these objectives the")
        print("     pessimistic merit shifts rather than reorders, and it "
              "degrades to a panel.")
    return 0 if (ok_gate and ok_run) else 1


if __name__ == "__main__":
    raise SystemExit(main())
