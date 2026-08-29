"""QUASAR Phy-HX - F9.3: degenerate theta, typed failure, finite g.

The optimiser walks a nine-dimensional box and it will visit corners no
designer would draw. What must never happen is that one of those corners
produces a NUMBER: a NaN that propagates, an infinite constraint that
poisons the sort, a silent zero, or a traceback with no type. Either the
physics evaluates, or the module refuses with a TYPED failure the caller
can catch and name.

**Three populations, because they fail differently.**

  1. **LHS(500)** over the whole box - the bulk test. Criterion H14 asks
     for `g` finite over exactly this.
  2. **The corners** - 2^d is 512 in nine dimensions, so all of them are
     visited. Corners are where two bounds meet and where the ratios
     that closures are written in terms of go to zero or to infinity.
  3. **Perturbations of feasible designs** - the population the
     optimiser actually breeds from, pushed just outside. A model that
     is robust in the wilderness and fragile next to the answer is
     fragile where it matters.

**What counts as a pass.** Not "it did not crash". A point passes if it
either produced a record whose objectives and constraints are all
finite, or raised one of the module's own typed exceptions. A bare
`ValueError` from numpy, a `KeyError`, or anything that returns NaN is a
FAILURE and is reported with the theta that produced it.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))

import design_space_hx as ds        # noqa: E402
import optimizer_hx as op           # noqa: E402
from interfaces_hx import (ContractError, InfeasibleDesign,  # noqa: E402
                           PhyHXError)

#: The failures a family module is ALLOWED to raise. Anything else is a
#: defect: it means the module did not recognise its own degenerate case
#: and let a library exception out instead of naming the problem.
TYPED = (InfeasibleDesign, ContractError, PhyHXError)

SEED = op.SEED


def _families():
    plate = ds.PlateFinOSF()
    coil = ds.LouveredFinTube("dry", n_circuits=None)
    return [(plate, ds.recuperator_spec()), (coil, ds.radiator_spec())]


def lhs(n: int, family, rng) -> np.ndarray:
    lo, hi = family.bounds[:, 0], family.bounds[:, 1]
    d = len(lo)
    cut = (np.arange(n)[:, None] + rng.random((n, d))) / n
    for j in range(d):
        rng.shuffle(cut[:, j])
    return lo + cut * (hi - lo)


def corners(family) -> np.ndarray:
    """Every corner of the box. Nine dimensions is 512 of them, which is
    cheap enough to visit exhaustively - and exhaustive beats sampled,
    because the corner that breaks is never the one you would have
    sampled."""
    lo, hi = family.bounds[:, 0], family.bounds[:, 1]
    d = len(lo)
    out = np.empty((2 ** d, d))
    for i in range(2 ** d):
        out[i] = [hi[j] if (i >> j) & 1 else lo[j] for j in range(d)]
    return out


def perturbations(family, spec, rng, n: int = 120,
                  scale: float = 0.35) -> np.ndarray:
    """Feasible designs, pushed out. The population the optimiser breeds
    from, displaced by a third of the box - far enough to leave the
    feasible set, close enough that the physics is still nearly the same
    physics."""
    run = op.NSGA2(family, spec, pop=24, generations=4, seed=SEED).run()
    feas = [i for i in run["population"] if i.feasible] or run["population"]
    lo, hi = family.bounds[:, 0], family.bounds[:, 1]
    span = hi - lo
    out = []
    for k in range(n):
        base = feas[k % len(feas)].theta
        out.append(base + scale * span * rng.normal(size=len(lo)))
    return np.array(out)


def probe(family, spec, theta) -> dict:
    """One point. Returns what happened, never raises."""
    try:
        rec = ds.evaluate(family, theta, spec)
    except TYPED as exc:
        return {"outcome": "typed", "exc": type(exc).__name__}
    except Exception as exc:                             # noqa: BLE001
        return {"outcome": "untyped", "exc": f"{type(exc).__name__}: {exc}",
                "theta": np.asarray(theta, dtype=float).tolist()}
    try:
        f = ds.objectives(rec, spec)
        b = ds.objective_bands(rec, spec)
        g = ds.constraints(family, rec, spec)
        v = ds.violation(g)
    except TYPED as exc:
        return {"outcome": "typed", "exc": type(exc).__name__}
    except Exception as exc:                             # noqa: BLE001
        return {"outcome": "untyped", "exc": f"{type(exc).__name__}: {exc}",
                "theta": np.asarray(theta, dtype=float).tolist()}
    bad = []
    if not np.all(np.isfinite(f)):
        bad.append("objectives")
    if not np.all(np.isfinite(b)):
        bad.append("bands")
    if not np.all(np.isfinite(g)):
        bad.append("constraints")
    if not math.isfinite(float(v)):
        bad.append("violation")
    if bad:
        return {"outcome": "nonfinite", "where": bad,
                "theta": np.asarray(theta, dtype=float).tolist()}
    return {"outcome": "ok", "feasible": bool(v <= 0.0),
            "g_max": float(np.max(g)), "g_min": float(np.min(g))}


def run(n_lhs: int = 500, n_perturb: int = 120, seed: int = SEED,
        verbose: bool = True) -> dict:
    rng = np.random.default_rng(seed)
    report = {}
    t0 = time.perf_counter()
    for family, spec in _families():
        fam_id = family.family_id
        pops = {"lhs": lhs(n_lhs, family, rng),
                "corners": corners(family),
                "perturbations": perturbations(family, spec, rng,
                                               n=n_perturb)}
        fam_out = {}
        for name, thetas in pops.items():
            counts = {"ok": 0, "typed": 0, "untyped": 0, "nonfinite": 0}
            offenders = []
            feasible = 0
            for th in thetas:
                res = probe(family, spec, th)
                counts[res["outcome"]] += 1
                if res["outcome"] == "ok" and res["feasible"]:
                    feasible += 1
                if res["outcome"] in ("untyped", "nonfinite"):
                    if len(offenders) < 5:
                        offenders.append(res)
            counts["n"] = len(thetas)
            counts["feasible"] = feasible
            counts["offenders"] = offenders
            counts["clean"] = (counts["untyped"] == 0
                               and counts["nonfinite"] == 0)
            fam_out[name] = counts
            if verbose:
                mark = "ok  " if counts["clean"] else "FAIL"
                print(f"  [{mark}] {fam_id:20s} {name:14s} "
                      f"{counts['n']:4d} points: {counts['ok']:4d} rated "
                      f"({feasible} feasible), {counts['typed']:4d} typed "
                      f"refusals, {counts['untyped']} untyped, "
                      f"{counts['nonfinite']} non-finite")
                for o in offenders:
                    print(f"           -> {o.get('exc') or o.get('where')}")
        report[fam_id] = fam_out
    report["seconds"] = time.perf_counter() - t0
    report["clean"] = all(v["clean"] for f in report if f != "seconds"
                          for v in report[f].values())
    report["n_total"] = sum(v["n"] for f in report
                            if f not in ("seconds", "clean")
                            for v in report[f].values())
    return report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("-n", "--n-lhs", type=int, default=500)
    ap.add_argument("--perturb", type=int, default=120)
    ap.add_argument("--seed", type=int, default=SEED)
    a = ap.parse_args(argv)
    print("Phy-HX fuzzing - degenerate theta, typed failure, finite g")
    print("=" * 72)
    rep = run(n_lhs=a.n_lhs, n_perturb=a.perturb, seed=a.seed)
    print("=" * 72)
    print(f"{rep['n_total']} points in {rep['seconds']:.1f} s: "
          + ("CLEAN - every point either rated with finite g or refused "
             "with a typed failure" if rep["clean"]
             else "DEFECTS FOUND, listed above"))
    return 0 if rep["clean"] else 1


if __name__ == "__main__":                              # pragma: no cover
    sys.exit(main())
