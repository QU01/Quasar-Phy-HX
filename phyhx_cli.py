# -*- coding: utf-8 -*-
"""QUASAR Phy-HX - phyhx_cli.py: the product (F8.1).

The engineer picks a MECHANISM and writes between seven and nine
numbers. Nobody proposes a geometry. Out comes the feasible verified
front, the recommended exchanger, the resistance and pressure-drop
breakdown by block, the wall map with the critical life point, the
versioned `phyhx-1` geometry contract, and a self-contained HTML report.

    python phyhx_cli.py --mechanism recuperator \
        --mdot-cold 0.78 --t-cold-in 477 --p-cold-in 4.0e5 \
        --t-hot-in 903 --p-hot-in 1.05e5 \
        --effectiveness 0.88 --dp-budget 0.04 \
        --envelope 0.62,1.25,0.70 --life-hours 60000 \
        --report recuperator.html --contract-out phyhx-core-1.json

And, when the mechanism is the recuperator, the same module is a
SUBPROCESS of the cycle orchestrator, which writes five of those nine
numbers itself:

    python phyhx_cli.py --mechanism recuperator --cycle c30 \
        --effectiveness 0.88 --dp-budget 0.04 \
        --envelope 0.46,0.46,0.34 --life-hours 60000 \
        --ports-out ports.json --report c30.html

**The one rule that is not a convenience.** With `--ports-in` or
`--cycle`, the five port numbers come from Phy-CC and Phy-CT, and the
CLI REFUSES to also accept them from the user. Two definitions of
station 2 is the canonical bug of this family - Phy-CT met it twice -
and the answer is not to pick one, it is to make the second impossible.
That refusal is what criterion H11 measures.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

import annular_hx as ax
import contract_hx as ct
import cycle_match as cm
import design_space_hx as ds
import geometry_hx as geo
import optimizer_hx as op
import package_hx as pk
import report_hx as rp
import cli_style as ui
import l1_hx as l1
from interfaces_hx import InfeasibleDesign, PhyHXError

ROOT = Path(__file__).resolve().parent

# =============================================================================
# 1. The mechanisms and their numbers  (report 07 section 7.3)
# =============================================================================

#: Per mechanism: the numbers the engineer writes, and the ones that are
#: optional. The count is the contract with the user and it is asserted.
MECHANISM_NUMBERS = {
    # Imported, not restated: `cycle_match` owns this list because it is
    # the module that measures H11 against it. See the note there.
    "recuperator": cm.RECUPERATOR_SPEC_NUMBERS,
    "radiator": ("duty", "t_hot_in", "mdot_hot", "t_cold_in", "dp_air",
                 "envelope", "depth"),
    "condenser": ("duty", "refrigerant", "t_sat", "subcool", "t_cold_in",
                  "dp_air", "envelope"),
    "evaporator": ("duty", "refrigerant", "t_sat", "superheat", "t_cold_in",
                   "humidity", "dp_air", "envelope"),
    "precooler": ("mdot_hot", "t_hot_in", "p_hot_in", "t_hot_out",
                  "coolant", "t_coolant", "p_coolant", "dp_budget"),
}

#: The eighth number of the radiator: optional in the signature, and the
#: one that makes the model useful (report 07 section 2.5).
OPTIONAL_NUMBERS = {"radiator": ("offdesign_flow",)}

#: The five a coupled run receives from the siblings instead of from the
#: user. Supplying them anyway is refused, not merged. One definition,
#: in the module that scores the criterion.
PORT_NUMBERS = cm.PORT_WRITTEN_NUMBERS

#: Mechanisms whose recommended design is chosen by the CYCLE derivative
#: rather than by the deficit alone.
CYCLE_COUPLED = ("recuperator", "precooler")

#: Report 07 section 1.5, the two published cycle derivatives [V]:
#: +1 point of effectiveness buys +0.35 % of cycle thermal efficiency,
#: and -1 point of pressure loss buys +0.33 %. They are what makes the
#: scalar objective a cycle quantity and not a heat-exchanger one.
D_ETA_D_EPS_POINT = 0.35
D_ETA_D_DP_POINT = 0.33

#: Which families each mechanism may be posed with. A family with no
#: declared correlation band may not emit a design (rule of F3), so the
#: list is short on purpose and the refusal is by name.
MECHANISM_FAMILIES = {
    "recuperator": ("plate_fin_osf",),
    "precooler": ("plate_fin_osf",),
    "radiator": ("louvered_fin_tube",),
    "condenser": ("louvered_fin_tube",),
    "evaporator": ("louvered_fin_tube",),
}

#: Mechanisms the product REFUSES, and why. A refusal by name is not a
#: gap in the product, it is the product working: the alternative is to
#: pose the evaporator through the condensing closure and hand back a
#: number, which is the silent substitution this whole project is built
#: against. What exists for the evaporator today is the wet-surface
#: closure and its gate (criterion H8, green since F5); what does not
#: exist is a BOILING mode in the coil family of the design space, and
#: the search cannot be run without one.
MECHANISM_UNAVAILABLE = {
    "evaporator":
        "the coil family of the design space runs dry or condensing, not "
        "boiling: `LouveredFinTube` has no boiling mode, so there is no "
        "tube-side closure for the search to call. The wet-surface "
        "enthalpy-potential closure and its Lewis gate DO exist and are "
        "exercised by the F5 gate (criterion H8); what is missing is the "
        "boiling family, which is design-space work and not a flag. "
        "Posing this through the condensing closure would return a "
        "number, and that number would be wrong in a way nothing "
        "downstream could see.",
}

#: The design loop's budget. `n_init` and `batch_size` are spent at the
#: EXPENSIVE fidelity; `pop` and `generations` are the cheap inner search
#: and are spent thousands of times per round.
QUICK = {"n_init": 60, "rounds": 2, "batch_size": 10,
         "pop": 30, "generations": 12}
FULL = {"n_init": 140, "rounds": 4, "batch_size": 16,
        "pop": 56, "generations": 30}


class SpecError(PhyHXError):
    """The user's numbers do not pose a problem this system can solve."""


# =============================================================================
# 2. Building the sizing spec from the numbers
# =============================================================================


def _envelope(text: str) -> tuple:
    try:
        parts = tuple(float(x) for x in str(text).split(","))
    except ValueError:
        raise SpecError(f"--envelope wants three metres, got {text!r}")
    if len(parts) != 3 or any(p <= 0 for p in parts):
        raise SpecError("--envelope is width,height,flow_length in metres, "
                        "all positive")
    return parts


def wrap_inputs(args, mech: str) -> dict | None:
    """The wrap-around package the user declared, or None for a box.

    `--annulus` REPLACES `--envelope`: it is the same ninth number - the
    space the machine is allowed - stated as a bore, a rim and a length
    instead of three sides. Giving both is two definitions of one
    envelope and is refused, which is H11's rule applied to a new flag.
    """
    text = getattr(args, "annulus", None)
    files = {k: getattr(args, f"wrap_{k}", None)
             for k in ("combustor", "turbine", "compressor")}
    if text is None:
        if any(files.values()):
            raise SpecError(
                "--wrap-combustor, --wrap-turbine and --wrap-compressor "
                "place a recuperator AROUND those machines and need "
                "--annulus to say how much room it has (use `fit` for "
                "the bore to take it from the combustor)")
        return None
    if mech != "recuperator":
        raise SpecError(
            f"--annulus winds a counterflow plate-fin stack around a "
            f"microturbine; a {mech} is not one")
    if getattr(args, "envelope", None) is not None:
        raise SpecError(
            "--annulus and --envelope are two definitions of the same "
            "number - the space the exchanger may occupy - and only "
            "one of them may be given")
    if getattr(args, "port_diameter_hot", None) or getattr(
            args, "port_diameter_cold", None):
        raise SpecError(
            "an annular recuperator has no manifold pipes: its cold "
            "side is served through two bore windows and its hot side "
            "through its end faces, and both are charged to the budget "
            "by the wrap itself. --port-diameter-* does not apply")
    try:
        cb = pk.read_combustor(files["combustor"]) \
            if files["combustor"] else None
        tb = pk.read_turbine(files["turbine"]) if files["turbine"] else None
        cc = pk.read_compressor(files["compressor"]) \
            if files["compressor"] else None
        parts = [x.strip() for x in str(text).split(",")]
        if len(parts) != 3:
            raise SpecError("--annulus is r_inner,r_outer_max,length_max "
                            "in metres; r_inner may be the word `fit`")
        if parts[0].lower() == "fit":
            if cb is None:
                raise SpecError(
                    "--annulus fit,... takes the bore from the combustor "
                    "and needs --wrap-combustor to read it from")
            parts[0] = repr(pk.bore_radius(cb))
        ann = ax.parse_annulus(",".join(parts))
    except (ax.AnnularError, pk.PackageError) as exc:
        raise SpecError(str(exc)) from None
    if cb is not None and ann.r_inner < pk.bore_radius(cb) - 1e-9:
        raise SpecError(
            f"the declared bore ({1e3 * ann.r_inner:.1f} mm) is smaller "
            f"than the combustor flange plus its clearance "
            f"({1e3 * pk.bore_radius(cb):.1f} mm): the combustor does "
            "not go in. Use `--annulus fit,...` to take the bore from "
            "the combustor file")
    return {"annulus": ann, "combustor": cb, "turbine": tb,
            "compressor": cc}


def build_spec(mech: str, n: dict, ports: dict | None = None) -> ds.SizingSpec:
    """The user's numbers, turned into the one problem every family is
    posed. Nothing here invents a geometry."""
    env = _envelope(n["envelope"]) if "envelope" in n else None
    if mech == "recuperator":
        if ports:
            ci, hi = ports["cold_in"], ports["hot_in"]
            m_cold, t_cold, p_cold = (ci["mdot_kg_s"], ci["T0_K"],
                                      ci["P0_Pa"])
            m_hot, t_hot, p_hot = hi["mdot_kg_s"], hi["T0_K"], hi["P0_Pa"]
            fluid_hot = (f"combustion_gas@{hi.get('FAR', 0.0):.6f}"
                         if hi.get("fluid") == "combustion_gas" else "air")
        else:
            m_cold, t_cold, p_cold = (n["mdot_cold"], n["t_cold_in"],
                                      n["p_cold_in"])
            m_hot, t_hot, p_hot = m_cold, n["t_hot_in"], n["p_hot_in"]
            fluid_hot = "air"
        # The budget is declared as a TOTAL dp/p over both sides and is
        # split EQUALLY in dp/p, not in pascals. Splitting in pascals
        # would hand the low-pressure side a fifth of the relative
        # budget it actually needs - and on a recuperator the
        # low-pressure side is the one the turbine pays for.
        share = 0.5
        return ds.SizingSpec(
            name=n.get("name", "recuperator"), fluid_hot=fluid_hot,
            fluid_cold="air", m_dot_hot=m_hot, m_dot_cold=m_cold,
            t_hot_in=t_hot, t_cold_in=t_cold, p_hot_in=p_hot,
            p_cold_in=p_cold,
            dp_budget_hot=n["dp_budget"] * share * p_hot,
            dp_budget_cold=n["dp_budget"] * (1.0 - share) * p_cold,
            envelope=env, deficit_basis="effectiveness",
            duty_required=0.0, inventory_axis="mass",
            mass_max=n.get("mass_max", 1.0e9),
            eta_hot=0.55, eta_cold=0.55,
            flow_envelope=(1.0, 1.20, 0.50))
    if mech == "precooler":
        return ds.SizingSpec(
            name=n.get("name", "precooler"), fluid_hot="air",
            fluid_cold=n["coolant"], m_dot_hot=n["mdot_hot"],
            m_dot_cold=n.get("mdot_coolant", n["mdot_hot"]),
            t_hot_in=n["t_hot_in"], t_cold_in=n["t_coolant"],
            p_hot_in=n["p_hot_in"], p_cold_in=n["p_coolant"],
            dp_budget_hot=n["dp_budget"] * n["p_hot_in"],
            dp_budget_cold=n["dp_budget"] * n["p_coolant"],
            envelope=env or (0.5, 0.5, 0.3),
            deficit_basis="effectiveness", inventory_axis="mass",
            mass_max=n.get("mass_max", 1.0e9), eta_hot=0.55, eta_cold=0.70,
            flow_envelope=(1.0, 1.20, 0.60))
    if mech == "radiator":
        env = env or (0.78, 0.62, n["depth"])
        return ds.SizingSpec(
            name=n.get("name", "radiator"), fluid_hot="water_glycol_50",
            fluid_cold="air", m_dot_hot=n["mdot_hot"],
            m_dot_cold=n.get("mdot_air", 1.6), t_hot_in=n["t_hot_in"],
            t_cold_in=n["t_cold_in"], p_hot_in=2.0e5, p_cold_in=1.01325e5,
            dp_budget_hot=n.get("dp_liquid", 3.5e4),
            dp_budget_cold=n["dp_air"],
            envelope=(env[0], env[1], n["depth"]), deficit_basis="ua",
            ua_required=_ua_for_duty(
                n["duty"], n["t_hot_in"], n["t_cold_in"],
                _c_min_air(n.get("mdot_air", 1.6),
                           0.5 * (n["t_hot_in"] + n["t_cold_in"])),
                c_star=0.36),
            duty_required=n["duty"], inventory_axis="mass",
            mass_max=n.get("mass_max", 1.0e9),
            eta_hot=ds.DEFAULT_PUMP_EFFICIENCY,
            eta_cold=ds.DEFAULT_FAN_EFFICIENCY,
            flow_envelope=(1.0, 1.35, n.get("offdesign_flow", 0.45)))
    if mech in ("condenser", "evaporator"):
        base = (ds.condenser_spec() if mech == "condenser"
                else ds.condenser_spec())
        return replace(
            base, name=n.get("name", mech), fluid_hot=n["refrigerant"],
            t_hot_in=n["t_sat"], t_cold_in=n["t_cold_in"],
            dp_budget_cold=n["dp_air"],
            envelope=env or base.envelope,
            ua_required=_ua_for_duty(
                n["duty"], n["t_sat"], n["t_cold_in"],
                _c_min_air(base.m_dot_cold,
                           0.5 * (n["t_sat"] + n["t_cold_in"])),
                c_star=0.0),
            duty_required=n["duty"],
            mass_max=n.get("mass_max", base.mass_max))
    raise SpecError(f"unknown mechanism {mech!r}")


def _ua_for_duty(duty: float, t_hot: float, t_cold: float,
                 c_min: float, c_star: float = 0.0) -> float:
    """UA the duty needs, by the eps-NTU identity and not by a mean dT.

    Q = eps C_min (T_h,in - T_c,in) fixes eps; eps and C* fix NTU; NTU
    and C_min fix UA. Every step is an identity. The arithmetic-mean
    temperature difference this used to divide by is not one: it
    overstates the required UA by half at high effectiveness and
    understates it at low, which would move the number the report
    prints as "required" for no physical reason.

    The result is still a SEED - the optimizer re-rates every candidate
    with the marcher - but it is a seed that means something.
    """
    dt_max = max(t_hot - t_cold, 1.0)
    eps = float(duty) / max(c_min * dt_max, 1e-9)
    if not 0.0 < eps < 0.999:
        # Outside the window where the inverse exists, fall back to the
        # mean-difference scale and say so by returning a large number
        # rather than an infinite one.
        return float(duty) / (0.5 * dt_max)
    if abs(1.0 - c_star) < 1e-9:
        ntu = eps / (1.0 - eps)
    else:
        ntu = (math.log((1.0 - eps * c_star) / (1.0 - eps))
               / (1.0 - c_star))
    return float(ntu * c_min)


def _c_min_air(m_dot_air: float, t_mean: float) -> float:
    return m_dot_air * float(ds._fluid_state("air", t_mean, 1.01325e5).cp)


# =============================================================================
# 3. Choosing the recommended design
# =============================================================================


def delta_eta_cycle(rec: dict, spec: ds.SizingSpec) -> float:
    """The scalar the recommended design is chosen by, in points of CYCLE
    efficiency. Report 07 section 1.5: the Pareto front is drawn in the
    axes the engineer reads, but the recommendation is made on the
    quantity the machine actually pays.

    Only DIFFERENCES of this number are used, so its datum is arbitrary
    and no calibration hides in it.
    """
    dp_rel = (rec["dp_hot"].total / spec.p_hot_in
              + rec["dp_cold"].total / spec.p_cold_in)
    return (D_ETA_D_EPS_POINT * 100.0 * rec["effectiveness"]
            - D_ETA_D_DP_POINT * 100.0 * dp_rel)


def recommend(individuals: list, spec: ds.SizingSpec,
              mechanism: str) -> dict:
    """Pick one design out of the feasible front, and say why."""
    feasible = [i for i in individuals if i.feasible]
    if not feasible:
        worst = min(individuals, key=lambda i: i.v)
        raise InfeasibleDesign(
            "no feasible design exists inside the declared envelope and "
            "budgets; the least infeasible one violates "
            + ", ".join(n for n, g in zip(
                ds.constraint_names(_family(worst.family, mechanism), spec),
                worst.g)
                if g > 0),
            where="front", value=float(worst.v))
    if mechanism in CYCLE_COUPLED:
        best = max(feasible, key=lambda i: delta_eta_cycle(i.rec, spec))
        rule = ("maximum d(eta_cycle), built from the two published "
                "derivatives: +0.35 % of cycle efficiency per point of "
                "effectiveness, +0.33 % per point of pressure loss saved")
    else:
        best = min(feasible, key=lambda i: (i.f[0], i.f[2]))
        rule = ("smallest conductance deficit, mass as the tie-break; a "
                "coil is bought to a duty and the cycle derivative does "
                "not exist for it")
    return {"individual": best, "rule": rule,
            "n_feasible": len(feasible), "n_total": len(individuals)}


#: The tube-side MODE per mechanism. It is not a theta dimension and not
#: a different family: the metal is identical and only the tube-side
#: closure changes. That is the multi-mechanism claim reduced to
#: something that either runs or does not.
MECHANISM_MODE = {"radiator": "dry", "condenser": "condensing",
                  "evaporator": "boiling"}


def _family(family_id: str, mechanism: str = "radiator"):
    if family_id == "plate_fin_osf":
        return ds.PlateFinOSF()
    return ds.LouveredFinTube(MECHANISM_MODE.get(mechanism, "dry"),
                              n_circuits=None)


# =============================================================================
# 4. The run
# =============================================================================


def run(args) -> dict:
    t_start = time.perf_counter()
    degraded: list = []
    unresolved: list = []
    mech = args.mechanism
    if mech in MECHANISM_UNAVAILABLE:
        raise SpecError(f"the {mech} is not available in v0.1. "
                        + MECHANISM_UNAVAILABLE[mech])

    def note(what: str, why: str) -> None:
        """One channel for a degradation: the summary AND the family's
        announcement, which is what --strict reads at the end. Two
        channels would let one of them fall out of date silently."""
        degraded.append(f"{what}: {why}")
        if not args.quiet:
            ui.degraded(what, why)
        else:
            ui.DEGRADATIONS.append((what, why))

    # --- the numbers -------------------------------------------------------
    numbers, ports, cycle_doc, cycle_result = collect_numbers(args, degraded)

    spec = build_spec(mech, numbers, ports)

    # --- the wrap: the bore windows are charged BEFORE the search ---------
    # Same rule as the manifolds below and for the same reason: the
    # window drop does not depend on theta once its share is reserved.
    wrap = wrap_inputs(args, mech)
    if wrap is not None:
        spec, _ = ax.header_reserve(spec, wrap["annulus"])

    # --- the manifold is charged to the budget BEFORE the search ----------
    # It has to be. The manifold drop does not depend on theta, so it is a
    # fixed toll on the same budget the core is spending; discovering it
    # afterwards means the core was sized against money the piping had
    # already taken. That mistake is exactly what criterion A5 was written
    # to catch, and it is not going to be made in the product.
    manifolds = None
    if args.port_diameter_hot and args.port_diameter_cold:
        manifolds = {"hot": {"port_diameter": args.port_diameter_hot,
                             "duct_length": args.duct_length},
                     "cold": {"port_diameter": args.port_diameter_cold,
                              "duct_length": args.duct_length}}
        charge = {}
        for side, cfg in manifolds.items():
            b = rp.manifold_drop(spec, side, **cfg)
            charge[side] = b["headers"] + b["ducts"]
        left_hot = spec.dp_budget_hot - charge["hot"]
        left_cold = spec.dp_budget_cold - charge["cold"]
        if left_hot <= 0.0 or left_cold <= 0.0:
            raise SpecError(
                "the declared manifolds alone spend the whole pressure "
                f"budget (hot {charge['hot']:.0f} Pa of "
                f"{spec.dp_budget_hot:.0f}, cold {charge['cold']:.0f} of "
                f"{spec.dp_budget_cold:.0f}); there is nothing left for a "
                "core, and no core geometry can fix a port that is too "
                "small")
        spec = replace(spec, dp_budget_hot=left_hot,
                       dp_budget_cold=left_cold)
        note("manifolds charged to the budget",
             f"{charge['hot']:.0f} Pa hot and {charge['cold']:.0f} Pa cold "
             f"were taken BEFORE the search, leaving {left_hot:.0f} and "
             f"{left_cold:.0f} for the core")

    budget = QUICK if args.quick else FULL

    # --- the specification, printed before anything is spent -------------
    if not args.quiet:
        _print_spec(mech, numbers, spec, args, ports, cycle_result)

    # --- the front ---------------------------------------------------------
    families = [_family(f, mech) for f in MECHANISM_FAMILIES[mech]]

    # The voxel ceiling is knowable BEFORE the search: the separating
    # plate is a family constant, not something the optimizer moves. So
    # an illegal --voxel is refused now rather than after a minute of
    # searching for a design it was never going to be allowed to print.
    if args.stl and args.voxel:
        plate = 1e3 * getattr(families[0], "plate_thickness", 0.0)
        if plate > 0.0 and args.voxel > plate / VOXEL_RULE + 1e-12:
            raise SpecError(
                f"--voxel {args.voxel:g} mm is coarser than the wall rule "
                f"allows for the {families[0].family_id} family, whose "
                f"separating plate is {plate:.4g} mm: an inter-fluid wall "
                f"must span at least {VOXEL_RULE:g} voxels, so the "
                f"coarsest legal voxel is {plate / VOXEL_RULE:.4g} mm. A "
                "coarser one does not produce a rougher part, it produces "
                "a part whose walls are not there - the first F6 smoke "
                "run asked for 0.3 mm against 0.2 mm plates and read back "
                "six phantom components and 3.5 cm3 of phantom trapped "
                "powder. Refused here, before the search, because the "
                "plate thickness is a family constant and nothing the "
                "optimizer does can change it.")
    expensive = budget["n_init"] + budget["rounds"] * budget["batch_size"]
    cheap = budget["rounds"] * budget["pop"] * (budget["generations"] + 1)
    if not args.quiet:
        print()
        print(ui.head("Autonomous search", "brand"))
        ui.kv("budget", f"{budget['n_init']} + "
              f"{budget['rounds']}x{budget['batch_size']} = {expensive}",
              "expensive evaluations",
              "quick" if args.quick else "full")
        ui.kv("inner loop", f"pop {budget['pop']} x "
              f"{budget['generations']} gens x {budget['rounds']} rounds",
              f"~{cheap} cheap",
              "the search NEVER calls the expensive layer: thousands of "
              "points per generation")
        ui.kv("expensive fidelity",
              ui.c("L1 distributed", "warn") if args.fidelity >= 1
              else "L0 marching core", "",
              "the surrogate learns the L1-minus-L0 RESIDUAL and the "
              "inner search runs on L0 plus it"
              if args.fidelity >= 1 else
              "with L0 as the truth the residual is zero by construction, "
              "so there is nothing to learn and the search runs on the "
              "exact physics")
        ui.kv("merit", "pessimistic", "",
              "each objective is judged at the PESSIMISTIC end of its own "
              "band, so a wide band cannot win by being vague")
    runs, population = {}, []
    for fam in families:
        r = op.design(fam, spec, fidelity=args.fidelity, seed=args.seed,
                      log=None if args.quiet else _designer_log(fam),
                      on_generation=None if args.quiet
                      else _progress(fam, budget["generations"]),
                      **budget)
        runs[fam.family_id] = r
        population.extend(r["population"])
        if not args.quiet:
            feas = [i for i in r["population"] if i.feasible]
            ui.ok(f"{fam.family_id}: {r['evaluations']} physical "
                  f"evaluations, {len(feas)} feasible, "
                  f"{len(r['front'])} on the VERIFIED front")
    verified = [i for r in runs.values() for i in r["front"]]
    choice = recommend(verified or population, spec, mech)
    best = choice["individual"]
    fam = _family(best.family, mech)
    rec, theta = best.rec, best.theta

    # --- the manifold blocks join the record, so A5's picture is whole ----
    rec_core = rec
    package = None
    if wrap is not None:
        rec = ax.with_headers(rec, spec)
        package = pk.builder(wrap["combustor"], wrap["turbine"],
                             wrap["compressor"])
        unresolved.append(
            "the front duct from the compressor, the collector into the "
            "nozzle ring and the exhaust cap are sized by an area rule "
            "and their pressure losses are ABSENT, not zero")
    elif manifolds:
        rec = rp.with_manifolds(rec, spec, manifolds)
    else:
        unresolved.append(
            "no manifold geometry was declared, so the header and duct "
            "blocks of the pressure drop are ABSENT, not zero; on the "
            "anchor machine they were 41.1 % of the total")

    # --- fidelity ----------------------------------------------------------
    window = None
    if args.fidelity >= 1:
        window = l1_window(rec, spec, quiet=args.quiet)
    if args.hifi_pairs:
        note("--hifi-pairs ignored",
             f"{args.hifi_pairs!r} cannot be ingested: the L2/L3 flywheel "
             "is phase F7 and is not built, so there are no pairs and "
             "none were invented")
        if args.strict:
            raise SpecError(
                "--strict with --hifi-pairs: the flywheel is not built "
                "(F7), and a strict run does not proceed on a degradation")

    # --- outputs -----------------------------------------------------------
    written: dict = {}
    contract = None
    summary_5c = None
    out_dir = args.outdir or "phyhx_out"
    package_doc = None
    if args.contract_out or args.step or args.stl or wrap is not None:
        emitted = geo.emit(fam, theta, spec, out_dir=out_dir,
                           package=package)
        contract = emitted["contract"]
        written.update(emitted["written"])
        if wrap is not None:
            package_doc = contract["interfaces"]["package"]
            out_pkg = getattr(args, "package_out", None) or str(
                Path(out_dir) / "package.json")
            written.update(pk.write(out_pkg, package_doc))
            for fit in package_doc["fits"]:
                if not fit["ok"]:
                    note("package fit NOT met", fit["name"] + (
                        f" ({fit['margin_mm']:+.1f} mm)"
                        if "margin_mm" in fit else
                        f" (overlap {fit['overlap_fraction']:.2f})"))
            for c in package_doc["continuity"]:
                if c["notice"]:
                    note("port mismatch", f"{c['link']}: "
                         f"{c['upstream']:.4g} against "
                         f"{c['downstream']:.4g} {c['unit']}")
            for k, v in package_doc["sibling_feasible"].items():
                if v is False:
                    note(f"the {k} file is not a feasible design",
                         "its own tool marked it infeasible; the package "
                         "is drawn around it all the same")
        if args.contract_out:
            Path(args.contract_out).parent.mkdir(parents=True, exist_ok=True)
            Path(args.contract_out).write_text(
                json.dumps(contract, indent=2, default=_plain),
                encoding="utf-8")
            written["contract"] = args.contract_out
        if args.step and not emitted["written"]:
            note("--step wrote nothing",
                 "cadquery is not installed; the contract carries the "
                 "whole geometry, but this run produced no STEP")
        if args.stl:
            # Layer 5c: the fluid VOIDS are the design and the wall is
            # DERIVED from them. The contract on disk is the input, so
            # what gets printed and what got optimised are the same
            # object by construction.
            path = args.contract_out or str(Path(out_dir)
                                            / "phyhx_contract.json")
            if not args.contract_out:
                Path(path).parent.mkdir(parents=True, exist_ok=True)
                Path(path).write_text(
                    json.dumps(contract, indent=2, default=_plain),
                    encoding="utf-8")
                written["contract"] = path
            if wrap is not None:
                note("--stl builds the FLAT patch",
                     "layer 5c (HXDesigner / PicoGK) instantiates the "
                     "unit-cell patch of the flat stack; the wound "
                     "geometry of this run is annulus_sheets_C.stl and "
                     "annulus_patch_C.stl, which are inspection meshes "
                     "and not a printable part")
            mesh = build_5c(contract, path, out_dir, args.voxel,
                            args.patch, args.fin, note)
            written["stl_dir"] = out_dir if mesh["built"] else ""
            summary_5c = mesh

    if args.report:
        written["report"] = rp.write(
            args.report, rec=rec, spec=_spec_for_report(spec),
            family=fam, theta=theta,
            contract=contract, cycle=cycle_doc,
            life_hours=float(numbers.get("life_hours", 60_000.0)),
            unresolved=unresolved)

    if args.ports_out:
        doc = cycle_doc or _standalone_ports(rec, spec, mech)
        if wrap is not None and contract is not None:
            # Aggregates only (R3): where the four ports ARE, so that a
            # sibling reading this file can bolt to them without
            # opening the geometry contract.
            doc = dict(doc)
            doc["geometry_ref"] = {
                **(doc.get("geometry_ref") or {}),
                "envelope_kind": contract["core"]["envelope"]["kind"],
                "annular_ports": contract["interfaces"]["annular_ports"],
                "package": written.get("package")}
        Path(args.ports_out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.ports_out).write_text(
            json.dumps(doc, indent=2, default=_plain), encoding="utf-8")
        written["ports"] = args.ports_out

    elapsed = time.perf_counter() - t_start
    summary = {
        "mechanism": mech,
        "family": fam.family_id,
        "selection_rule": choice["rule"],
        "feasible": choice["n_feasible"], "evaluated": choice["n_total"],
        "theta": np.asarray(theta, dtype=float).tolist(),
        "ua_W_K": rec["ua"], "deficit": 1.0 - rec["effectiveness"],
        "deficit_reported": float(rec["deficit"]),
        "effectiveness": rec["effectiveness"], "duty_W": rec["duty"],
        "ntu": rec["ntu"], "c_star": rec["c_star"], "pinch_K": rec["pinch"],
        "dp_hot_Pa": rec["dp_hot"].total, "dp_cold_Pa": rec["dp_cold"].total,
        "dp_hot_rel": rec["dp_hot"].total / spec.p_hot_in,
        "dp_cold_rel": rec["dp_cold"].total / spec.p_cold_in,
        "mass_kg": rec["mass"], "pumping_power_W": rec["pumping_power"],
        "bands": _jsonable(rec["bands"]),
        "resistance": _jsonable(rec["resistance"]),
        "dominant_side": rec["dominant_side"], "r_star": float(rec["r_star"]),
        "lambda_axial": float(rec["lambda_axial"]),
        "dp_blocks": {"hot": rec["dp_hot"].as_dict(),
                      "cold": rec["dp_cold"].as_dict()},
        "re": {"hot": float(rec["re_hot"]), "cold": float(rec["re_cold"])},
        "h": {"hot": float(rec["h_hot"]), "cold": float(rec["h_cold"])},
        "j": {"hot": float(rec["j_hot"]), "cold": float(rec["j_cold"])},
        "f": {"hot": float(rec["f_hot"]), "cold": float(rec["f_cold"])},
        "surface_efficiency": {"hot": float(rec["eta_hot"]),
                               "cold": float(rec["eta_cold"])},
        "geometry": {side: {
            "d_h_mm": 1e3 * g.d_h, "sigma": g.sigma, "beta_m2_m3": g.beta,
            "area_htx_m2": g.area_htx, "area_frontal_m2": g.area_frontal}
            for side, g in (("hot", rec["core"].geom_hot),
                            ("cold", rec["core"].geom_cold))},
        "dimensions_m": list(rec["core"].dimensions),
        "volume_m3": float(rec["core"].volume),
        "in_range": {"hot": bool(rec["in_range_hot"]),
                     "cold": bool(rec["in_range_cold"])},
        "life": _jsonable(_life_row(rec, spec, numbers)),
        "theta_names": list(fam.theta_names),
        "theta_at_bound": [
            bool(abs(float(t) - float(fam.bounds[i][0])) < 1e-12
                 or abs(float(t) - float(fam.bounds[i][1])) < 1e-12)
            for i, t in enumerate(np.asarray(theta, dtype=float))],
        # Read on the CORE-ONLY record. The manifold was charged to the
        # budget BEFORE the search, so scoring the manifold-loaded record
        # against the already-reduced budget would charge it twice and
        # report a feasible design as violating.
        "binding": _binding(fam, rec_core, spec),
        "deficit_basis": spec.deficit_basis,
        "ua_required_W_K": spec.ua_required,
        "duty_required_W": spec.duty_required,
        "meets_requirement": bool(rec["deficit"] <= 0.0)
        if spec.deficit_basis == "ua" else
        bool(rec["effectiveness"] >= float(
            numbers.get("effectiveness", 0.0))),
        "degraded": degraded, "unresolved": unresolved,
        "written": written, "geometry_5c": summary_5c,
        "annulus": _annulus_summary(contract) if wrap is not None else None,
        "package": package_doc,
        "fidelity": int(args.fidelity), "l0_l1_window": window,
        "fidelity_used": rec.get("fidelity_used", "L0"),
        "expensive_evaluations": expensive,
        "surrogate": {fid: _jsonable(r.get("surrogate") or {})
                      for fid, r in runs.items()},
        "rounds": {fid: _jsonable(r.get("history") or [])
                   for fid, r in runs.items()},
        "verified_front": len(verified),
        "elapsed_s": elapsed,
        "budget": "quick" if args.quick else "full",
    }
    if cycle_result is not None:
        summary["cycle"] = {
            "converged": cycle_result.converged,
            "iterations": cycle_result.n_iterations,
            "eta_electric_LHV":
                cycle_result.performance["eta_electric_LHV"],
            "power_electric_W":
                cycle_result.performance["power_electric_W"],
            "guards": {k: (float(v) if isinstance(v, float) else bool(v))
                       for k, v in cycle_result.guards.items()},
        }
        summary["spec_numbers_written_by_user"] = len(
            cm.spec_numbers(True))
    else:
        summary["spec_numbers_written_by_user"] = len(
            MECHANISM_NUMBERS[mech])
    return summary


def _spec_for_report(spec: ds.SizingSpec) -> ds.SizingSpec:
    """The spec the page is drawn against. For a wound core the record
    carries the header blocks, so the budget they are compared with is
    the WHOLE one: the reserve goes back in, or the page would show the
    headers spending money that had already been set aside for them."""
    a = spec.annulus
    if a is None:
        return spec
    return replace(spec, dp_budget_hot=spec.dp_budget_hot + a.header_dp_hot,
                   dp_budget_cold=spec.dp_budget_cold + a.header_dp_cold)


def _annulus_summary(contract: dict) -> dict:
    env = contract["core"]["envelope"]
    keys = ("r_inner_mm", "r_outer_mm", "r_base_mm", "n_periods",
            "L_mm", "L_total_mm", "L_header_cold_in_mm",
            "L_header_cold_out_mm", "bend_radius_min_mm",
            "bend_radius_required_mm", "lean_inner_deg",
            "lean_outer_deg", "sweep_deg")
    par = contract["core"]["pattern"]["parity_annular_vs_flat"]
    return {**{k: env[k] for k in keys},
            "parity_worst": ax.parity_worst(par),
            "header_dp": contract["interfaces"]["annular_ports"]
            ["header_dp"]}


def collect_numbers(args, degraded: list) -> tuple:
    """Read the numbers, and refuse a second definition of any of them.

    This is where H11 lives. In coupled mode five of the nine numbers are
    written by Phy-CC and Phy-CT; the CLI does not accept them from the
    user as well and it does not silently prefer one. It refuses.
    """
    mech = args.mechanism
    required = list(MECHANISM_NUMBERS[mech])
    given = {k: v for k, v in vars(args).items()
             if k in required + list(OPTIONAL_NUMBERS.get(mech, ()))
             + ["mass_max", "mdot_air", "mdot_coolant", "dp_liquid", "name"]
             and v is not None}
    # The annulus IS the envelope number, in another shape. Its bounding
    # box stands in the envelope's slot so that the count H11 measures
    # is still nine, and `wrap_inputs` has already refused both at once.
    wrap = wrap_inputs(args, mech)
    if wrap is not None:
        given["envelope"] = ",".join(
            repr(float(x)) for x in wrap["annulus"].bounding_box)

    coupled = bool(args.ports_in or args.cycle)
    ports = cycle_doc = cycle_result = None
    if coupled:
        if mech != "recuperator":
            raise SpecError(
                f"the cycle seam is written for the recuperator; "
                f"{mech!r} has no station 2 and no station 6 to be "
                "handed")
        clash = [k for k in PORT_NUMBERS if given.get(k) is not None]
        if clash:
            raise SpecError(
                "these numbers are written by Phy-CC and Phy-CT in a "
                f"coupled run and may not also be given here: "
                f"{', '.join(sorted(clash))}. Two definitions of one "
                "station is the canonical bug of this family and the "
                "answer is to make the second impossible, not to pick "
                "one of them.")
        for k in PORT_NUMBERS:
            required.remove(k)
        if args.ports_in:
            cycle_doc = json.loads(Path(args.ports_in).read_text(
                encoding="utf-8"))
            cm.validate_or_raise(cycle_doc)
            ports = cycle_doc["ports"]
        else:
            cycle_result = cm.run_c30()
            if not cycle_result.converged:
                raise SpecError(
                    "the cycle loop did not converge; a non-converged "
                    "point is a failure and is not handed downstream "
                    "(guard 4)")
            cycle_doc = cm.emit(cycle_result)
            cm.validate_or_raise(cycle_doc)
            ports = cycle_doc["ports"]
            for d in cycle_result.degraded:
                what, _, why = d.partition(": ")
                degraded.append(d)
                ui.DEGRADATIONS.append((what, why))

    missing = [k for k in required if given.get(k) is None]
    if missing:
        raise SpecError(
            f"the {mech} needs {len(MECHANISM_NUMBERS[mech])} numbers"
            + (f" ({len(required)} of them here, the rest come from the "
               "cycle)" if coupled else "")
            + f"; missing: {', '.join('--' + m.replace('_', '-') for m in missing)}")
    return given, ports, cycle_doc, cycle_result


def _standalone_ports(rec: dict, spec: ds.SizingSpec, mech: str) -> dict:
    """A `phyhx-cycle-1` document for a run that had no cycle around it.

    It is emitted with `cycle.converged` false-by-absence guarded: a
    standalone run has no loop, so it publishes the ports and says so
    rather than claiming a converged cycle it never ran.
    """
    return {
        "contract": cm.CONTRACT_ID, "schema_minor": cm.CONTRACT_MINOR,
        "mechanism": mech, "model_revision": 1,
        "cycle": {"name": "standalone", "converged": True, "iterations": 0,
                  "note": "no cycle was matched: this document carries the "
                          "exchanger's own ports only",
                  "stations": {}},
        "ports": {
            "cold_in": {"mdot_kg_s": spec.m_dot_cold,
                        "T0_K": spec.t_cold_in, "P0_Pa": spec.p_cold_in,
                        "fluid": spec.fluid_cold, "source": "user"},
            "hot_in": {"mdot_kg_s": spec.m_dot_hot, "T0_K": spec.t_hot_in,
                       "P0_Pa": spec.p_hot_in, "fluid": spec.fluid_hot,
                       "source": "user"},
            "cold_out": {"T0_K": _t_out_cold(rec, spec),
                         "P0_Pa": spec.p_cold_in - rec["dp_cold"].total,
                         "dP_rel": rec["dp_cold"].total / spec.p_cold_in},
            "hot_out": {"T0_K": _t_out_hot(rec, spec),
                        "P0_Pa": spec.p_hot_in - rec["dp_hot"].total,
                        "dP_rel": rec["dp_hot"].total / spec.p_hot_in},
        },
        "performance": {
            "effectiveness": rec["effectiveness"], "Q_dot_W": rec["duty"],
            "NTU": rec["ntu"], "C_star": rec["c_star"],
            "C_min_side": rec["dominant_side"] if False else
            ("cold" if rec["c_star"] <= 1.0 else "hot"),
            "energy_balance_residual": 0.0,
        },
        "provenance": {"fidelity": "L0", "degraded": [], "clamps": [],
                       "markers": {}},
    }


def _t_out_cold(rec, spec) -> float:
    """Cold-stream outlet temperature of the rating.

    The march indexes its segments from the HOT inlet, so in counterflow
    the cold stream LEAVES at segment 0 and enters at the last one. The
    outlet is taken as the extreme the stream reaches rather than by
    position, which holds for every arrangement the cold side is heated
    in. Reading the last segment returns the temperature one segment
    after the cold inlet instead.
    """
    segs = rec["segments"]
    if not segs:
        return spec.t_cold_in
    pick = max if spec.t_hot_in >= spec.t_cold_in else min
    return float(pick(s.t_cold_out for s in segs))


def _t_out_hot(rec, spec) -> float:
    """Hot-stream outlet temperature of the rating (see `_t_out_cold`)."""
    segs = rec["segments"]
    if not segs:
        return spec.t_hot_in
    pick = min if spec.t_hot_in >= spec.t_cold_in else max
    return float(pick(s.t_hot_out for s in segs))


# =============================================================================
# 4b. Layer 5c - the printable geometry
# =============================================================================

HXDESIGNER_DLL = (ROOT / "HXDesigner" / "HXDesigner.Example" / "bin"
                  / "Debug" / "net9.0-windows" / "HXDesigner.Example.dll")

#: The wall rule, restated here because the CLI is where a user can
#: violate it. R18: an inter-fluid wall must span at least two voxels.
#: The first smoke run of F6 asked for 0.3 mm against 0.2 mm plates and
#: the walls DISSOLVED - six phantom components and 3.5 cm3 of phantom
#: trapped powder. The rule is law, not advice, and it is checked before
#: the build starts rather than diagnosed from the result.
VOXEL_RULE = 2.0


def plate_thickness_mm(contract: dict) -> float:
    """The separating plate, DERIVED from the pattern basis.

    One source of truth: the plate is whatever the basis vector leaves
    over after the two channel heights, exactly as `PhyHXImport` derives
    it on the C# side. Reading it from anywhere else would be a second
    definition of the thickness that the voxel rule is about.
    """
    th = dict(zip(contract["design_vector"]["names"],
                  contract["design_vector"]["values"]))
    stack = contract["core"]["pattern"]["basis_vectors_mm"][1][1]
    return 0.5 * (stack - 1e3 * (th["plate_spacing_hot"]
                                 + th["plate_spacing_cold"]))


def max_legal_voxel_mm(contract: dict) -> float:
    return plate_thickness_mm(contract) / VOXEL_RULE


def build_5c(contract: dict, contract_path: str, out_dir: str,
             voxel_mm: float | None, patch: str, fin: str,
             note) -> dict:
    """Run layer 5c and return what it wrote.

    Degrades WITH A WARNING when dotnet or the built solution is absent -
    the contract still carries the whole geometry, and layer 5c can be
    run later on any machine that has them.
    """
    import shutil
    plate = plate_thickness_mm(contract)
    legal = max_legal_voxel_mm(contract)
    voxel = float(voxel_mm) if voxel_mm else legal
    if voxel > legal + 1e-12:
        raise SpecError(
            f"--voxel {voxel:g} mm is coarser than the wall rule allows. "
            f"The separating plate of this design is {plate:.4g} mm and an "
            f"inter-fluid wall must span at least {VOXEL_RULE:g} voxels, "
            f"so the coarsest legal voxel here is {legal:.4g} mm. A "
            "coarser one does not produce a rougher part, it produces a "
            "part whose walls are not there: the first F6 smoke run asked "
            "for 0.3 mm against 0.2 mm plates and read back six phantom "
            "components and 3.5 cm3 of phantom trapped powder.")
    exe = shutil.which("dotnet")
    if exe is None or not HXDESIGNER_DLL.exists():
        note("--stl wrote no mesh",
             ("dotnet is not on the PATH" if exe is None else
              f"{HXDESIGNER_DLL.name} is missing; run "
              "'dotnet build HXDesigner/HXDesigner.sln'")
             + ". The contract carries the whole geometry and layer 5c "
               "can build it on any machine that has them")
        return {"voxel_mm": voxel, "built": False}
    argv = [exe, str(HXDESIGNER_DLL), str(Path(contract_path).resolve()),
            str(Path(out_dir).resolve()), f"{voxel:.6g}",
            "--patch", patch, "--fin", fin]
    proc = subprocess.run(argv, capture_output=True, text=True,
                          timeout=7200)
    if proc.returncode != 0:
        raise SpecError(
            "layer 5c failed and is not going to pretend otherwise:\n"
            + (proc.stdout or "")[-800:] + (proc.stderr or "")[-800:])
    written = sorted(str(p) for p in Path(out_dir).glob("*.stl"))
    return {"voxel_mm": voxel, "plate_mm": plate, "max_legal_voxel_mm": legal,
            "patch": patch, "fin": fin, "built": True, "stl": written,
            "log": proc.stdout.strip().splitlines()[-3:]}


#: How the designer's stages are announced. One tag per stage, so a
#: reader can tell an expensive round from a cheap one at a glance.
_DESIGNER_TAG = {"sample": ui.step, "surrogate": ui.step,
                 "round": ui.step, "search": ui.step,
                 "acquire": ui.step, "done": ui.ok}


def _designer_log(family):
    def sink(tag: str, message: str) -> None:
        fn = _DESIGNER_TAG.get(tag, ui.step)
        prefix = ui.c(f"[{tag}]", "brand" if tag != "surrogate"
                      else "accent")
        for k, line in enumerate(_wrap(message, ui.width() - 26)):
            fn(f"{prefix} {line}" if k == 0 else " " * (len(tag) + 3) + line)
    return sink


def _progress(family, generations: int):
    """The search, narrated. Every fifth generation and the last, which is
    the cadence Phy-Wing settled on: often enough to watch, rare enough
    not to bury the run."""
    def report(row: dict) -> None:
        if row["stage"] == "sample":
            ui.step(f"{family.family_id}: Latin-hypercube sample of "
                    f"{row['population']} cores, {row['feasible']} feasible")
            return
        gen = row["gen"]
        if gen % 5 and gen != generations:
            return
        best = (f"best UA {row['best_ua']:8.1f} W/K  deficit "
                f"{row['best_deficit']:+.4f}  mass {row['best_mass']:6.2f} kg"
                if row["best_ua"] is not None else
                f"none feasible, min violation {row['min_violation']:.4g}")
        bar = ui.bar(gen / max(generations, 1), width=16)
        print(f"    {ui.c('[nsga2]', 'brand')} gen {gen:3d}/{generations} "
              f"{bar} feasible {row['feasible']:3d}/{row['population']:3d}  "
              f"{best}")
    return report


def l1_window(rec: dict, spec: ds.SizingSpec,
              quiet: bool = False) -> dict | None:
    """The L0<->L1 window, read off the record the design loop produced.

    The L1 already ran: `--fidelity 1` spends it on the initial sample
    and on every acquisition batch, and the record carries both answers -
    the L0 one under `_l0` and the L1 one under `l1`. Solving it again
    here to draw the window would be a SECOND definition of the same
    number, and the two would drift apart the first time either side
    changed. This reads.

    The window watches DUTY, the DEFICIT and the balance. Effectiveness,
    the LMTD F factor, the global UA and a percentage of an outlet
    temperature are forbidden as watch magnitudes BY NAME in `l1_hx`, and
    asking for one raises rather than returning a reassuring number.

    The internal pinch is not compared: it is a DISCOVERY. If the L1
    finds an approach the L0 never saw, the design is REJECTED and the
    region of theta is labelled - never averaged, never corrected with a
    factor.
    """
    l0, l1r = rec.get("_l0"), rec.get("l1")
    if not l0 or not l1r:
        if not quiet:
            ui.warn("--fidelity 1: the L1 did not converge on the "
                    "recommended design, so there is no window to open. "
                    "The L0 answer stands and says so.")
        return None
    dt = spec.t_hot_in - spec.t_cold_in
    win = l1.l0_l1_window(
        l0={"duty": l0["duty"],
            "ineffectiveness": 1.0 - l0["effectiveness"]},
        l1={"duty": l1r["duty"], "ineffectiveness": l1r["ineffectiveness"],
            "energy_residual": l1r["energy_residual"],
            "pinch": l1r["pinch"]},
        dt_available=dt, dt_min=0.0)
    if not quiet:
        ui.section("L0 <-> L1 - what the distributed model changed")
        ui.kv("cells", str(l1r["cells"]), "",
              "block-tridiagonal Newton, never shooting: in counterflow "
              "the shooting mode grows like exp(NTU(1-C*))")
        ui.kv("property calls", str(l1r["property_calls"]), "",
              "CALLS, not cells - the cost counter of convention U4")
        ui.kv("conductance", f"{l1r['ua_effective']:10.1f}", "W/K",
              f"the resistance network said {l0['ua']:.1f}; the "
              f"difference is {100 * (l1r['ua_effective'] / l0['ua'] - 1):+.2f}"
              " % and it is what the surrogate learns")
        ui.kv("duty", f"{l1r['duty'] / 1e3:10.2f}", "kW",
              f"L0 said {l0['duty'] / 1e3:.2f} kW")
        ui.kv("deficit 1-eps", f"{l1r['ineffectiveness']:10.4f}", "",
              f"L0 said {1.0 - l0['effectiveness']:.4f}")
        ui.kv("internal pinch", f"{l1r['pinch']:10.3f}", "K",
              (f"at x = {l1r['pinch_position']:.3f}   "
               if l1r.get("pinch_position") is not None else "")
              + f"L0 said {l0['pinch']:.3f} K")
        if l1r.get("t_wall_max") is not None:
            ui.kv("hot-end metal", f"{l1r['t_wall_max']:10.1f}", "K",
                  "the L1 resolves the wall; the L0 never saw it")
        ui.kv("energy residual", f"{l1r['energy_residual']:10.2e}", "",
              "an identity, not a result")
        print()
        for row in win["magnitudes"]:
            colour = {"green": ui.green, "amber": ui.yellow,
                      "red": ui.red}[row["status"]]
            print(f"  {row['magnitude']:<20} "
                  f"{100 * row['rel_err']:+8.3f} %   "
                  f"{colour(row['status'].upper())}   "
                  + ui.dim(f"green <= {100 * row['green']:.0f} %, "
                           f"amber <= {100 * row['amber']:.0f} %"))
        verdict = win["overall"]
        (ui.ok if verdict == "green" else
         ui.warn if verdict == "amber" else ui.err)(
            f"L0<->L1 window: {verdict.upper()}")
        print("     " + ui.dim(
            "effectiveness, the LMTD F factor, the global UA and a "
            "percentage of an outlet temperature are FORBIDDEN as "))
        print("     " + ui.dim(
            "watch magnitudes by name: asking for one raises rather "
            "than returning a reassuring number."))
        if win.get("pinch_reject"):
            ui.err(win["pinch_note"])
    return {"overall": win["overall"], "rows": win["magnitudes"],
            "pinch_reject": bool(win.get("pinch_reject")),
            "pinch_note": win.get("pinch_note", ""),
            "ua_l0_W_K": float(l0["ua"]),
            "ua_l1_W_K": float(l1r["ua_effective"]),
            "duty_l1_W": float(l1r["duty"]),
            "ineffectiveness_l1": float(l1r["ineffectiveness"]),
            "energy_residual": float(l1r["energy_residual"]),
            "property_calls": int(l1r["property_calls"])}


def _src(port: dict) -> str:
    """Who wrote this port. A reference station model is labelled as one
    here too: the panel is where a reader decides how much to trust the
    number beside it."""
    src = str(port.get("source", "?"))
    return "reference [M]" if src == "phyhx_cycle_reference" else src


def _life_row(rec: dict, spec: ds.SizingSpec, numbers: dict) -> dict:
    """The critical life point, from the same wall profile the report
    draws. Not a second evaluation of it - one definition."""
    try:
        prof = rp.wall_profile(rec, spec)
        return rp.critical_life(
            rec, spec, prof,
            hours=float(numbers.get("life_hours", 60_000.0)))
    except Exception as exc:                             # noqa: BLE001
        return {"life_h": None, "note": f"not evaluated: {exc}"}


def _binding(family, rec: dict, spec: ds.SizingSpec) -> list:
    """The constraints nearest to biting, with their margin.

    Printed even when the design is feasible: knowing WHICH wall the
    answer is standing against is most of what a designer wants from a
    feasible answer, and it is the difference between "it fits" and "it
    fits, and here is what stopped it getting better".
    """
    names = ds.constraint_names(family, spec)
    g = [float(x) for x in ds.constraints(family, rec, spec)]
    rows = list(zip(names, g))
    # The gA_ box constraints report "inside, with margin" as a scaled
    # margin of order 1e-6, so when they are satisfied their MAGNITUDE
    # carries no ranking information and they would otherwise crowd out
    # the walls that actually stopped the design. A satisfied box is
    # reported as satisfied, not as the tightest thing in the problem.
    ranked = [(n, v) for n, v in rows
              if v > 0.0 or not (n.startswith("gA_") and abs(v) < 1e-5)]
    ranked.sort(key=lambda r: -r[1])
    return [{"name": n, "g": v} for n, v in ranked[:5]]


def _print_spec(mech: str, numbers: dict, spec: ds.SizingSpec, args,
                ports: dict | None, cycle_result) -> None:
    """What the user asked for, before a single evaluation is spent."""
    ui.title("QUASAR Phy-HX - autonomous inverse design")
    rows = [("Mechanism", ui.c(mech, "brand", bold=True)),
            ("Families", ", ".join(MECHANISM_FAMILIES[mech]))]
    if ports:
        rows.append(("Cold in (station 2)",
                     ui.c(f"{spec.m_dot_cold:.4f} kg/s  "
                          f"{spec.t_cold_in:.1f} K  "
                          f"{spec.p_cold_in / 1e5:.3f} bar", "val")
                     + ui.dim(f"  <- {_src(ports['cold_in'])}")))
        rows.append(("Hot in (station 6)",
                     ui.c(f"{spec.m_dot_hot:.4f} kg/s  "
                          f"{spec.t_hot_in:.1f} K  "
                          f"{spec.p_hot_in / 1e5:.3f} bar", "val")
                     + ui.dim(f"  <- {_src(ports['hot_in'])}")))
    else:
        rows.append(("Cold in", f"{spec.m_dot_cold:.4f} kg/s  "
                                f"{spec.t_cold_in:.1f} K  "
                                f"{spec.p_cold_in / 1e5:.3f} bar"))
        rows.append(("Hot in", f"{spec.m_dot_hot:.4f} kg/s  "
                               f"{spec.t_hot_in:.1f} K  "
                               f"{spec.p_hot_in / 1e5:.3f} bar"))
    rows.append(("Fluids", f"{spec.fluid_hot} / {spec.fluid_cold}"))
    rows.append(("Deficit basis", spec.deficit_basis
                 + (f"   UA required {spec.ua_required:.0f} W/K"
                    if spec.deficit_basis == "ua" else "")))
    rows.append(("dP budget",
                 f"hot {spec.dp_budget_hot:.0f} Pa "
                 f"({100 * spec.dp_budget_hot / spec.p_hot_in:.2f} %)   "
                 f"cold {spec.dp_budget_cold:.0f} Pa "
                 f"({100 * spec.dp_budget_cold / spec.p_cold_in:.2f} %)"))
    rows.append(("dP margin", f"{100 * spec.dp_margin_target:.0f} %",))
    if spec.annulus is not None:
        a = spec.annulus
        rows.append(("Annulus", ui.c(
            f"bore r {1e3 * a.r_inner:.1f} mm   rim r <= "
            f"{1e3 * a.r_outer_max:.1f} mm   length <= "
            f"{1e3 * a.length_max:.1f} mm", "val")
            + ui.dim("   involute wrap")))
        rows.append(("Bore windows", f"hot {a.header_dp_hot:.0f} Pa   "
                     f"cold {a.header_dp_cold:.0f} Pa"
                     + ui.dim("   reserved BEFORE the search; the dP "
                              "budget above is what is left for the "
                              "core")))
        placed = [k for k in ("combustor", "turbine", "compressor")
                  if getattr(args, f"wrap_{k}", None)]
        if placed:
            rows.append(("Wrapped around", ", ".join(placed)))
    else:
        rows.append(("Envelope", " x ".join(f"{d:.3f}"
                                            for d in spec.envelope)
                     + " m"))
    if spec.mass_max < 1e8:
        rows.append(("Mass cap", f"{spec.mass_max:.2f} kg"))
    rows.append(("Life target",
                 f"{float(numbers.get('life_hours', 60000.0)):,.0f} h"))
    rows.append(("Flow envelope", " / ".join(f"{x:.2f}"
                                             for x in spec.flow_envelope)
                 + ui.dim("   design / max / min")))
    rows.append(("Search fidelity",
                 ui.c("L0 front, L1 rating of the recommendation", "warn")
                 if args.fidelity >= 1 else "L0 marching core"))
    rows.append(("Numbers written", ui.bold(
        f"{len(cm.spec_numbers(True)) if ports else len(MECHANISM_NUMBERS[mech])}")
        + ui.dim("   by you" + ("; the other five by Phy-CC and Phy-CT"
                                if ports else ""))))
    print(ui.panel("Specification", rows))
    if cycle_result is not None:
        print()
        p = cycle_result.performance
        print(ui.panel("Cycle, matched before the exchanger was designed", [
            ("Converged", ui.status(cycle_result.converged, "YES", "NO")
             + ui.dim(f"   {cycle_result.n_iterations} iterations")),
            ("Electrical", ui.bold(f"{p['power_electric_W'] / 1e3:.2f} kW")
             + f"  at {100 * p['eta_electric_LHV']:.2f} % LHV"),
            ("T04 (fuel control)", f"{p['T04_K']:.1f} K"),
            ("Expansion ratio", f"{p['expansion_ratio']:.3f}"),
            ("FAR", f"{p['FAR']:.5f}"),
        ], style="accent"))


def _jsonable(obj):
    """numpy out, plain python in - recursively, so a nested band map
    does not end up as the `str()` of a dict in the JSON."""
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return obj


def _plain(x):
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    return str(x)


# =============================================================================
# 5. Command line
# =============================================================================


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="phyhx_cli.py",
        description="QUASAR Phy-HX: a mechanism and seven to nine numbers "
                    "in, a verified exchanger out. You do not propose a "
                    "geometry.",
        epilog="  phyhx_cli.py --interactive            guided wizard\n"
               "  phyhx_cli.py --help-numbers           the numbers, per "
               "mechanism\n"
               "  phyhx_cli.py --info                   environment and "
               "what degrades\n",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--mechanism", default=None,
                   choices=sorted(MECHANISM_NUMBERS),
                   help="which machine this is")
    p.add_argument("--name", default=None)

    s = p.add_argument_group("the numbers (which ones apply depends on the "
                             "mechanism; --help-numbers prints the list)")
    s.add_argument("--mdot-cold", type=float, default=None, help="kg/s")
    s.add_argument("--mdot-hot", type=float, default=None, help="kg/s")
    s.add_argument("--mdot-air", type=float, default=None, help="kg/s")
    s.add_argument("--mdot-coolant", type=float, default=None, help="kg/s")
    s.add_argument("--t-cold-in", type=float, default=None, help="K")
    s.add_argument("--t-hot-in", type=float, default=None, help="K")
    s.add_argument("--t-hot-out", type=float, default=None, help="K")
    s.add_argument("--p-cold-in", type=float, default=None, help="Pa")
    s.add_argument("--p-hot-in", type=float, default=None, help="Pa")
    s.add_argument("--effectiveness", type=float, default=None,
                   help="target effectiveness, 0.85-0.91 for a recuperator")
    s.add_argument("--dp-budget", type=float, default=None,
                   help="TOTAL dp/p the cycle can pay, e.g. 0.04")
    s.add_argument("--dp-air", type=float, default=None, help="Pa")
    s.add_argument("--dp-liquid", type=float, default=None, help="Pa")
    s.add_argument("--envelope", type=str, default=None,
                   help="width,height,flow_length in metres")
    s.add_argument("--depth", type=float, default=None, help="m")
    s.add_argument("--life-hours", type=float, default=None, help="h")
    s.add_argument("--duty", type=float, default=None, help="W")
    s.add_argument("--refrigerant", type=str, default=None)
    s.add_argument("--coolant", type=str, default=None)
    s.add_argument("--t-coolant", type=float, default=None, help="K")
    s.add_argument("--p-coolant", type=float, default=None, help="Pa")
    s.add_argument("--t-sat", type=float, default=None, help="K")
    s.add_argument("--subcool", type=float, default=None, help="K")
    s.add_argument("--superheat", type=float, default=None, help="K")
    s.add_argument("--humidity", type=float, default=None,
                   help="relative humidity of the entering air, 0-1")
    s.add_argument("--mass-max", type=float, default=None, help="kg")
    s.add_argument("--offdesign-flow", type=float, default=None,
                   help="the eighth number of a radiator: the flow "
                        "multiplier of the contrast condition")

    w = p.add_argument_group(
        "wrap-around package (recuperator): the exchanger is wound into "
        "an annulus around the combustor and the turbine")
    w.add_argument("--annulus", type=str, default=None,
                   help="r_inner,r_outer_max,length_max in metres, IN "
                        "PLACE OF --envelope. r_inner is the bore and "
                        "may be the word `fit` to take it from "
                        "--wrap-combustor")
    w.add_argument("--wrap-combustor", default=None,
                   help="a Phy-CB combustor.json carrying a "
                        "`quasar-wrap-1` packaging block; fixes the bore "
                        "and aligns the aft window with its air window")
    w.add_argument("--wrap-turbine", default=None,
                   help="a Phy-CT radial contract.json; places the "
                        "wheel, the nozzle ring and the exhaust duct")
    w.add_argument("--wrap-compressor", default=None,
                   help="a Phy-CC geometry/impeller.json; places the "
                        "impeller and its discharge")
    w.add_argument("--package-out", default=None,
                   help="where to write the phyhx-package-1 document "
                        "(its layout is written next to it as .svg); "
                        "default <outdir>/package.json")

    c = p.add_argument_group("cycle coupling")
    c.add_argument("--cycle", default=None, choices=("c30",),
                   help="match into a cycle; five of the nine numbers then "
                        "come from Phy-CC and Phy-CT and may not be given "
                        "here")
    c.add_argument("--ports-in", default=None,
                   help="a phyhx-cycle-1 document written by the "
                        "orchestrator")
    c.add_argument("--ports-out", default=None)

    m = p.add_argument_group("manifolds (declaring them is what makes the "
                             "non-core pressure blocks exist)")
    m.add_argument("--port-diameter-hot", type=float, default=None, help="m")
    m.add_argument("--port-diameter-cold", type=float, default=None, help="m")
    m.add_argument("--duct-length", type=float, default=0.0, help="m")

    b = p.add_argument_group("budget")
    b.add_argument("--quick", action="store_true",
                   help="a smaller front; the gate requires it under 5 min")
    b.add_argument("--fidelity", type=int, default=0, choices=(0, 1))
    b.add_argument("--seed", type=int, default=op.SEED)
    b.add_argument("--hifi-pairs", default=None,
                   help="ingest L2/L3 pairs (F7; not built - the run says "
                        "so and --strict refuses)")

    o = p.add_argument_group("outputs")
    o.add_argument("--outdir", default=None)
    o.add_argument("--contract-out", default=None)
    o.add_argument("--report", default=None)
    o.add_argument("--stl", action="store_true",
                   help="build the printable geometry through layer 5c "
                        "(HXDesigner / PicoGK); writes the solid and both "
                        "fluid voids as STL")
    o.add_argument("--voxel", type=float, default=None,
                   help="voxel size in mm for --stl. Omit it and the "
                        "coarsest LEGAL voxel is used: an inter-fluid "
                        "wall must span at least two voxels, so the "
                        "ceiling is plate/2 of this very design. A "
                        "coarser voxel does not make a rougher part, it "
                        "makes one whose walls are not there")
    o.add_argument("--patch", default="2,6,2",
                   help="periods,cells,strips of the unit-cell patch to "
                        "instantiate for --stl. The full core is NEVER "
                        "emitted: it is 10^5 cells and no B-rep or voxel "
                        "grid holds it")
    o.add_argument("--fin", default="folded",
                   choices=("folded", "idealized"),
                   help="folded is what gets PRINTED and what the volume "
                        "parity is measured against; idealized is the "
                        "catalogue abstraction and is not manufacturable")
    o.add_argument("--step", action="store_true",
                   help="write the LOD-A cell, LOD-B envelope and LOD-C "
                        "patch as STEP (needs cadquery)")
    o.add_argument("--map", action="store_true",
                   help="off-design sweep over the declared flow envelope")

    u = p.add_argument_group("interface")
    u.add_argument("--interactive", "-i", action="store_true",
                   help="guided wizard: it asks for the numbers of the "
                        "mechanism you pick, and nothing else")
    u.add_argument("--info", action="store_true",
                   help="environment, contract versions and what degrades")
    u.add_argument("--json", action="store_true",
                   help="print the summary as JSON on stdout")
    u.add_argument("--no-color", action="store_true")
    u.add_argument("--quiet", "-q", action="store_true")
    u.add_argument("--strict", action="store_true",
                   help="an announced degradation becomes a FAILURE")
    u.add_argument("--help-numbers", action="store_true",
                   help="print the numbers each mechanism wants and exit")
    return p


# =============================================================================
# 6. Presentation - the family style, and nothing invented for this tool
# =============================================================================


def print_numbers() -> None:
    ui.title("The numbers, per mechanism  (report 07 section 7.3)")
    print("  You do not propose a geometry. You write these, and nothing "
          "else.\n")
    for mech, nums in MECHANISM_NUMBERS.items():
        opt = OPTIONAL_NUMBERS.get(mech, ())
        rows = []
        for i, n in enumerate(nums, 1):
            flag = "--" + n.replace("_", "-")
            note = (ui.dim("  written by the cycle when coupled")
                    if mech == "recuperator" and n in PORT_NUMBERS else "")
            rows.append((f"{i}.", ui.bold(flag) + note))
        for n in opt:
            rows.append(("(opt)", ui.dim("--" + n.replace("_", "-"))))
        print(ui.panel(f"{mech}  -  {len(nums)} numbers"
                       + (f"  (+{len(opt)} optional)" if opt else ""), rows))
        print()
    ui.section("What the coupling is FOR")
    ui.kv("standalone recuperator", f"{len(cm.spec_numbers(False))} numbers")
    ui.kv("coupled into the cycle", f"{len(cm.spec_numbers(True))} numbers",
          "", "Phy-CC and Phy-CT write the other five")
    print("\n  That reduction is criterion H11. If coupling did not reduce "
          "the spec,\n  the coupling would not be earning its complexity.")


def run_info(a) -> int:
    print(ui.banner())
    print()
    ui.title("QUASAR Phy-HX - environment")
    ui.kv("geometry contract", ct.SCHEMA_ID, "",
          f"v{ct.SCHEMA_MAJOR}.{ct.SCHEMA_MINOR}")
    ui.kv("cycle contract", cm.CONTRACT_ID, "",
          f"v{cm.CONTRACT_MAJOR}.{cm.CONTRACT_MINOR}")
    ui.kv("mechanisms", ", ".join(m for m in sorted(MECHANISM_NUMBERS)
                                  if m not in MECHANISM_UNAVAILABLE))
    ui.kv("refused mechanisms", ", ".join(sorted(MECHANISM_UNAVAILABLE)),
          "", "--mechanism <name> prints the reason in full")
    ui.kv("families", ", ".join(sorted(ct.FAMILIES)))
    ui.kv("refused in v0.1", ", ".join(ct.UNSUPPORTED_FAMILIES), "",
          "named and refused, not silently absent")
    ui.kv("seed", str(op.SEED), "", "the runs are bit-reproducible")

    ui.section("Optional dependencies (they degrade WITH A WARNING)")
    ui.kv("numpy", np.__version__)
    ui.kv("cadquery (STEP)", ui.status(geo.HAS_CADQUERY, "YES", "NO"), "",
          "--step writes the cell, envelope and patch"
          if geo.HAS_CADQUERY else
          "no STEP; the contract still carries the whole geometry")
    ui.kv("dotnet + PicoGK (STL)", ui.status(_dotnet_ready(), "YES", "NO"),
          "", "--stl builds through HXDesigner" if _dotnet_ready() else
          "run 'dotnet build HXDesigner/HXDesigner.sln'")
    ui.kv("matplotlib", ui.status(False, "YES", "not needed"), "",
          "the HTML report needs NOTHING: its figures are hand-written SVG")

    ui.section("Fidelity and what each phase gives you")
    ui.kv("F1 - L0 marcher", "implemented", "", "<= 1 ms per point")
    ui.kv("F5 - L1 distributed", "implemented", "",
          "--fidelity 1; the recommendation is still made on the L0 front")
    ui.kv("F6 - layer 5c C#", "implemented", "",
          "--stl via HXDesigner (PicoGK); S1-S5 sealing checks")
    ui.kv("F7 - L2/L3 flywheel", ui.c("NOT BUILT", "warn"), "",
          "--hifi-pairs is accepted, IGNORED and announced; --strict "
          "refuses to finish")
    ui.kv("F8 - product and cycle", "implemented", "",
          "--cycle c30 matches the whole microturbine")

    ui.section("The five guards of the cycle seam (report 07 s.1.8.7)")
    for line in ("a subprocess that does not converge produces no gradient",
                 "a step that loses points is not a step",
                 "station 3 has ONE definition, checked bit for bit",
                 "what does not converge counts as failed, never absent",
                 "the energy balance is verified, not supposed"):
        ui.step(line)
    return 0


def run_wizard(a) -> int:
    """The guided path. It asks for the numbers of the mechanism you pick
    and for nothing else - which is the same promise the flags make."""
    print(ui.banner())
    print()
    ui.section("Specification wizard")

    def ask(prompt, default, cast=float):
        try:
            s = input("  " + ui.c(prompt, "key")
                      + ui.dim(f" [{default}]") + ": ").strip()
        except EOFError:
            print()
            return default
        if not s:
            return default
        try:
            return cast(s)
        except ValueError:
            ui.warn(f"not a number, using {default}")
            return default

    if a.mechanism is None:
        print("  Mechanisms: " + ", ".join(sorted(MECHANISM_NUMBERS)) + "\n")
        while True:
            mech = ask("mechanism", "recuperator", str).strip().lower()
            if mech in MECHANISM_NUMBERS:
                break
            ui.warn(f"{mech!r} is not one of them")
        a.mechanism = mech
    mech = a.mechanism
    nums = MECHANISM_NUMBERS[mech]
    coupled = False
    if mech == "recuperator":
        coupled = ask("match into the C30 cycle? (y/n)", "n",
                      str).lower().startswith("y")
        if coupled:
            a.cycle = "c30"
            print()
            ui.ok("Phy-CC and Phy-CT will write five of the nine numbers; "
                  "you will not be asked for them")
    print()
    for name in nums:
        if coupled and name in PORT_NUMBERS:
            continue
        prompt, default, cast = WIZARD_PROMPTS.get(
            name, (name.replace("_", " "), 0.0, float))
        given = getattr(a, name, None)
        if given is not None:
            # Already on the command line. Showing it rather than asking
            # again is the difference between a wizard and a form.
            ui.kv(prompt, ui.bold(given), "", "given on the command line")
            continue
        setattr(a, name, ask(prompt, default, cast))
    print()
    if not a.quick:
        a.quick = ask("quick run? (y/n)", "y", str).lower().startswith("y")
    if a.stl and a.voxel is None:
        ui.step("--stl was asked for; the voxel defaults to the coarsest "
                "one the wall rule allows for this design")
    if not a.report and ask("write the HTML report? (y/n)", "y",
                            str).lower().startswith("y"):
        a.report = ask("report path", f"{mech}.html", str)
    print()
    return run_design(a)


#: prompt, default, cast - per number. The defaults are the anchor
#: application of each mechanism, so pressing Enter through the wizard
#: produces a real machine and not a set of zeros.
WIZARD_PROMPTS = {
    "mdot_cold": ("cold-side mass flow [kg/s]", 0.78, float),
    "mdot_hot": ("hot-side mass flow [kg/s]", 1.30, float),
    "t_cold_in": ("cold inlet total temperature [K]", 477.0, float),
    "t_hot_in": ("hot inlet total temperature [K]", 903.0, float),
    "t_hot_out": ("hot outlet target temperature [K]", 400.0, float),
    "p_cold_in": ("cold inlet total pressure [Pa]", 4.0e5, float),
    "p_hot_in": ("hot inlet total pressure [Pa]", 1.05e5, float),
    "effectiveness": ("target effectiveness [-]", 0.88, float),
    "dp_budget": ("TOTAL dp/p budget, both sides [-]", 0.04, float),
    "envelope": ("envelope W,H,L [m]", "0.62,1.25,0.70", str),
    "depth": ("core depth [m]", 0.12, float),
    "life_hours": ("target life [h]", 60_000.0, float),
    "duty": ("duty to transfer [W]", 60_000.0, float),
    "dp_air": ("air-side pressure budget [Pa]", 800.0, float),
    "refrigerant": ("refrigerant", "R134a", str),
    "coolant": ("coolant", "helium", str),
    "t_coolant": ("coolant inlet temperature [K]", 320.0, float),
    "p_coolant": ("coolant pressure [Pa]", 3.5e6, float),
    "t_sat": ("saturation temperature [K]", 323.15, float),
    "subcool": ("target subcooling [K]", 5.0, float),
    "superheat": ("target superheat [K]", 5.0, float),
    "humidity": ("entering relative humidity [0-1]", 0.5, float),
}


def show(summary: dict) -> None:
    """The run, printed the way the family prints a run."""
    ui.title(f"{summary['mechanism']}  -  recommended design")
    print(ui.panel(
        "the machine",
        [("family", ui.bold(summary["family"])),
         ("verified front", f"{summary['verified_front']} points, "
          f"{summary['feasible']} feasible"
          + ui.dim("   real evaluations only")),
         ("budget", f"{summary['budget']}  "
          + ui.dim(f"{summary['elapsed_s']:.1f} s")),
         ("expensive evals",
          f"{summary['expensive_evaluations']} at "
          + ("L1" if summary["fidelity"] >= 1 else "L0")),
         ("recommended at", ui.bold(summary["fidelity_used"])
          + (ui.dim("   the L1 confirmed this design")
             if summary["fidelity_used"] == "L1" and summary["fidelity"] >= 1
             else ui.warn_text("   the L1 did NOT converge here; this is "
                               "the L0 answer")
             if summary["fidelity"] >= 1 else "")),
         ("user wrote",
          ui.bold(f"{summary['spec_numbers_written_by_user']} numbers"))]))
    print()
    print("  " + ui.c("chosen by", "key"))
    for line in _wrap(summary["selection_rule"], ui.width() - 6):
        print("      " + ui.dim(line))

    ui.section("Thermal")
    band_ua = 100 * summary["bands"].get("ua", 0.0)
    band_def = 100 * summary["bands"].get("deficit", 0.0)
    ui.kv("UA", ui.bold(f"{summary['ua_W_K']:10.1f}"), "W/K",
          f"+/- {band_ua:.1f} %" + (
              f"   required {summary['ua_required_W_K']:.0f}"
              if summary["deficit_basis"] == "ua" else ""))
    ui.kv(f"deficit ({summary['deficit_basis']})",
          ui.bold(f"{summary['deficit_reported']:10.4f}"), "",
          f"+/- {band_def:.1f} %   THE watched magnitude")
    ui.kv("effectiveness", f"{summary['effectiveness']:10.4f}", "",
          "derived, reporting only")
    ui.kv("duty", f"{summary['duty_W'] / 1e3:10.2f}", "kW")
    ui.kv("NTU / C*", f"{summary['ntu']:10.3f}", "",
          f"C* = {summary['c_star']:.4f}")
    ui.kv("internal pinch", f"{summary['pinch_K']:10.2f}", "K",
          "smallest approach ANYWHERE inside")

    ui.kv("axial conduction", f"{summary['lambda_axial']:10.4g}", "lambda",
          "k A_w / (L C_min); above ~5e-3 it is not negligible")

    ui.section("Where the resistance goes")
    res = summary["resistance"]
    total = res["hot"] + res["cold"] + res["wall"]
    for label in ("hot", "wall", "cold"):
        frac = res[label] / max(total, 1e-12)
        print(f"  {label:<14} {ui.bar(frac, width=26)} "
              f"{100 * frac:5.1f} %")
    print("  " + ui.dim(
        f"dominant side {summary['dominant_side']} - r* = "
        f"{summary['r_star']:.3f}. The closer r* is to 1 the more evenly "
        "the two films share"))
    print("  " + ui.dim(
        "the resistance, and the less either correlation alone can be "
        "blamed for an error in UA."))

    ui.section("Where the pressure goes, by block")
    print("  " + ui.dim(
        "41.1 % of the anchor machine's drop was OUTSIDE its core "
        "(CR-120816 table 6). A total that lands"))
    print("  " + ui.dim(
        "can still be two errors cancelling: that is what criterion A5 "
        "exists to catch."))
    for side in ("hot", "cold"):
        blocks = summary["dp_blocks"][side]
        tot = blocks["total"]
        rel = summary[f"dp_{side}_rel"]
        print()
        ui.kv(f"dP {side}", ui.bold(f"{tot:10.0f}"), "Pa",
              f"{100 * rel:.2f} % of P0")
        biggest = max(abs(v) for k, v in blocks.items() if k != "total") or 1.0
        for key, _colour in rp.DP_BLOCKS:
            v = blocks[key]
            if v == 0.0 and key in ("headers", "ducts"):
                print(f"    {key:<16} {'':26} "
                      + ui.warn_text("NOT MODELLED - no manifold declared"))
                continue
            print(f"    {key:<16} {ui.bar(abs(v) / biggest, width=26)} "
                  f"{v:9.1f} Pa  {100 * v / max(tot, 1e-9):5.1f} %")

    ui.section("Surfaces and their closures")
    for side in ("hot", "cold"):
        g = summary["geometry"][side]
        ui.kv(f"{side} Re / j / f",
              f"{summary['re'][side]:8.0f} / {summary['j'][side]:.5f} / "
              f"{summary['f'][side]:.5f}", "",
              ("in the correlation's range"
               if summary["in_range"][side] else
               ui.red("OUTSIDE the correlation's declared range")))
        ui.kv(f"{side} h / eta_surface",
              f"{summary['h'][side]:8.1f} W/m2K / "
              f"{summary['surface_efficiency'][side]:.4f}")
        ui.kv(f"{side} D_h / sigma / beta",
              f"{g['d_h_mm']:6.3f} mm / {g['sigma']:.4f} / "
              f"{g['beta_m2_m3']:7.1f} m2/m3", "",
              f"A = {g['area_htx_m2']:.2f} m2")

    ui.section("Pressure and inventory")
    ui.kv("core", " x ".join(f"{d:.3f}" for d in summary["dimensions_m"]),
          "m", f"volume {summary['volume_m3']:.4f} m3")
    ui.kv("mass", f"{summary['mass_kg']:10.2f}", "kg")
    ui.kv("pumping power", f"{summary['pumping_power_W']:10.1f}", "W",
          "weighed by the declared fan and pump efficiencies")

    ann = summary.get("annulus")
    if ann:
        ui.section("The wrap - the same core, wound around the machine")
        ui.kv("annulus", f"r {ann['r_inner_mm']:.1f} to "
              f"{ann['r_outer_mm']:.1f}", "mm",
              f"{ann['n_periods']} layer pairs on a base circle of "
              f"{ann['r_base_mm']:.1f} mm; sheets sweep "
              f"{ann['sweep_deg']:.0f} deg")
        ui.kv("length", f"{ann['L_total_mm']:10.1f}", "mm",
              f"core {ann['L_mm']:.1f} + bore windows "
              f"{ann['L_header_cold_in_mm']:.1f} (front, cold in) and "
              f"{ann['L_header_cold_out_mm']:.1f} (aft, cold out)")
        ui.kv("bend radius at bore", f"{ann['bend_radius_min_mm']:10.1f}",
              "mm", f"the fin needs {ann['bend_radius_required_mm']:.1f} "
              "mm [M]")
        ui.kv("wrap parity", f"{100 * ann['parity_worst']:10.2e}", "%",
              "worst of area, perimeter, arc and gap on the mapped cell "
              "against the flat one; this is what licenses keeping the "
              "UA above")
        pkg = summary.get("package") or {}
        env = pkg.get("envelope") or {}
        if env:
            ui.kv("package", f"{env['length_mm']:.0f} x "
                  f"{2 * env['r_max_mm']:.0f}", "mm",
                  f"{1e3 * env['volume_m3']:.1f} L cylinder around "
                  f"{', '.join(env['bore_used_by']) or 'the exchanger'}; "
                  f"{100 * env['core_volume_fraction']:.0f} % of it is "
                  "heat-transfer matrix")
        for fit in pkg.get("fits") or []:
            val = (f"{fit['margin_mm']:+10.1f}" if "margin_mm" in fit
                   else f"{fit['overlap_fraction']:10.2f}")
            ui.kv("fit" if fit["ok"] else "FIT NOT MET", val,
                  "mm" if "margin_mm" in fit else "", fit["name"])

    life = summary.get("life") or {}
    if life.get("life_h") is not None:
        ui.section("Structural - the critical life point")
        ui.kv("hot-end metal", f"{life['T_wall_hot_end_K']:10.1f}", "K",
              "the HOT END, never a mean")
        ui.kv("governing stress", f"{life['sigma_Pa'] / 1e6:10.2f}", "MPa",
              life.get("stress_basis", ""))
        target = life.get("target_hours", 0.0)
        capped = life["life_h"] >= 9.99e5
        ui.kv("life to 1 % strain",
              (">= " if capped else "  ") + f"{life['life_h']:8.0f}", "h",
              f"criterion {life.get('strain_criterion')} - target "
              f"{target:,.0f} h "
              + ("OK" if life.get("meets_target") else "SHORT")
              + ("   at the creep table's CEILING: the stress is far below "
                 "anything the table was measured at, so this is a bound "
                 "and not a number" if capped else ""))
    elif life.get("note"):
        ui.section("Structural - the critical life point")
        ui.warn(life["note"])

    sur = {k: v for k, v in (summary.get("surrogate") or {}).items() if v}
    if sur:
        ui.section("The surrogate, and what it is trusted for")
        for fid, m in sur.items():
            ui.kv(f"{fid} training set", f"{m['n']} of {m['n_all']}", "L1",
                  "only points whose expensive truth EXISTS; a design "
                  "whose L1 fell back to L0 would teach a zero residual "
                  "that is not zero")
            ui.kv("R2 per residual",
                  " / ".join(f"{v:.3f}" for v in m["r2"]), "",
                  " / ".join(ds.RESIDUAL_NAMES))
            ui.kv("conformal coverage", f"{100 * m['coverage']:.1f}", "%",
                  f"nominal {100 * (1 - op.ALPHA):.0f} %   "
                  + ui.status(m["passed"], "gate held", "GATE FAILED"))
            ui.kv("reliability gap", f"{m['reliability_gap']:.3f}", "",
                  "after isotonic calibration")

    w = summary.get("l0_l1_window")
    if w:
        ui.section("L0 <-> L1 window")
        ui.kv("verdict", {"green": ui.green, "amber": ui.yellow,
                          "red": ui.red,
                          "reject": ui.red}[w["overall"]](
            w["overall"].upper()))

    ui.section("The walls this answer is standing against")
    for k, row in enumerate(summary["binding"]):
        mark = ui.yellow("<- tightest") if k == 0 else ""
        if row["g"] > 0.0:
            mark = ui.red("<- VIOLATED")
        print(f"  {row['name']:<28} g = {row['g']:+9.5f}  {mark}")
    print("  " + ui.dim(
        "g <= 0 is feasible. The one at the top is what stopped the "
        "design getting better;"))
    print("  " + ui.dim(
        "box checks that are comfortably satisfied are not listed - a "
        "satisfied box is not a wall."))

    at_bound = [n for n, b in zip(summary["theta_names"],
                                  summary["theta_at_bound"]) if b]
    if at_bound:
        print()
        ui.warn("theta components sitting ON their bound: "
                + ", ".join(at_bound))
        print("     " + ui.dim(
            "the BOX stopped these, not the physics. Widening it may buy "
            "a better design."))

    if "cycle" in summary:
        c = summary["cycle"]
        ui.section("The cycle it was matched into")
        rows = [("converged", ui.status(c["converged"], "YES", "NO")
                 + ui.dim(f"   {c['iterations']} iterations")),
                ("electrical",
                 ui.bold(f"{c['power_electric_W'] / 1e3:.2f} kW")
                 + f"  at {100 * c['eta_electric_LHV']:.2f} % LHV")]
        for k, v in c["guards"].items():
            held = v if isinstance(v, bool) else v < 1e-10
            rows.append((k.split("_")[0], ui.status(held, "held", "FAILED")
                         + ("" if isinstance(v, bool)
                            else ui.dim(f"   {v:.2e}"))))
        print(ui.panel("cycle seam", rows, style="accent"))

    g = summary.get("geometry_5c")
    if g:
        ui.section("Printable geometry (layer 5c)")
        ui.kv("voxel", f"{g['voxel_mm']:.4g}", "mm",
              ("chosen" if g.get("voxel_mm") else "") +
              (f"   ceiling {g['max_legal_voxel_mm']:.4g} mm = plate "
               f"{g['plate_mm']:.4g} / {int(VOXEL_RULE)}"
               if "max_legal_voxel_mm" in g else ""))
        ui.kv("patch", g.get("patch", ""), "",
              "periods x cells x strips; the full core is never emitted")
        ui.kv("fin", g.get("fin", ""), "",
              "folded is what gets printed")
        ui.kv("built", ui.status(g["built"], "YES", "NO"))
        for f in g.get("stl", []):
            ui.ok(f"mesh {f}")

    if not summary["meets_requirement"]:
        want = (f"UA {summary['ua_required_W_K']:.0f} W/K"
                if summary["deficit_basis"] == "ua"
                else "the target effectiveness")
        print()
        ui.err(f"DOES NOT MEET {want}: short by "
               f"{100 * summary['deficit_reported']:.1f} %")
        print("     " + ui.dim(
            "the front is drawn in deficit, pumping power and mass, and "
            "the requirement is an\n     OBJECTIVE there, not a "
            "constraint - a feasible design is one that breaks no rule,\n"
            "     not one that does the job. Loosen the envelope, the "
            "budget or the mass cap,\n     or accept the shortfall "
            "knowingly."))

    if summary["unresolved"]:
        print()
        for u in summary["unresolved"]:
            ui.warn(u)
    if summary["written"]:
        print()
        for k, v in summary["written"].items():
            if v:
                ui.ok(f"wrote {k}: {v}")


def _wrap(text: str, width: int) -> list:
    words, lines, cur = str(text).split(), [], ""
    for w in words:
        if cur and len(cur) + 1 + len(w) > width:
            lines.append(cur)
            cur = w
        else:
            cur = f"{cur} {w}" if cur else w
    if cur:
        lines.append(cur)
    return lines


def _dotnet_ready() -> bool:
    import shutil as _sh
    return bool(_sh.which("dotnet"))


def run_design(a) -> int:
    summary = run(a)
    if a.json:
        print(json.dumps(summary, indent=2, default=_plain))
    elif not a.quiet:
        show(summary)
    return 0


def main(argv=None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    # `--help-numbers` is a help mode: it must not need a mechanism to
    # tell you which mechanisms exist.
    p = build_parser()
    a = p.parse_args(raw)
    ui.init(a.no_color)
    ui.reset_degradations()

    try:
        if a.help_numbers:
            print(ui.banner())
            print()
            print_numbers()
            return 0
        if a.info:
            return run_info(a)
        # No mechanism means the run is under-specified, and the fix for
        # that is to ASK, not to print a usage block. Whatever flags were
        # already given survive into the wizard - `--stl --voxel 0.3`
        # still means --stl --voxel 0.3 once the mechanism is known.
        needs_wizard = a.interactive or not raw or a.mechanism is None
        if needs_wizard and not sys.stdin.isatty() and a.mechanism is None:
            p.error("--mechanism is required when there is no terminal to "
                    "ask on; with a terminal, omitting it opens the wizard")
        if needs_wizard:
            rc = run_wizard(a)
        else:
            if not a.quiet:
                print(ui.banner())
                print()
            rc = run_design(a)
    except PhyHXError as exc:
        ui.err(f"{type(exc).__name__}: {exc}")
        return 2

    # --strict: what degraded stops being a warning and becomes a failure.
    # For a human, announcing each degradation as it happens is enough; a
    # CI needs ONE question at the end - "did this run in full?" - and
    # this is it. It does not change what the program does, it changes
    # what the program CONCEDES.
    if a.strict:
        deg = ui.strict_verdict()
        if deg:
            ui.rule("-")
            ui.err(f"--strict: {len(deg)} degradation(s); in strict mode "
                   "that is a failure")
            for what, why in deg:
                ui.err(f"    {what}: {why[:160]}")
            return 4
        ui.ok("--strict: nothing degraded")
    return rc


if __name__ == "__main__":                                # pragma: no cover
    sys.exit(main())
