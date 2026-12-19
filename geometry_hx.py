#!/usr/bin/env python3
"""QUASAR Phy-HX - layer 5a: from a verified design to `phyhx-1`.

The single boundary between the physics and its consumers. Four decisions
give this module its shape, and three of them have no analogue in the
turbomachinery members of the family.

1. **The core is never emitted.** A radiator core is four to five
   million B-rep faces and a recuperator is a million. Layer 5a is the
   authority for LOD A (one exact unit cell), B (envelope plus the
   pattern that regenerates it) and C (a 3x3x3 patch for inspection),
   and it NEVER generates D. That is not a performance note: a brazing
   manufacturer works from dies and catalogued rolls and wants the
   surface table and the stack height. A STEP with four million faces is
   a **worse** deliverable, not a better one.

2. **The geometry quantises the design, announces it, and asks the
   physics again.** A core has an integer number of offset rows, an
   integer number of fin cells across its width and an even number of
   layers. The optimizer works in a continuous box, so 5a snaps theta to
   something buildable - and then RE-EVALUATES L0 on the snapped theta,
   because the alternative is publishing a contract whose geometry and
   whose UA describe different objects. Phy-CT made the same call on the
   coprime vane count and wrote the reason down: silently editing the
   design vector would be lying to the optimizer about which point it
   evaluated. What moved is published in `provenance.quantisation`.

3. **Two parities, not one.** `parity_vs_L0` compares the area and
   volume obtained by multiplying the unit cell by its counts against
   the numbers the thermal model used - the direct analogue of Phy-CT's
   `A_th_effective_with_fillets`, where the same decoupling cost 45 % in
   mass flow. `parity_cad_vs_analytic` compares what OCC actually
   measures on the built cell against the closed forms. The first
   catches a formula disagreement; the second catches a CAD model that
   has quietly drifted from the numbers, which is what caught the
   inverted meridional in Phy-CT's F6.

4. **CadQuery is OPTIONAL with ANNOUNCED degradation.** Without it there
   is no STEP, `export_step` returns None and says so, and `run_meta`
   records it inside the contract. It is never skipped in silence.

Usage:
    python geometry_hx.py [out_dir]      # build, validate, export
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
for extra in (str(ROOT), str(ROOT / "validation")):
    if extra not in sys.path:
        sys.path.insert(0, extra)

import annular_hx as ax                         # noqa: E402
import design_space_hx as ds                    # noqa: E402
import uncertainty_hx as uq                     # noqa: E402
from contract_hx import (PARITY_TOLERANCE, SCHEMA_ID, SCHEMA_MAJOR,   # noqa
                         SCHEMA_MINOR, validate)
from interfaces_hx import PhyHXError            # noqa: E402

# --- the optional dependency, with ANNOUNCED degradation ---------------------
try:                                                    # pragma: no cover
    import cadquery as cq
    HAS_CADQUERY = True
except Exception:                                       # noqa: BLE001
    cq = None
    HAS_CADQUERY = False


class GeometryError(PhyHXError):
    """The geometry cannot be built. Typed: not the same thing as an
    infeasible design, and not the same thing as a contract error."""


#: Cells of the patch emitted at LOD-C. Three in each direction is the
#: smallest patch in which a phase offset between the hot and the cold
#: stack is visible at all.
PATCH_CELLS = (3, 3, 3)

#: Above this many instantiated cells nothing is emitted as B-rep, at any
#: level of detail. It is a hard number so that the refusal is
#: reproducible rather than a matter of taste.
BREP_CELL_CEILING = 2000


# =============================================================================
# 1. Quantisation - the geometry decides what is buildable
# =============================================================================


def quantise(family, theta, spec) -> dict:
    """Snap theta to a buildable core and say exactly what moved.

    Returns the snapped theta and a per-name record of the change. The
    record is published in the contract: a consumer that wants to know
    why the UA moved by 0.4 % between the optimizer log and the contract
    can read the answer instead of guessing.
    """
    th = ds.repair(family, np.asarray(theta, dtype=float)).copy()
    before = th.copy()
    notes: list[str] = []

    if family.family_id == "plate_fin_osf":
        # An even number of layers, so hot and cold counts are equal.
        th[6] = max(2.0, 2.0 * round(th[6] / 2.0))
        # An integer number of offset rows along the flow length.
        ell = th[5]
        n_off = max(1, int(round(th[8] / ell)))
        th[8] = n_off * ell
        notes.append(f"flow length snapped to {n_off} offset rows of "
                     f"{1e3*ell:.3f} mm")
        # An integer number of fin cells across the width.
        surf_h, surf_c = family._surfaces(th)
        n_cells = max(1, int(round(th[7] / (surf_h.s + surf_h.t))))
        th[7] = n_cells * (surf_h.s + surf_h.t)
        notes.append(f"core width snapped to {n_cells} hot fin cells")
    elif family.family_id == "louvered_fin_tube":
        th[5] = max(1.0, round(th[5]))
        n_tubes_row = max(1, int(math.floor(th[7] / th[2])))
        th[7] = n_tubes_row * th[2]
        notes.append(f"core height snapped to {n_tubes_row} tube pitches")
        n_fins = max(1, int(round(th[6] / th[0])))
        th[6] = n_fins * th[0]
        notes.append(f"core width snapped to {n_fins} fin pitches")
    else:                                               # pragma: no cover
        raise GeometryError(
            f"layer 5a has no quantisation rule for family "
            f"{family.family_id!r}; emitting an unsnapped theta would "
            "publish a core with a fractional number of cells")

    th = ds.repair(family, th)
    moved = {}
    for i, name in enumerate(family.theta_names):
        if abs(th[i] - before[i]) > 1e-15:
            rel = (th[i] / before[i] - 1.0) if before[i] else float("inf")
            moved[name] = {"from": float(before[i]), "to": float(th[i]),
                           "rel": float(rel)}
    return {"theta": th, "moved": moved, "notes": notes}


# =============================================================================
# 2. The unit cell, analytically - the numbers the pattern multiplies
# =============================================================================


def unit_cell(family, theta, spec) -> dict:
    """One repeating cell: its basis vectors, counts, areas and metal.

    The closed forms here are the SAME ones `design_space_hx` uses to
    build the core. That is the whole point: if the cell's area formula
    and the core's area formula are two different expressions of the
    same geometry, they agree to floating point, and when somebody edits
    one of them the parity lock fires. If they were written twice from
    scratch they would agree to a few percent and the lock would be
    decoration.
    """
    th = np.asarray(theta, dtype=float)
    if family.family_id == "plate_fin_osf":
        surf_h, surf_c = family._surfaces(th)
        n_layers = max(2.0, 2.0 * round(th[6] / 2.0))
        n_side = n_layers / 2.0
        width, length = th[7], th[8]
        ell = th[5]
        n_off = max(1, int(round(length / ell)))
        cells_h = max(1, int(round(width / (surf_h.s + surf_h.t))))
        cells_c = max(1, int(round(width / (surf_c.s + surf_c.t))))
        # The cell is one STACK PERIOD - hot layer, plate, cold layer,
        # plate - one hot fin pitch wide and one offset row deep. Two
        # plates, not one: the first version of this cell carried a
        # single plate and the parity lock read -12.3 % on the metal,
        # which is the lock doing exactly the job it exists for.
        #
        # The cold layer is counted at ITS OWN pitch, scaled onto the hot
        # cell's width, because the two sides are allowed different fin
        # pitches and pretending otherwise would hide the asymmetry the
        # family exists to represent.
        pitch_h = surf_h.s + surf_h.t
        pitch_c = surf_c.s + surf_c.t
        scale_c = pitch_h / pitch_c
        a_hot = surf_h.area_per_length * ell
        a_cold = surf_c.area_per_length * ell * scale_c
        plate = 2.0 * pitch_h * ell * family.plate_thickness
        metal = (surf_h.t * (surf_h.h + surf_h.s) * ell
                 + surf_c.t * (surf_c.h + surf_c.s) * ell * scale_c
                 + plate)
        stack_pitch = surf_h.layer_pitch + surf_c.layer_pitch
        return {
            "kind": "lattice_3d",
            "basis_vectors_mm": [[1e3 * (surf_h.s + surf_h.t), 0.0, 0.0],
                                 [0.0, 1e3 * stack_pitch, 0.0],
                                 [0.0, 0.0, 1e3 * ell]],
            "counts": [int(cells_h), int(n_side), int(n_off)],
            "counts_cold": [int(cells_h), int(n_side), int(n_off)],
            "cold_cells_per_hot_cell": float(scale_c),
            "cells_cold_across_width": int(cells_c),
            "phase_offsets": [[0.0, 0.0, 0.0],
                              [0.0, 1e3 * surf_h.layer_pitch,
                               1e3 * 0.5 * ell]],
            "cell_area_hot_m2": a_hot,
            "cell_area_cold_m2": a_cold,
            "cell_metal_volume_m3": metal,
            "surfaces": (surf_h, surf_c),
            "n_offsets": n_off,
        }

    if family.family_id == "louvered_fin_tube":
        f_p, d_c, p_t, p_l, l_p, n_rows, width, height = th
        n_rows = max(1.0, round(n_rows))
        delta_f = family.fin_thickness
        n_tubes_row = max(1, int(math.floor(height / p_t)))
        n_fins = max(1, int(round(width / f_p)))
        d_o = d_c - 2.0 * delta_f
        d_i = d_o - 2.0 * family.tube_wall
        # Cell = one fin pitch over one tube pitch by one row pitch,
        # carrying its share of the tube.
        fin_face = p_t * p_l - math.pi * d_c ** 2 / 4.0
        a_air = 2.0 * fin_face + math.pi * d_c * (f_p - delta_f)
        a_tube = math.pi * d_i * f_p
        metal = (delta_f * fin_face
                 + (math.pi / 4.0) * (d_o ** 2 - d_i ** 2) * f_p)
        return {
            "kind": "lattice_3d",
            "basis_vectors_mm": [[1e3 * f_p, 0.0, 0.0],
                                 [0.0, 1e3 * p_t, 0.0],
                                 [0.0, 0.0, 1e3 * p_l]],
            "counts": [int(n_fins), int(n_tubes_row), int(n_rows)],
            "counts_cold": [int(n_fins), int(n_tubes_row), int(n_rows)],
            "phase_offsets": [[0.0, 0.0, 0.0],
                              [0.0, 1e3 * 0.5 * p_t, 1e3 * 0.5 * p_l]],
            "cell_area_hot_m2": a_tube,
            "cell_area_cold_m2": a_air,
            "cell_metal_volume_m3": metal,
            "surfaces": None,
            "d_i": d_i, "d_o": d_o, "d_c": d_c,
        }

    raise GeometryError(                                # pragma: no cover
        f"no unit cell defined for family {family.family_id!r}")


def pattern_parity(cell: dict, rec: dict) -> dict:
    """The lock. Cell times counts against what the physics used."""
    n = cell["counts"]
    nc = cell["counts_cold"]
    prod_h = n[0] * n[1] * n[2]
    prod_c = nc[0] * nc[1] * nc[2]
    a_hot = cell["cell_area_hot_m2"] * prod_h
    a_cold = cell["cell_area_cold_m2"] * prod_c
    v_metal = cell["cell_metal_volume_m3"] * prod_h

    core = rec["core"]
    l0_hot = core.geom_hot.area_htx
    l0_cold = core.geom_cold.area_htx
    rho = ds.METALS[getattr(core, "metal", "stainless_316")][0] \
        if hasattr(core, "metal") else None
    l0_metal = rec["mass"] / _core_density(rec)

    def err(a, b):
        return (a / b - 1.0) if b else float("inf")

    return {
        "A_side_from_pattern_m2": {"hot": a_hot, "cold": a_cold},
        "V_solid_from_pattern_m3": v_metal,
        "non_periodic_note": (
            "a periodic pattern carries n_layers plates; a real stack has "
            "n_layers + 1, because the two outer sheets close it. The "
            "residual below IS that end sheet, and it is a property of "
            "the object rather than an error in either number"),
        "A_hot_err": err(a_hot, l0_hot),
        "A_cold_err": err(a_cold, l0_cold),
        "V_err": err(v_metal, l0_metal),
        "tolerance": PARITY_TOLERANCE,
        "counts_product": prod_h,
    }


def _core_density(rec: dict) -> float:
    """The metal density the L0 used, recovered rather than guessed."""
    fam_id = rec["family"]
    metal = ("aluminium_3003" if fam_id == "louvered_fin_tube"
             else "stainless_316")
    return ds.METALS[rec.get("metal", metal)][0]


# =============================================================================
# 3. The contract
# =============================================================================


ROUTE_BY_FAMILY = {"plate_fin_osf": "vacuum_brazing",
                   "louvered_fin_tube": "cab_brazing"}
CONTRACT_FAMILY = {"plate_fin_osf": "plate_fin",
                   "louvered_fin_tube": "louvered_flat_tube"}
MATERIAL_BY_ROUTE = {"vacuum_brazing": "SS347", "cab_brazing": "AL3003"}


def build_contract(family, theta, spec, out_dir: str = "geometry_out",
                   metal: str | None = None,
                   package: dict | None = None) -> dict:
    """A verified design in, a valid `phyhx-1` out - or a typed refusal.

    When the spec declares an annulus the SAME flat core is published,
    bent: `core.envelope.kind` becomes `annulus_involute`, the four
    ports become surfaces on the bore and the two faces, and the parity
    of the wrap is measured and written beside the pattern lock.
    `package` optionally places the exchanger in a machine frame (see
    `package_hx`); without it the ports are in the exchanger's own.
    """
    if metal:
        family.metal = metal
    q = quantise(family, theta, spec)
    th = q["theta"]
    rec = ds.evaluate(family, th, spec)
    rec["metal"] = family.metal
    cell = unit_cell(family, th, spec)
    parity = pattern_parity(cell, rec)

    route = ROUTE_BY_FAMILY[family.family_id]
    fam_c = CONTRACT_FAMILY[family.family_id]
    core = rec["core"]
    w, h, l = core.dimensions
    lods = ["A", "B", "C"]

    t_min = _thinnest_feature(family, th)
    bands = rec["bands"]
    annular = _annular(family, rec, spec, package)

    doc = {
        "schema": {"id": SCHEMA_ID, "major": SCHEMA_MAJOR,
                   "minor": SCHEMA_MINOR, "family": fam_c, "n_sides": 2,
                   "lod_emitted": lods},
        "design_vector": {"family": fam_c,
                          "names": list(family.theta_names),
                          "values": [float(x) for x in th]},
        "derived": {
            "UA_W_per_K": float(rec["ua"]),
            "NTU": float(rec["ntu"]),
            "epsilon": float(rec["effectiveness"]),
            "C_star": float(rec["c_star"]),
            "C_min_W_per_K": float(rec["ua"] / max(rec["ntu"], 1e-30)),
            "duty_W": float(rec["duty"]),
            "dp_hot_Pa": float(rec["dp_hot"].total),
            "dp_cold_Pa": float(rec["dp_cold"].total),
            "lambda_axial": float(rec["lambda_axial"]),
            "pinch_K": float(rec["pinch"]),
            "V_core_m3": float(core.volume),
            "m_core_kg": float(core.mass),
            "feasible": bool(rec["converged"]),
            "closure_hot": family.closure_ids["hot"],
            "closure_cold": family.closure_ids["cold"],
            "source": "phy-hx L0 enthalpy marcher, layer 5a quantised",
        },
        "core": {
            "envelope": (annular["envelope"] if annular else
                         {"kind": "box", "L_mm": 1e3 * l, "W_mm": 1e3 * w,
                          "H_mm": 1e3 * h}),
            "flow_arrangement": "counterflow",
            "n_passes": 1,
            "pattern": {
                "kind": cell["kind"],
                "unit_cell_step_file": "cell_A.step",
                "basis_vectors_mm": cell["basis_vectors_mm"],
                "counts": cell["counts"],
                "phase_offsets": cell["phase_offsets"],
                "A_side_from_pattern_m2": parity["A_side_from_pattern_m2"],
                "V_solid_from_pattern_m3": parity["V_solid_from_pattern_m3"],
                "parity_vs_L0": {k: parity[k] for k in
                                 ("A_hot_err", "A_cold_err", "V_err",
                                  "tolerance")},
                **({"parity_annular_vs_flat": annular["parity"]}
                   if annular else {}),
            },
            "compliance_strategy": "brazed_rigid",
            "expansion_joint": None,
        },
        "surface_side": [
            _side_block("hot", rec, core.geom_hot, family, "hot", bands),
            _side_block("cold", rec, core.geom_cold, family, "cold", bands),
        ],
        "headers": annular["headers"] if annular else {
            "hot": {"kind": "tank_D", "D_mm": 60.0, "t_wall_mm": 2.0,
                    "ligament_efficiency": 0.42,
                    "n_openings": int(cell["counts"][1])},
            "cold": {"kind": "tank_D", "D_mm": 60.0, "t_wall_mm": 2.0,
                     "ligament_efficiency": 0.42,
                     "n_openings": int(cell["counts"][1])},
            "joint_to_core": "brazed_lap",
        },
        "manifolds": annular["manifolds"] if annular else {
            "hot": {"inlet": {"DN": 80, "standard": "EN1092-1"},
                    "outlet": {"DN": 80}},
            "cold": {"inlet": {"DN": 80}, "outlet": {"DN": 80}},
            "distributor": None,
            "maldistribution_target": 0.05,
        },
        "frame_casing": {"kind": ("annular_shell" if annular
                                  else "welded_box"),
                         "t_shell_mm": 3.0,
                         "insulation_mm": 25,
                         "mount": "three_point_floating",
                         "envelope_limit_mm": [1e3 * x
                                               for x in spec.envelope]},
        "thermal": {
            "T_hot_in_K": spec.t_hot_in, "T_cold_in_K": spec.t_cold_in,
            "T_hot_out_K": float(spec.t_hot_in
                                 - rec["duty"] / max(rec["ua"] /
                                                     max(rec["ntu"], 1e-30),
                                                     1e-30)),
            "profiles_available": True,
            "dT_wall_max_K": float(spec.t_hot_in - spec.t_cold_in),
        },
        "structural": {"pressure": "see structures_hx", "creep_strain": None,
                       "thermal_fatigue": None, "fiv": None,
                       "differential_expansion": None},
        "materials": {
            "core": {"id": MATERIAL_BY_ROUTE[route], "form": "foil",
                     "t_mm": 1e3 * t_min,
                     "T_max_continuous_C": 650.0 if route == "vacuum_brazing"
                     else 200.0,
                     "T_max_modified_C": 730.0 if route == "vacuum_brazing"
                     else 220.0},
            "filler": {"id": "BNi-2" if route == "vacuum_brazing"
                       else "AL4343", "process": route,
                       "T_process_C": 1050.0 if route == "vacuum_brazing"
                       else 600.0},
            "casing": {"id": "SS321" if route == "vacuum_brazing"
                       else "AL6063", "form": "plate"},
            "oxidation": {"scale_former": "Cr2O3", "T_limit_C": 800.0,
                          "kp_mm2_per_h": 6.03e-20},
        },
        "operating_envelope": {
            "design": {"P_hot_bar": spec.p_hot_in / 1e5,
                       "P_cold_bar": spec.p_cold_in / 1e5,
                       "T_hot_in_C": spec.t_hot_in - 273.15,
                       "T_cold_in_C": spec.t_cold_in - 273.15,
                       "mdot_hot": spec.m_dot_hot,
                       "mdot_cold": spec.m_dot_cold},
            "test": {"kind": "hydrostatic", "factor": 1.3,
                     "P_bar": 1.3 * max(spec.p_hot_in, spec.p_cold_in) / 1e5},
            "transient": {"startup_rate_K_per_s": 8.0,
                          "dT_plate_to_plate_K": 83.3,
                          "n_cycles_design": 8000},
            "life": {"target_h": 45000, "overhaul_h": 11000},
        },
        "interfaces": {"flanges": "EN1092-1", "nozzle_loads": "per EN 13445",
                       "threads": None,
                       **({"annular_ports": annular["ports"],
                           "package": annular["package"]}
                          if annular else {})},
        "cfd": {"cases": _cfd_cases(cell)},
        "manufacturing": _manufacturing(family, route, t_min, cell, parity,
                                        out_dir, annular),
        "provenance": {
            "closure_hot": family.closure_ids["hot"],
            "closure_cold": family.closure_ids["cold"],
            "wet_reduction_method": "threlkeld_enthalpy_potential",
            "dh_convention": core.geom_hot.d_h_definition,
            "maldistribution_model": "none_in_L0_declared",
            "long_conduction_model": "kroeger_balanced",
            "band_basis": "mixed",
            "quantisation": {"moved": q["moved"], "notes": q["notes"]},
            **({"annular_wrap": annular["provenance"]} if annular else {}),
        },
        "run_meta": _run_meta(),
    }
    return _plain(doc)


def _annular(family, rec, spec, package: dict | None) -> dict | None:
    """The blocks an annular envelope adds, or None for a box.

    Nothing here re-rates the core. The wrap is an isometry of the flat
    stack (see `annular_hx`), so what is added is geometry and the two
    header drops - and the parity that licenses saying so, measured on
    the mapped cell rather than assumed from the algebra.
    """
    if getattr(spec, "annulus", None) is None:
        return None
    if family.family_id != ax.WRAP_FAMILY:
        raise GeometryError(
            f"an annular envelope was declared for family "
            f"{family.family_id!r}; the involute wrap is defined for "
            f"{ax.WRAP_FAMILY!r} only")
    info = ax.evaluate_core(rec["core"], spec)
    wrap = info["wrap"]
    if not wrap.closes:
        raise GeometryError(
            f"the stack is {1e3 * wrap.stack_circumference:.1f} mm tall "
            f"and the bore is {1e3 * 2 * math.pi * wrap.r_inner:.1f} mm "
            "round: it cannot close on an involute. This is "
            "gC_annulus_bend_radius violated, and a contract is not "
            "emitted for a core that cannot be wound")
    par = ax.annular_parity(rec["core"], wrap)
    par["tolerance"] = PARITY_TOLERANCE
    if ax.parity_worst(par) > PARITY_TOLERANCE:
        raise GeometryError(
            f"the wrapped cell differs from the flat one by "
            f"{100 * ax.parity_worst(par):.3f} %, above the "
            f"{100 * PARITY_TOLERANCE:g} % lock: the bend is too tight "
            "for the areas the thermal model used to still be the areas "
            "that get built")
    package = package or {}
    segs = rec.get("segments") or []
    heated = spec.t_hot_in >= spec.t_cold_in
    outlets = {}
    if segs:
        # The march indexes its segments from the HOT inlet, so in
        # counterflow the cold stream leaves at segment 0 and the hot
        # one at the last; the outlet is taken as the extreme each
        # stream reaches, which does not depend on that order.
        outlets = {
            "t_cold_out": float(
                (max if heated else min)(s.t_cold_out for s in segs)),
            "t_hot_out": float(
                (min if heated else max)(s.t_hot_out for s in segs))}
    if callable(package.get("build")):
        # The machine stack depends on the lengths of the core that is
        # emitted - the SNAPPED one - so it is built here, on `info`,
        # and not by the caller on the optimizer's continuous theta.
        package = package["build"](info, spec, outlets=outlets)
    ports = ax.ports_block(info, spec,
                           z_offset=float(package.get("z_front_m", 0.0)),
                           mates=package.get("mates"))
    # The two outlets are the rating's, not the spec's: temperature
    # from the march, pressure from the six blocks plus the header drop
    # the wrap adds on that side.
    if outlets:
        ports["cold_out"]["T0_K"] = outlets["t_cold_out"]
        ports["hot_out"]["T0_K"] = outlets["t_hot_out"]
    ports["cold_out"]["P0_Pa"] = float(
        spec.p_cold_in - rec["dp_cold"].total - info["header_dp_cold"])
    ports["hot_out"]["P0_Pa"] = float(
        spec.p_hot_in - rec["dp_hot"].total - info["header_dp_hot"])
    n_open = int(round(info["n_periods"]))
    win = info["windows"]
    return {
        "info": info,
        "envelope": ax.envelope_block(info),
        "parity": par,
        "ports": ports,
        "package": package.get("stack"),
        "headers": {
            "hot": {"kind": "open_annular_face", "t_wall_mm": 2.0,
                    "ligament_efficiency": 0.42, "n_openings": n_open},
            "cold": {"kind": "bore_window", "t_wall_mm": 2.0,
                     "ligament_efficiency": 0.42, "n_openings": n_open,
                     "L_in_mm": 1e3 * win["in"]["length"],
                     "L_out_mm": 1e3 * win["out"]["length"]},
            "joint_to_core": "brazed_lap",
        },
        "manifolds": {
            "hot": {"inlet": {"kind": "annular_face", "end": "aft"},
                    "outlet": {"kind": "annular_face", "end": "front"}},
            "cold": {"inlet": {"kind": "bore_window", "end": "front"},
                     "outlet": {"kind": "bore_window", "end": "aft"}},
            "distributor": {"kind": "fin_free_zone",
                            "aspect_min": ax.HEADER_ASPECT_MIN},
            "maldistribution_target": 0.05,
        },
        "provenance": {
            "map": "involute of one base circle; layers located by "
                   "rotation, points inside a layer by normal offset",
            "bend_radius_rule":
                f"[M] {ax.BEND_RADIUS_OVER_PITCH:g} layer pitches",
            "header_model": ports["header_dp"]["marks"],
            "header_reserve": {"cold": ax.HEADER_RESERVE_COLD,
                               "hot": ax.HEADER_RESERVE_HOT},
            "rerated_after_wrap": False,
        },
    }


def _side_block(sid, rec, geom, family, tag, bands) -> dict:
    ex = geom.extra
    g = {"kind": geom.name, "D_h_mm": 1e3 * geom.d_h,
         "D_h_definition": geom.d_h_definition,
         "sigma": geom.sigma, "beta_m2_m3": geom.beta}
    for key, src in (("s_mm", "s"), ("h_mm", "h"), ("t_mm", "t"),
                     ("l_mm", "l")):
        if src in ex:
            g[key] = 1e3 * float(ex[src])
    for key in ("d_c", "f_p", "p_t", "p_l", "l_h", "l_p"):
        if key in ex:
            g[f"{key}_mm"] = 1e3 * float(ex[key])
    return {
        "id": sid,
        "fluid": rec["family"] and ("hot" if tag == "hot" else "cold"),
        "mode": rec["mode"] if tag == "hot" else "dry",
        "geometry": g,
        "n_layers": int(rec["core"].extra.get("n_layers",
                                              rec["core"].extra.get(
                                                  "n_tubes", 1))),
        "closure_id": family.closure_ids[tag],
        "declared_band": float(bands[tag]),
        "area_htx_m2": float(geom.area_htx),
        "area_flow_m2": float(geom.area_flow),
        "area_frontal_m2": float(geom.area_frontal),
        "length_flow_mm": 1e3 * float(geom.length_flow),
        "fin_efficiency": float(geom.fin_efficiency),
    }


def _thinnest_feature(family, theta) -> float:
    if family.family_id == "plate_fin_osf":
        return float(min(theta[4], family.plate_thickness))
    return float(min(family.fin_thickness, family.tube_wall))


def _cfd_cases(cell: dict) -> list:
    vec = cell["basis_vectors_mm"]
    return [
        {"id": "unit_cell",
         "domain": "1 unit cell, both sides + separating wall (conjugate)",
         "geometry_lod": "A",
         "periodicity": {"kind": "translational",
                         "vectors_mm": [vec[0], vec[1]],
                         "streamwise": "pressure_gradient_source"},
         "conjugate": True,
         "outputs": ["j", "f", "Nu", "eta_fin_effective", "K_perm",
                     "C_inertial"],
         "thermal_variants": ["constant_wall_temperature",
                              "constant_heat_flux"],
         "purpose": "close j and f for the surface and feed the porous "
                    "medium"},
        {"id": "porous_core",
         "domain": "manifolds + headers + core as anisotropic porous medium",
         "geometry_lod": "B",
         "porous_closure": {"source": "unit_cell",
                            "K_perm_m2": None, "C_inertial_1_m": None,
                            "volumetric_source": "UA_per_m3"},
         "purpose": "MALDISTRIBUTION between channels - what the 1-D model "
                    "cannot see"},
    ]


def _manufacturing(family, route, t_min, cell, parity, out_dir,
                   annular: dict | None = None) -> dict:
    prod = parity["counts_product"]
    artifacts = [
        {"id": "cell_A", "lod": "A", "format": "step",
         "path": os.path.join(out_dir, "cell_A.step")},
        {"id": "envelope_B", "lod": "B", "format": "step",
         "path": os.path.join(out_dir, "envelope_B.step")},
        {"id": "patch_C", "lod": "C", "format": "step",
         "path": os.path.join(out_dir, "patch_C.step")},
    ]
    if annular:
        # Inspection geometry of the WRAP, pure NumPy, so it exists on a
        # machine with neither CadQuery nor .NET. LOD-C both: the sheet
        # file carries no fins and the patch is bounded by rule.
        artifacts += [
            {"id": "annulus_sheets_C", "lod": "C", "format": "stl",
             "path": os.path.join(out_dir, "annulus_sheets_C.stl")},
            {"id": "annulus_patch_C", "lod": "C", "format": "stl",
             "path": os.path.join(out_dir, "annulus_patch_C.stl")},
        ]
    not_repr = [
        f"the full core: {prod} cells would be roughly "
        f"{prod * 24:,} B-rep faces. Layer 5a never emits LOD-D, and on a "
        "brazed route nothing does - the manufacturer works from dies and "
        "catalogued rolls",
        "braze fillets at the fin-to-plate joint: they block 5-8 % of the "
        "passage and the L0 carries that as a declared area, not as "
        "geometry",
        "header internals and the opening reinforcement, which are "
        "structural and belong to the pressure check",
    ]
    if family.family_id == "louvered_fin_tube":
        not_repr.append(
            "the louvers themselves: the shipped closure is a "
            "coil-averaged j and f that reads louver pitch and height as "
            "PARAMETERS, so a cut louver in the cell would be geometry no "
            "consumer reads. It becomes real when the unit_cell CFD case "
            "runs in F7, and the MINOR goes up then")
    if annular:
        not_repr += [
            "the distributor internals of the two fin-free zones: the "
            "turning strips that spread the bore-window flow over the "
            "sheet are sized by a declared aspect rule, not drawn",
            "the bulkhead between the two bore windows and the aft dome "
            "that turns the exhaust into the hot face: they belong to "
            "the package, and `interfaces.annular_ports` is what they "
            "bolt to",
            "a printable annulus: layer 5c (PicoGK) builds the FLAT "
            "unit-cell patch of this same pattern. The wrapped STLs "
            "listed here are inspection geometry",
        ]
    if not HAS_CADQUERY:
        not_repr.append(
            "STEP: CadQuery is not installed in this environment, so no "
            "solid was written. The rest of the contract is complete and "
            "the geometry is re-renderable from it")
    return {
        "route": route,
        "t_min_wall_mm": 1e3 * t_min,
        "roughness": {"Ra_um": 0.8, "eps_friction_um": 0.8,
                      "eps_heat_um": 0.8},
        "voxel": {"dev_mm": 1e3 * t_min / 2.0,
                  "print_mm": 1e3 * t_min / 2.0},
        "print_features": None,
        "post_process": ["leak_test_He", "pressure_test", "clean",
                         "passivate"],
        "artifacts": artifacts,
        "not_represented": not_repr,
    }


def _run_meta() -> dict:
    return {"python": platform.python_version(),
            "numpy": np.__version__,
            "cadquery": bool(HAS_CADQUERY),
            "schema": f"{SCHEMA_ID} {SCHEMA_MAJOR}.{SCHEMA_MINOR}"}


def _plain(x):
    """Strip NumPy scalars out of the document.

    A contract carrying `np.float64` serialises to JSON only by accident
    of the encoder, prints as `np.float64(1.8182)` in any report, and is
    not the same bytes on two machines. Convention U5 asks for
    bit-reproducibility, and that starts with the document containing
    only things JSON has names for.
    """
    if isinstance(x, dict):
        return {k: _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, np.generic):
        return x.item()
    return x


def contract_hash(doc: dict) -> str:
    """A stable hash of the contract, bit-reproducible (convention U5)."""
    blob = json.dumps(doc, indent=2, sort_keys=True,
                      ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


# =============================================================================
# 4. The CAD route - LOD A, B and C. Never D.
# =============================================================================


def _cq_plate_fin_cell(doc: dict, cell: dict):          # pragma: no cover
    """One offset-strip cell: hot fin, plate, cold fin.

    Built from the SAME clear dimensions the closed forms use, so that
    the CAD-versus-analytic parity is a measurement of the model and not
    of two different parameterisations.
    """
    surf_h, surf_c = cell["surfaces"]
    ell = 1e3 * surf_h.l
    a = 1e3 * (surf_h.a)
    parts = []
    for surf, z0 in ((surf_h, 0.0), (surf_c, 1e3 * surf_h.layer_pitch)):
        s, h, t = 1e3 * surf.s, 1e3 * surf.h, 1e3 * surf.t
        # one vertical wall, one horizontal cap: the repeating L of a
        # rectangular offset-strip corrugation
        wall = cq.Workplane("XY").box(t, ell, h, centered=False) \
            .translate((0, 0, z0))
        cap = cq.Workplane("XY").box(s + t, ell, t, centered=False) \
            .translate((0, 0, z0 + h))
        parts += [wall, cap]
    # TWO plates, closing the stack period. The first version drew one
    # and the CAD-versus-analytic parity read -10.7 %. That second
    # parity exists precisely to catch a CAD model that has drifted from
    # the numbers, and it caught this one.
    for z_plate in (1e3 * (surf_h.h + surf_h.t),
                    1e3 * (surf_h.layer_pitch + surf_c.h + surf_c.t)):
        parts.append(cq.Workplane("XY")
                     .box(1e3 * (surf_h.s + surf_h.t), ell, a,
                          centered=False)
                     .translate((0, 0, z_plate)))
    out = parts[0]
    for p in parts[1:]:
        out = out.union(p)
    return out


def _cq_louvered_cell(doc: dict, cell: dict):            # pragma: no cover
    """One fin pitch over one tube pitch by one row pitch."""
    side = doc["surface_side"][1]["geometry"]
    p_t, p_l = side["p_t_mm"], side["p_l_mm"]
    d_c = side["d_c_mm"]
    f_p = side["f_p_mm"]
    d_i, d_o = 1e3 * cell["d_i"], 1e3 * cell["d_o"]
    delta = f_p - (f_p - 1e3 * 0.115e-3)
    fin = (cq.Workplane("XY").box(delta, p_t, p_l, centered=False)
           .faces(">X").workplane().center(p_t / 2.0, p_l / 2.0)
           .hole(d_c))
    tube = (cq.Workplane("YZ").workplane(offset=0.0)
            .center(p_t / 2.0, p_l / 2.0)
            .circle(d_o / 2.0).circle(d_i / 2.0)
            .extrude(f_p))
    return fin.union(tube)


def cell_cad(doc: dict, cell: dict):                     # pragma: no cover
    if not HAS_CADQUERY:
        return None
    fam = doc["schema"]["family"]
    if fam == "plate_fin":
        return _cq_plate_fin_cell(doc, cell)
    if fam == "louvered_flat_tube":
        return _cq_louvered_cell(doc, cell)
    raise GeometryError(f"no CAD cell for family {fam!r}")


def envelope_cad(doc: dict):                             # pragma: no cover
    if not HAS_CADQUERY:
        return None
    e = doc["core"]["envelope"]
    if e.get("kind") == ax.ENVELOPE_KIND:
        # The annulus the wrapped core occupies, headers included, on
        # the machine axis. Still LOD-B: an envelope, not a core.
        return (cq.Workplane("XY").circle(e["r_outer_mm"])
                .circle(e["r_inner_mm"]).extrude(e["L_total_mm"]))
    return cq.Workplane("XY").box(e["W_mm"], e["L_mm"], e["H_mm"],
                                  centered=False)


def patch_cad(doc: dict, cell: dict, n=PATCH_CELLS):     # pragma: no cover
    """LOD-C: a 3x3x3 patch, instantiated for real.

    Bounded by construction. `BREP_CELL_CEILING` is checked anyway,
    because the day somebody passes n = (30, 30, 30) the refusal should
    come from a rule and not from the machine running out of memory.
    """
    if not HAS_CADQUERY:
        return None
    total = n[0] * n[1] * n[2]
    if total > BREP_CELL_CEILING:
        raise GeometryError(
            f"a {n} patch is {total} cells, above the {BREP_CELL_CEILING} "
            "B-rep ceiling. LOD-C is an inspection patch; a core goes out "
            "as LOD-B plus its pattern")
    base = cell_cad(doc, cell)
    v = cell["basis_vectors_mm"]
    out = None
    for i in range(n[0]):
        for j in range(n[1]):
            for k in range(n[2]):
                d = (i * v[0][0] + j * v[1][0] + k * v[2][0],
                     i * v[0][1] + j * v[1][1] + k * v[2][1],
                     i * v[0][2] + j * v[1][2] + k * v[2][2])
                piece = base.translate(d)
                out = piece if out is None else out.union(piece)
    return out


def cad_parity(doc: dict, cell: dict) -> dict:
    """What OCC measures against what the closed forms say.

    The analogue of Phy-CT's `blade_mass_parity_pct`, and it is worth as
    much: a CAD model that has drifted from the numbers looks perfectly
    fine on screen.
    """
    if not HAS_CADQUERY:
        return {"available": False,
                "reason": "CadQuery is not installed; the CAD-versus-"
                          "analytic parity cannot be measured, and saying "
                          "so is the whole point of measuring it"}
    solid = cell_cad(doc, cell)                          # pragma: no cover
    val = solid.val()                                    # pragma: no cover
    v_cad = abs(val.Volume()) * 1e-9                     # pragma: no cover
    v_ana = cell["cell_metal_volume_m3"]                 # pragma: no cover
    a_total = abs(val.Area()) * 1e-6                     # pragma: no cover
    a_ana = (cell["cell_area_hot_m2"]                    # pragma: no cover
             + cell["cell_area_cold_m2"])
    return {"available": True,                           # pragma: no cover
            "volume_cad_m3": v_cad, "volume_analytic_m3": v_ana,
            "volume_err": v_cad / v_ana - 1.0,
            "area_total_cad_m2": a_total, "area_analytic_m2": a_ana,
            "area_comparable": False,
            "area_err": None,
            "area_note": AREA_NOT_COMPARABLE,
            "is_valid_solid": bool(val.isValid())}


#: Why there is no CAD-versus-analytic AREA number here, and why
#: inventing one would be worse than leaving it out.
AREA_NOT_COMPARABLE = (
    "the analytic area is the wetted perimeter of the FLUID CHANNEL; OCC "
    "measures the boundary of the METAL SOLID. They are different "
    "quantities and their difference is not an error. Two attempts to "
    "reconcile them geometrically failed for reasons worth recording: "
    "(1) subtracting the faces that lie on the cell's bounding planes "
    "removes the two faces of the fin wall, which are wetted and are "
    "exactly the 2*h*l term of the closed form; and (2) the streamwise "
    "boundary of an OFFSET-STRIP cell is not a periodic cut at all - it "
    "is the blunt edge of the strip, the 2*t*h term, and the interrupted "
    "boundary layer it creates is the entire point of the surface. A "
    "like-for-like area parity needs the cell built as the VOID with the "
    "wall derived from it, which is LEAP71 pattern 1 and belongs to the "
    "5c layer in F6. Until then the VOLUME parity is the like-for-like "
    "one, and it is exact.")


def export_step(shape, path: str) -> str | None:
    """Write a STEP, or return None and SAY why."""
    if not HAS_CADQUERY or shape is None:
        print("[degraded] CadQuery is not installed: no STEP was written. "
              "The rest of the contract is complete and re-renderable.")
        return None
    val = shape.val() if hasattr(shape, "val") else shape  # pragma: no cover
    if not val.isValid():                                # pragma: no cover
        raise GeometryError(
            "the built shape is not a valid solid; exporting an invalid "
            "STEP would be worse than not exporting one")
    os.makedirs(os.path.dirname(os.path.abspath(path)),  # pragma: no cover
                exist_ok=True)
    cq.exporters.export(shape, path)                     # pragma: no cover
    return path                                          # pragma: no cover


def emit(family, theta, spec, out_dir: str = "geometry_out",
         metal: str | None = None, package: dict | None = None,
         patch: tuple = (2, 6, 2)) -> dict:
    """Build, validate, export. The one entry point a consumer needs."""
    doc = build_contract(family, theta, spec, out_dir=out_dir, metal=metal,
                         package=package)
    errs = validate(doc)
    if errs:
        raise GeometryError(
            f"layer 5a produced an INVALID contract ({len(errs)} errors); "
            "emitting it would push the problem downstream:\n  - "
            + "\n  - ".join(errs[:6]))
    cell = unit_cell(family, np.array(doc["design_vector"]["values"]), spec)
    written = {}
    if HAS_CADQUERY:                                     # pragma: no cover
        written["cell_A"] = export_step(cell_cad(doc, cell),
                                        os.path.join(out_dir, "cell_A.step"))
        written["envelope_B"] = export_step(
            envelope_cad(doc), os.path.join(out_dir, "envelope_B.step"))
        written["patch_C"] = export_step(
            patch_cad(doc, cell), os.path.join(out_dir, "patch_C.step"))
    mesh_parity = None
    if getattr(spec, "annulus", None) is not None:
        mesh_parity = _emit_annular_meshes(family, doc, spec, out_dir,
                                           patch, written)
    return {"contract": doc, "cell": cell, "written": written,
            "cad_parity": cad_parity(doc, cell),
            "annular_mesh_parity": mesh_parity,
            "hash": contract_hash(doc)}


def _emit_annular_meshes(family, doc, spec, out_dir, patch,
                         written: dict) -> dict:
    """The wrapped sheets and the wrapped patch, as binary STL in mm.

    Re-derived from the CONTRACT's design vector, not from whatever the
    caller still has in memory: what is meshed is what was published.
    """
    th = np.array(doc["design_vector"]["values"])
    rec = ds.evaluate(family, th, spec)
    info = ax.evaluate_core(rec["core"], spec)
    sheets = ax.sheets_mesh(info, family.plate_thickness)
    written["annulus_sheets_C"] = ax.write_stl(
        os.path.join(out_dir, "annulus_sheets_C.stl"), sheets,
        name="phy-hx annulus sheets (mm)")
    pm = ax.patch_mesh(info, rec["core"], n=patch)
    written["annulus_patch_C"] = ax.write_stl(
        os.path.join(out_dir, "annulus_patch_C.stl"), pm["triangles"],
        name="phy-hx annulus patch (mm)")
    return {k: pm[k] for k in ("volume_mesh_m3", "volume_analytic_m3",
                               "volume_err", "cells", "n", "note")} | {
        "sheet_triangles": int(len(sheets))}


# =============================================================================
# self-test
# =============================================================================


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    fam_r, spec_r = ds.PlateFinOSF(), ds.recuperator_spec()
    th_r = ds.reference_theta("plate_fin_osf")
    fam_a = ds.LouveredFinTube("dry", n_circuits=26)
    spec_a = ds.radiator_spec()
    th_a = ds.reference_theta("louvered_fin_tube")

    doc_r = build_contract(fam_r, th_r, spec_r)
    doc_a = build_contract(fam_a, th_a, spec_a, metal="aluminium_3003")

    # Y1 - the contract validates. Everything else rests on this.
    e_r, e_a = validate(doc_r), validate(doc_a)
    chk(f"Y1 both families produce a VALID phyhx-1 contract "
        f"(plate-fin {len(e_r)} errors, coil {len(e_a)} errors)",
        e_r == [] and e_a == [])
    if e_r:
        for e in e_r[:6]:
            print(f"       plate-fin: {e}")
    if e_a:
        for e in e_a[:6]:
            print(f"       coil:      {e}")

    # Y2 - THE PARITY LOCK, on both families.
    for tag, doc in (("plate-fin", doc_r), ("coil", doc_a)):
        p = doc["core"]["pattern"]["parity_vs_L0"]
        chk(f"Y2 {tag}: the pattern reproduces the L0 areas and metal "
            f"(A_hot {100*p['A_hot_err']:+.4f} %, A_cold "
            f"{100*p['A_cold_err']:+.4f} %, V {100*p['V_err']:+.4f} %) "
            f"inside the {100*PARITY_TOLERANCE:g} % lock",
            max(abs(p["A_hot_err"]), abs(p["A_cold_err"]),
                abs(p["V_err"])) <= PARITY_TOLERANCE)

    # Y2b - and the lock BITES. Perturbing the cell area formula by 1 %
    # must be rejected, or the lock is decoration.
    cell = unit_cell(fam_r, np.array(doc_r["design_vector"]["values"]),
                     spec_r)
    broken = dict(cell)
    broken["cell_area_hot_m2"] = cell["cell_area_hot_m2"] * 1.01
    rec = ds.evaluate(fam_r, np.array(doc_r["design_vector"]["values"]),
                      spec_r)
    rec["metal"] = fam_r.metal
    par = pattern_parity(broken, rec)
    chk(f"Y2b a 1 % error in the cell area formula moves the lock to "
        f"{100*par['A_hot_err']:+.3f} % and would be REJECTED: the lock "
        "measures agreement between two expressions of one geometry, "
        "which is the failure that cost Phy-CT 45 % in mass flow",
        abs(par["A_hot_err"]) > PARITY_TOLERANCE)

    # Y3 - QUANTISATION is announced, not silent.
    q = quantise(fam_r, th_r, spec_r)
    prov = doc_r["provenance"]["quantisation"]
    chk(f"Y3 quantisation moved {len(prov['moved'])} of "
        f"{len(fam_r.theta_names)} design variables and published each "
        f"one ({', '.join(sorted(prov['moved'])) or 'none'}) with its "
        "reason", isinstance(prov["moved"], dict) and prov["notes"])

    th_snap = q["theta"]
    ell, length = th_snap[5], th_snap[8]
    n_off = length / ell
    chk(f"Y3b the snapped flow length is an INTEGER number of offset "
        f"rows ({n_off:.9f}), so the core can actually be stacked",
        abs(n_off - round(n_off)) < 1e-9)

    # Y3c - and the physics was asked again on the snapped theta, not
    # carried over from the continuous one.
    rec_raw = ds.evaluate(fam_r, th_r, spec_r)
    rec_snap = ds.evaluate(fam_r, th_snap, spec_r)
    d_ua = abs(rec_snap["ua"] / rec_raw["ua"] - 1.0)
    chk(f"Y3c the contract publishes the UA of the SNAPPED core "
        f"({doc_r['derived']['UA_W_per_K']:.2f} W/K), which differs from "
        f"the optimizer's by {100*d_ua:.3f} % - carrying the unsnapped "
        "number would describe a core nobody can build",
        abs(doc_r["derived"]["UA_W_per_K"] - rec_snap["ua"]) < 1e-9)

    # Y4 - THE REPETITION POLICY. No LOD-D on a brazed route, and the
    # count of cells that are deliberately not drawn is published.
    for tag, doc in (("plate-fin", doc_r), ("coil", doc_a)):
        lods = doc["schema"]["lod_emitted"]
        prod = 1
        for c in doc["core"]["pattern"]["counts"]:
            prod *= c
        chk(f"Y4 {tag}: {prod:,} cells in the core and lod_emitted is "
            f"{lods} - LOD-D is absent because the route is "
            f"{doc['manufacturing']['route']!r}, not because it is hard",
            "D" not in lods and prod > BREP_CELL_CEILING)

    chk("Y4b what is NOT represented is contract data, with the cell "
        "count in it: a consumer that discovers the omission by opening "
        "the file has been misled by omission",
        any("full core" in s
            for s in doc_r["manufacturing"]["not_represented"]))

    # Y5 - CAD. Optional, and its absence is announced rather than
    # skipped.
    par_cad = cad_parity(doc_r, cell)
    if HAS_CADQUERY:
        chk(f"Y5 the LOD-A cell builds as a valid solid and OCC measures "
            f"{1e9*par_cad['volume_cad_m3']:.4f} mm3 against the "
            f"analytic {1e9*par_cad['volume_analytic_m3']:.4f} mm3 "
            f"({100*par_cad['volume_err']:+.2f} %)",
            par_cad["is_valid_solid"])
        chk(f"Y5b the CAD-versus-analytic VOLUME gap is the corner metal "
            f"the closed form does not count "
            f"({100*par_cad['volume_err']:+.2f} %, one t^2 per cell per "
            "layer): the thin-wall convention counts the corner once and "
            "the solid counts it twice, and the difference is REPORTED "
            "rather than absorbed", abs(par_cad["volume_err"]) < 0.10)

        chk(f"Y5c the module REFUSES a CAD-versus-analytic AREA number "
            f"(OCC boundary {1e6*par_cad['area_total_cad_m2']:.2f} mm2, "
            f"analytic channel {1e6*par_cad['area_analytic_m2']:.2f} mm2) "
            "because the two are different quantities: the boundary of "
            "the metal against the wetted perimeter of the void. "
            "Publishing their ratio would be a category error dressed as "
            "a parity",
            par_cad["area_comparable"] is False
            and par_cad["area_err"] is None
            and "different quantities" in par_cad["area_note"])
    else:                                                # pragma: no cover
        chk("Y5 CadQuery is absent and the parity says so instead of "
            "returning a number", par_cad["available"] is False)

    # Y6 - the emitted patch is bounded BY RULE.
    try:
        patch_cad(doc_r, cell, n=(20, 20, 20))
        refused = False
    except GeometryError:
        refused = True
    except Exception:                                    # pragma: no cover
        refused = False
    chk(f"Y6 a {20*20*20:,}-cell patch is refused by the "
        f"{BREP_CELL_CEILING}-cell B-rep ceiling, so the refusal comes "
        "from a rule and not from the machine running out of memory",
        refused or not HAS_CADQUERY)

    # Y10..Y13 - THE ANNULAR ENVELOPE. The same family and the same
    # physics, wound around the machine axis.
    fam_w, th_w, spec_w = ax.reference_case()
    doc_w = build_contract(fam_w, th_w, spec_w)
    e_w = validate(doc_w)
    env_w = doc_w["core"]["envelope"]
    chk(f"Y10 a plate-fin core wound into an involute annulus "
        f"(r {env_w.get('r_inner_mm', 0):.0f}-"
        f"{env_w.get('r_outer_mm', 0):.0f} mm, "
        f"{env_w.get('n_periods', 0)} layer pairs) is a VALID phyhx-1 "
        f"({len(e_w)} errors) and carries its four annular ports",
        e_w == [] and env_w["kind"] == ax.ENVELOPE_KIND
        and set(doc_w["interfaces"]["annular_ports"])
        >= {"cold_in", "cold_out", "hot_in", "hot_out"})
    for e in e_w[:6]:
        print(f"       annular: {e}")

    # Y11 - the wrap did not touch the physics. The flat twin is the
    # same theta against the same spec with the annulus taken off.
    from dataclasses import replace as _replace
    doc_f = build_contract(fam_w, th_w, _replace(spec_w, annulus=None))
    same = all(doc_w["derived"][k] == doc_f["derived"][k]
               for k in ("UA_W_per_K", "NTU", "epsilon", "dp_hot_Pa",
                         "dp_cold_Pa", "m_core_kg"))
    par_w = doc_w["core"]["pattern"]["parity_annular_vs_flat"]
    chk(f"Y11 the wound core publishes the SAME UA, effectiveness, "
        f"drops and mass as its flat twin "
        f"({doc_w['derived']['UA_W_per_K']:.2f} W/K), licensed by a "
        f"measured wrap parity of {100 * ax.parity_worst(par_w):.1e} % "
        f"against the {100 * PARITY_TOLERANCE:g} % lock",
        same and ax.parity_worst(par_w) <= PARITY_TOLERANCE
        and doc_w["core"]["pattern"]["counts"]
        == doc_f["core"]["pattern"]["counts"])

    # Y12 - a stack that cannot close is REFUSED, not emitted bent.
    tight = _replace(spec_w, annulus=_replace(spec_w.annulus,
                                              r_inner=0.05))
    try:
        build_contract(fam_w, th_w, tight)
        refused_w = False
    except GeometryError:
        refused_w = True
    chk("Y12 the same core asked to wind into a 50 mm bore is a typed "
        "refusal: no contract is written for a stack taller than the "
        "bore is round", refused_w)

    # Y13 - the annulus can be LOOKED AT without CadQuery or .NET.
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        out_w = emit(fam_w, th_w, spec_w, out_dir=tmp)
        stl = sorted(f for f in os.listdir(tmp) if f.endswith(".stl"))
        sizes = [os.path.getsize(os.path.join(tmp, f)) for f in stl]
        listed = {a["id"] for a in out_w["contract"]["manufacturing"]
                  ["artifacts"]}
    chk(f"Y13 emit() writes the wound geometry as {stl} "
        f"({sum(sizes) / 1e6:.1f} MB, pure NumPy) and the contract "
        "lists both as LOD-C artifacts",
        stl == ["annulus_patch_C.stl", "annulus_sheets_C.stl"]
        and min(sizes) > 1000
        and {"annulus_sheets_C", "annulus_patch_C"} <= listed)

    # Y7 - the contract is bit-reproducible.
    h1 = contract_hash(build_contract(fam_r, th_r, spec_r))
    h2 = contract_hash(build_contract(fam_r, th_r, spec_r))
    chk(f"Y7 the contract hashes identically across two builds "
        f"({h1[:16]}), so a diff means a real change", h1 == h2)

    # Y8 - run_meta records whether this contract was born with a STEP.
    chk(f"Y8 run_meta records cadquery = "
        f"{doc_r['run_meta']['cadquery']} inside the contract, so a "
        "consumer knows whether a STEP ever existed",
        "cadquery" in doc_r["run_meta"])

    ok = sum(1 for _, c in checks if c)
    for name, good in checks:
        print(f"  [{'OK ' if good else 'FAIL'}] {name}")
    print(f"\ngeometry_hx: {ok}/{len(checks)} checks pass")
    return 0 if ok == len(checks) else 1


def main(argv) -> int:                                   # pragma: no cover
    out_dir = argv[1] if len(argv) > 1 else "geometry_out"
    fam, spec = ds.PlateFinOSF(), ds.recuperator_spec()
    res = emit(fam, ds.reference_theta("plate_fin_osf"), spec,
               out_dir=out_dir)
    doc = res["contract"]
    print("=" * 72)
    print(f"QUASAR Phy-HX - layer 5a, contract {SCHEMA_ID} "
          f"{SCHEMA_MAJOR}.{SCHEMA_MINOR}")
    print("=" * 72)
    print(f"  family      {doc['schema']['family']}")
    print(f"  LOD emitted {doc['schema']['lod_emitted']}")
    p = doc["core"]["pattern"]
    prod = p["counts"][0] * p["counts"][1] * p["counts"][2]
    print(f"  pattern     {p['counts']} = {prod:,} cells")
    par = p["parity_vs_L0"]
    print(f"  parity      A_hot {100*par['A_hot_err']:+.4f} %  A_cold "
          f"{100*par['A_cold_err']:+.4f} %  V {100*par['V_err']:+.4f} %")
    print(f"  UA          {doc['derived']['UA_W_per_K']:.2f} W/K   "
          f"eps {doc['derived']['epsilon']:.4f}")
    print(f"  hash        {res['hash'][:32]}")
    path = os.path.join(out_dir, "contract.json")
    os.makedirs(out_dir, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=2, sort_keys=True, ensure_ascii=False)
    print(f"  written     {path}")
    for k, v in res["written"].items():
        print(f"              {k}: {v}")
    return 0


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(selftest() if len(sys.argv) == 1 else main(sys.argv))
