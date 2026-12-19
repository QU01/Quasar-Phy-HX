#!/usr/bin/env python3
"""QUASAR Phy-HX - package_hx.py: the machine the annulus goes around.

`annular_hx` winds a recuperator into an annulus. This module answers
the question that comes immediately after: an annulus around WHAT, and
where along the shaft. It reads the three sibling contracts as they are
published - it does not import a line of their code and it does not
write to them - and it produces one document, `phyhx-package-1`, that
places the four components in a single machine frame and says, margin
by margin, whether they fit.

The arrangement is the wrap-around one (Capstone C30 and its kin):

    compressor | turbine | combustor ........ | exhaust cap
               |         '-- annular, around the exhaust duct
    '--------- recuperator, around all of it ---------'

    cold:  compressor -> front bore window -> core (aft) -> aft bore
           window -> combustor dome -> liner (forward) -> collector ->
           nozzle ring -> wheel
    hot:   wheel -> exhaust duct through the middle of the combustor ->
           exhaust cap (one 180 degree turn) -> core (forward) -> out

Three things are worth saying before the code.

1. **The bore is the combustor's, not a guess.** Phy-CB publishes a
   `packaging` block (`quasar-wrap-1`) with the outer radius of its
   casing flange; the recuperator bore is that radius plus a declared
   clearance. Nothing in this file invents a combustor radius, and a
   combustor file without the block is refused rather than measured
   optimistically off a profile.

2. **Alignment is one equation.** The recuperator's aft bore window
   (cold out) is centred on the combustor's air window. Everything else
   in the axial stack follows from the turbine contract's own datum.

3. **What is checked is geometry.** Radial fits, axial overlap and the
   continuity of the ports' mass flow and temperature. No pressure drop
   is computed here for the ducts between components: the front duct,
   the collector and the exhaust cap are sized by an area rule with an
   [M] mark and their losses are listed as NOT RESOLVED.

Frame. `z` is the machine axis, `+z` points aft. `z = 0` is the turbine
disc face when a turbine contract is given (Phy-CT's own datum), else
the combustor's gas exit plane, else the exchanger's front face.

Usage:
    python package_hx.py            # self-test
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
for extra in (str(ROOT), str(ROOT / "validation")):
    if extra not in sys.path:
        sys.path.insert(0, extra)

import annular_hx as ax                                     # noqa: E402
from interfaces_hx import PhyHXError                        # noqa: E402

SCHEMA_PACKAGE = "phyhx-package-1"

#: The block Phy-CB writes for a wrap-around installation.
SCHEMA_WRAP = "quasar-wrap-1"

#: Phy-CT's radial turbine contract.
SCHEMA_TURBINE = "phyct-radial-1"

#: Vaneless-diffuser exit over impeller tip radius. [M] Phy-CC sizes its
#: diffuser with this ratio but does not publish the exit radius in
#: `impeller.json`; it is repeated here WITH that caveat, and the day
#: Phy-CC publishes it this constant goes away.
R3_RATIO = 1.15

#: Axial gap between the compressor and turbine back faces, in turbine
#: tip radii. [M] It holds the bearing and the heat shield; neither
#: sibling publishes it and no rotordynamics is done here.
BACK_TO_BACK_GAP = 0.60

#: Flow area of a turning passage over the area it feeds. [M] The same
#: 10 % the combustor's own dome turn uses.
TURN_AREA_RATIO = 1.10

#: Exhaust duct wall plus the air gap to the liner around it, metres.
#: [M] Sheet metal and a radiation gap; no thermal model behind it.
EXHAUST_DUCT_WALL = 1.5e-3
EXHAUST_DUCT_GAP = 3.0e-3

#: A port-to-port mismatch above this is reported as a WARNING. It is a
#: notice, not a gate: the siblings are run by hand and one iteration
#: out of step is normal.
CONTINUITY_NOTICE = 0.05


class PackageError(PhyHXError):
    """A sibling document that cannot be placed in the package."""


# =============================================================================
# 1. The three readers
# =============================================================================


def _load(src) -> dict:
    if isinstance(src, dict):
        return src
    try:
        return json.loads(Path(src).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise PackageError(f"cannot read {src!r}: {exc}") from None


def _need(obj, key, where):
    if not isinstance(obj, dict) or obj.get(key) is None:
        raise PackageError(f"{where} has no {key!r}")
    return obj[key]


def read_combustor(src) -> dict:
    """Phy-CB `combustor.json` -> the numbers the wrap needs, in SI.

    Only the `packaging` block is read. A file without it was not
    designed for a wrap-around installation - its exit contracts to a
    hub and its air comes in along the casing - and bolting a
    recuperator around it would connect ports that do not exist.
    """
    doc = _load(src)
    pk = doc.get("packaging")
    if not isinstance(pk, dict) or pk.get("schema") != SCHEMA_WRAP:
        raise PackageError(
            "the combustor file carries no `packaging` block of schema "
            f"{SCHEMA_WRAP!r}. Generate it in Phy-CB with --wrap-turbine "
            "(or --wrap-r-inner): that is what makes the combustor "
            "exit a straight annulus and opens the air window over the "
            "dome. A combustor that was not designed for the wrap is "
            "not wrapped")
    rad = _need(pk, "radii_mm", "packaging")
    axl = _need(pk, "axial_mm", "packaging")
    ports = _need(pk, "ports", "packaging")
    air, gas = _need(ports, "air_in", "packaging.ports"), \
        _need(ports, "gas_out", "packaging.ports")
    mm = 1.0e-3
    out = {
        "r_liner_inner": mm * _need(rad, "liner_inner", "radii_mm"),
        "r_liner_outer": mm * _need(rad, "liner_outer", "radii_mm"),
        "r_casing_outer": mm * _need(rad, "casing_outer", "radii_mm"),
        "r_flange_outer": mm * _need(rad, "flange_outer", "radii_mm"),
        "z_dome": mm * _need(axl, "z_dome", "axial_mm"),
        "z_aft": mm * _need(axl, "z_aft", "axial_mm"),
        "collector_depth": mm * float(axl.get("collector_depth", 0.0)),
        "air_z0": mm * _need(air, "z0_mm", "ports.air_in"),
        "air_z1": mm * _need(air, "z1_mm", "ports.air_in"),
        "air_T0": air.get("T0_K"), "air_P0": air.get("P0_Pa"),
        "air_mdot": air.get("mdot_kg_s"),
        "gas_T0": gas.get("T0_K"), "gas_P0": gas.get("P0_Pa"),
        "gas_mdot": gas.get("mdot_kg_s"),
        "feasible": doc.get("record", {}).get("feasible")
        if isinstance(doc.get("record"), dict) else None,
        "source": str(src) if not isinstance(src, dict) else "<dict>",
    }
    if not (0.0 < out["r_liner_inner"] < out["r_liner_outer"]
            <= out["r_casing_outer"] <= out["r_flange_outer"]):
        raise PackageError(
            "the combustor radii are not ordered liner_inner < "
            "liner_outer <= casing_outer <= flange_outer")
    if not out["z_dome"] <= out["air_z0"] < out["air_z1"] <= out["z_aft"] \
            * (1 + 1e-9):
        raise PackageError(
            "the combustor air window is not between the dome and the "
            "aft end of the casing")
    return out


def read_turbine(src) -> dict:
    """Phy-CT `contract.json` (radial) -> SI. Its volute is NOT used.

    In a wrap-around machine the annular combustor discharges straight
    into the nozzle ring through a collector; there is no scroll. The
    contract still describes one, so `max_radius` here is the nozzle
    leading edge and not `assembly.max_radius_mm`.
    """
    doc = _load(src)
    sch = doc.get("schema")
    sid = sch.get("id") if isinstance(sch, dict) else sch
    if sid != SCHEMA_TURBINE:
        raise PackageError(
            f"the turbine file is {sid!r}, not {SCHEMA_TURBINE!r}: the "
            "wrap-around package is written around a RADIAL turbine "
            "whose exhaust leaves on the axis")
    der = _need(doc, "derived", "turbine")
    mm = 1.0e-3
    r4 = mm * _need(der, "r4_mm", "derived")
    noz = doc.get("nozzle_ring") or {}
    if noz.get("present"):
        r_le = r4 * float(_need(noz, "r_LE_over_r2", "nozzle_ring"))
        b3 = mm * float(_need(noz, "height_mm", "nozzle_ring"))
    else:
        r_le, b3 = r4, mm * _need(der, "b4_mm", "derived")
    dif = doc.get("diffuser") or {}
    lz = mm * _need(der, "Lz_mm", "derived")
    req = (doc.get("interfaces") or {}).get("requires") or {}
    prov = (doc.get("interfaces") or {}).get("provides") or {}
    return {
        "r4": r4, "b4": mm * _need(der, "b4_mm", "derived"),
        "r5s": mm * _need(der, "r5s_mm", "derived"),
        "r5h": mm * _need(der, "r5h_mm", "derived"), "Lz": lz,
        "r_nozzle_le": r_le, "b3": b3,
        "nozzle_present": bool(noz.get("present")),
        "diffuser_length": mm * float(dif.get("length_mm", 0.0)),
        "r_diffuser_out": mm * float(dif.get("r_out_mm",
                                             1e3 * mm * der["r5s_mm"])),
        "T0_in": req.get("T0_in_K"), "P0_in": req.get("p0_in_Pa"),
        "mdot": req.get("massflow_kg_s"),
        "T_out": prov.get("T0_out_K"), "rpm": prov.get("RPM"),
        "feasible": der.get("feasible"),
        "source": str(src) if not isinstance(src, dict) else "<dict>",
    }


def read_compressor(src) -> dict:
    """Phy-CC `geometry/impeller.json` -> SI. Impeller only: the
    diffuser exit radius is `R3_RATIO` times the tip, declared [M]."""
    doc = _load(src)
    dv = _need(doc, "design_vector", "compressor")
    der = _need(doc, "derived", "compressor")
    mer = doc.get("meridional") or {}
    perf = doc.get("performance") or {}
    mm = 1.0e-3
    r2 = mm * float(_need(dv, "R2", "design_vector"))
    return {
        "r2": r2, "b2": mm * float(_need(der, "b2_mm", "derived")),
        "r1_tip": mm * float(der.get("R1_tip_mm", 0.6e3 * r2)),
        "r3": R3_RATIO * r2,
        "axial_length": mm * float(mer.get("axial_length_mm",
                                           0.9e3 * r2)),
        "pr": perf.get("PR_tt_stage"),
        "source": str(src) if not isinstance(src, dict) else "<dict>",
    }


def bore_radius(combustor: dict) -> float:
    """The smallest recuperator bore this combustor slides into."""
    return combustor["r_flange_outer"] + ax.BORE_CLEARANCE


# =============================================================================
# 2. The stack
# =============================================================================


def _fit(name, value, limit, kind, mark="[S]", note=""):
    """One margin. `kind` is 'min' (value must reach the limit) or
    'max' (value must stay under it); the margin is positive when it
    fits, in the units of the value."""
    margin = value - limit if kind == "min" else limit - value
    return {"name": name, "value_mm": 1e3 * value, "limit_mm": 1e3 * limit,
            "margin_mm": 1e3 * margin, "kind": kind,
            "ok": bool(margin >= -1e-9), "mark": mark, "note": note}


def stack(info: dict, spec, combustor: dict | None = None,
          turbine: dict | None = None,
          compressor: dict | None = None,
          outlets: dict | None = None) -> dict:
    """Place everything in one frame and measure the fits.

    `outlets` carries the RATED outlet temperatures of the exchanger
    (`t_cold_out`, `t_hot_out`, in K) when the caller has them; with them
    the continuity list also compares the air the recuperator delivers
    against the air the combustor was designed for.

    Returns the `phyhx-package-1` document plus two private keys the
    geometry layer consumes: `z_front_m` (where the exchanger's front
    face lands in the machine frame) and `mates` (what each of its four
    ports bolts to).
    """
    wrap, win = info["wrap"], info["windows"]
    l_tot = info["length_total"]
    cb, ct, cc = combustor, turbine, compressor
    fits, notes, parts = [], [], []

    # --- axial datum ------------------------------------------------------
    if ct is not None:
        datum = "turbine disc face (Phy-CT z = 0)"
        depth = max(cb["collector_depth"] if cb else 0.0, ct["b3"])
        z_cb0 = depth
    elif cb is not None:
        datum = "combustor gas exit plane (Phy-CB z = 0)"
        z_cb0 = 0.0
    else:
        datum = "exchanger front face"
        z_cb0 = 0.0

    # --- the exchanger: aft window centred on the combustor air window ---
    if cb is not None:
        z_air = z_cb0 + 0.5 * (cb["air_z0"] + cb["air_z1"])
        z_front = z_air - (l_tot - 0.5 * win["out"]["length"])
    else:
        z_front = 0.0
    z_aft = z_front + l_tot
    parts.append({"id": "recuperator", "source": "Phy-HX",
                  "z0_mm": 1e3 * z_front, "z1_mm": 1e3 * z_aft,
                  "r_in_mm": 1e3 * wrap.r_inner,
                  "r_out_mm": 1e3 * wrap.r_outer,
                  "zones_mm": {
                      "cold_in_window": [1e3 * z_front, 1e3 * (
                          z_front + win["in"]["length"])],
                      "core": [1e3 * (z_front + win["in"]["length"]),
                               1e3 * (z_aft - win["out"]["length"])],
                      "cold_out_window": [1e3 * (
                          z_aft - win["out"]["length"]), 1e3 * z_aft]}})

    mates = {"cold_in": "compressor discharge (front duct)",
             "cold_out": "combustor air window",
             "hot_in": "turbine exhaust, turned in the exhaust cap",
             "hot_out": "exhaust outlet"}

    # --- the combustor -----------------------------------------------------
    z_cb_aft = z_aft
    if cb is not None:
        z_cb_aft = z_cb0 + cb["z_aft"]
        parts.append({"id": "combustor", "source": "Phy-CB",
                      "z0_mm": 1e3 * z_cb0, "z1_mm": 1e3 * z_cb_aft,
                      "r_in_mm": 1e3 * cb["r_liner_inner"],
                      "r_out_mm": 1e3 * cb["r_flange_outer"],
                      "r_liner_outer_mm": 1e3 * cb["r_liner_outer"],
                      "z_dome_mm": 1e3 * (z_cb0 + cb["z_dome"]),
                      "air_window_mm": [1e3 * (z_cb0 + cb["air_z0"]),
                                        1e3 * (z_cb0 + cb["air_z1"])]})
        fits.append(_fit(
            "recuperator bore over the combustor flange", wrap.r_inner,
            bore_radius(cb), "min", "[S]",
            f"flange plus {1e3 * ax.BORE_CLEARANCE:g} mm assembly "
            "clearance [M]"))
        lo = max(z_cb0 + cb["air_z0"], z_aft - win["out"]["length"])
        hi = min(z_cb0 + cb["air_z1"], z_aft)
        overlap = max(hi - lo, 0.0) / min(cb["air_z1"] - cb["air_z0"],
                                          win["out"]["length"])
        fits.append({
            "name": "aft bore window facing the combustor air window",
            "overlap_fraction": overlap, "ok": bool(overlap >= 0.999),
            "kind": "overlap", "mark": "[S]",
            "note": "the shorter of the two windows lies inside the "
                    "longer one when the fraction is 1"})
        if z_front > z_cb0 + 1e-9:
            notes.append(
                f"the exchanger starts {1e3 * (z_front - z_cb0):.0f} mm "
                "aft of the combustor exit plane: it is shorter than "
                "the combustor, and the front duct from the compressor "
                "has to cover that distance outside the casing")

    # --- the turbine, the collector and the exhaust duct ------------------
    r_duct = 0.0
    if ct is not None:
        z_dif = ct["Lz"] + ct["diffuser_length"]
        r_duct = ct["r_diffuser_out"]
        parts.append({"id": "turbine", "source": "Phy-CT",
                      "z0_mm": 0.0, "z1_mm": 1e3 * ct["Lz"],
                      "r_in_mm": 0.0, "r_out_mm": 1e3 * ct["r_nozzle_le"],
                      "r4_mm": 1e3 * ct["r4"], "b4_mm": 1e3 * ct["b4"],
                      "r5s_mm": 1e3 * ct["r5s"], "r5h_mm": 1e3 * ct["r5h"],
                      "nozzle_band_mm": [0.0, 1e3 * ct["b3"]]})
        parts.append({"id": "exhaust_duct", "source": "Phy-CT diffuser, "
                      "extended to the cap",
                      "z0_mm": 1e3 * ct["Lz"], "z1_mm": None,
                      "z_diffuser_end_mm": 1e3 * z_dif,
                      "r_in_mm": 0.0, "r_out_mm": 1e3 * r_duct})
        notes.append(
            "the turbine contract describes a volute; in this "
            "arrangement the annular combustor feeds the nozzle ring "
            "through a collector and the volute is NOT built. Its loss "
            "model in Phy-CT therefore does not describe this inlet")
        if cb is not None:
            fits.append(_fit(
                "liner inner radius outside the nozzle ring",
                cb["r_liner_inner"], ct["r_nozzle_le"], "min", "[S]",
                "the gas turns inward once, from the liner into the "
                "nozzle; a liner inside the ring would have to turn "
                "outward first"))
            fits.append(_fit(
                "exhaust duct inside the liner", cb["r_liner_inner"],
                r_duct + EXHAUST_DUCT_WALL + EXHAUST_DUCT_GAP, "min",
                "[M]", "diffuser exit radius plus wall plus gap"))
            parts.append({
                "id": "collector", "source": "package (not a sibling's)",
                "z0_mm": 0.0, "z1_mm": 1e3 * z_cb0,
                "r_in_mm": 1e3 * ct["r_nozzle_le"],
                "r_out_mm": 1e3 * cb["r_liner_outer"],
                "note": "[M] one 90 degree inward turn from the liner "
                        "exit annulus to the nozzle leading edge; its "
                        "loss is NOT resolved"})

    # --- the exhaust cap ---------------------------------------------------
    # One 180 degree turn. Two sections bound its depth: the cylinder
    # the exhaust crosses as it leaves the duct (the dome-turn rule,
    # area >= TURN_AREA_RATIO x the duct), and the cylinder at the bore
    # radius, where one dynamic head may cost no more than what is left
    # of the hot header reserve after the fin-free zones.
    left = max(info["header_dp_hot_reserved"] - info["header_dp_hot"],
               1e-9)
    rho_in = ax._rho(spec.fluid_hot, spec.t_hot_in, spec.p_hot_in)
    v_cap = math.sqrt(2.0 * left / rho_in)
    depth_head = spec.m_dot_hot / (rho_in * v_cap
                                   * 2.0 * math.pi * wrap.r_inner)
    depth_duct = 0.5 * TURN_AREA_RATIO * r_duct
    cap_depth = max(depth_head, depth_duct)
    v_bore = spec.m_dot_hot / (rho_in * 2.0 * math.pi * wrap.r_inner
                               * cap_depth)
    z_cap0 = max(z_aft, z_cb_aft)
    z_cap1 = z_cap0 + cap_depth
    parts.append({"id": "exhaust_cap", "source": "package",
                  "z0_mm": 1e3 * z_cap0, "z1_mm": 1e3 * z_cap1,
                  "r_in_mm": 0.0, "r_out_mm": 1e3 * wrap.r_outer,
                  "depth_mm": 1e3 * cap_depth,
                  "sized_by": "hot_reserve" if depth_head >= depth_duct
                  else "duct_turn",
                  "velocity_at_bore_m_s": v_bore,
                  "dp_estimate_Pa": 0.5 * rho_in * v_bore ** 2,
                  "note": "[M] one dynamic head at the bore cylinder, "
                          "held inside what the fin-free zones left of "
                          "the hot header reserve; an estimate, not a "
                          "resolved loss"})
    if z_cb_aft > z_aft + 1e-9:
        notes.append(
            f"the combustor casing ends {1e3 * (z_cb_aft - z_aft):.0f} "
            "mm aft of the exchanger: the cap starts there and the "
            "exhaust reaches the core face through a step")
    for p in parts:
        if p["id"] == "exhaust_duct":
            p["z1_mm"] = 1e3 * z_cap0
            if p["z_diffuser_end_mm"] > 1e3 * z_cap0 + 1e-6:
                notes.append(
                    "the turbine diffuser is longer than the space to "
                    f"the cap ({p['z_diffuser_end_mm']:.0f} mm against "
                    f"{1e3 * z_cap0:.0f} mm): it is truncated by the "
                    "cap and its pressure recovery in Phy-CT is "
                    "optimistic for this package")

    # --- the compressor ----------------------------------------------------
    z_min = min(z_front, 0.0 if ct is not None else z_front)
    if cc is not None:
        gap = BACK_TO_BACK_GAP * (ct["r4"] if ct is not None else cc["r2"])
        z_back = -gap
        z_eye = z_back - cc["axial_length"]
        parts.append({"id": "compressor", "source": "Phy-CC",
                      "z0_mm": 1e3 * z_eye, "z1_mm": 1e3 * z_back,
                      "r_in_mm": 0.0, "r_out_mm": 1e3 * cc["r3"],
                      "r2_mm": 1e3 * cc["r2"], "b2_mm": 1e3 * cc["b2"],
                      "r1_tip_mm": 1e3 * cc["r1_tip"],
                      "note": f"[M] diffuser exit at {R3_RATIO:g} R2 and "
                              f"a back-to-back gap of {BACK_TO_BACK_GAP:g}"
                              " turbine radii; neither is published by "
                              "a sibling"})
        z_min = min(z_min, z_eye)
        fits.append(_fit(
            "compressor diffuser inside the recuperator bore", cc["r3"],
            wrap.r_inner - ax.BORE_CLEARANCE, "max", "[M]",
            "the discharge reaches the front bore window from inside; "
            "a diffuser larger than the bore has to sit in front of "
            "the exchanger instead"))
        front_duct = z_front + 0.5 * win["in"]["length"] - (
            z_back - 0.5 * cc["b2"])
        parts.append({"id": "front_duct", "source": "package",
                      "axial_run_mm": 1e3 * front_duct,
                      "radial_run_mm": 1e3 * (wrap.r_inner - cc["r3"]),
                      "note": "from the diffuser exit to the centre of "
                              "the front bore window; loss NOT resolved"})

    # --- continuity of what the ports carry -------------------------------
    cont = []

    def link(name, a, b, unit):
        if a is None or b is None:
            return
        rel = abs(a - b) / max(abs(b), 1e-30)
        cont.append({"link": name, "upstream": a, "downstream": b,
                     "unit": unit, "relative_difference": rel,
                     "notice": bool(rel > CONTINUITY_NOTICE)})

    if cb is not None:
        link("mass flow: recuperator cold side -> combustor air",
             spec.m_dot_cold, cb["air_mdot"], "kg/s")
        link("pressure: recuperator cold inlet -> combustor air",
             spec.p_cold_in, cb["air_P0"], "Pa")
        link("temperature: recuperator cold outlet -> combustor air",
             (outlets or {}).get("t_cold_out"), cb["air_T0"], "K")
    if ct is not None:
        link("mass flow: turbine -> recuperator hot side", ct["mdot"],
             spec.m_dot_hot, "kg/s")
        link("temperature: turbine exhaust -> recuperator hot inlet",
             ct["T_out"], spec.t_hot_in, "K")
        if cb is not None:
            link("temperature: combustor exit -> turbine inlet",
                 cb["gas_T0"], ct["T0_in"], "K")

    # --- the envelope of the whole thing ----------------------------------
    r_max = wrap.r_outer
    length = z_cap1 - z_min
    v_pkg = math.pi * r_max ** 2 * length
    v_core = info["volume_core"]
    doc = {
        "schema": SCHEMA_PACKAGE,
        "layout": "wrap_around_recuperator",
        "frame": {"axis": "z = machine axis, +z aft", "datum": datum},
        "parts": parts,
        "fits": fits,
        "fits_ok": all(f["ok"] for f in fits),
        "continuity": cont,
        "envelope": {
            "r_max_mm": 1e3 * r_max, "z_min_mm": 1e3 * z_min,
            "z_max_mm": 1e3 * z_cap1, "length_mm": 1e3 * length,
            "volume_m3": v_pkg,
            "core_volume_fraction": v_core / v_pkg,
            "bore_used_by": [p["id"] for p in parts
                             if p["id"] in ("combustor", "turbine",
                                            "compressor", "collector",
                                            "exhaust_duct")],
            "note": "the cylinder that contains every part listed; "
                    "`core_volume_fraction` is the share of it that is "
                    "heat-transfer matrix"},
        "sources": {k: v["source"] for k, v in
                    (("combustor", cb), ("turbine", ct),
                     ("compressor", cc)) if v is not None},
        "sibling_feasible": {k: v.get("feasible") for k, v in
                             (("combustor", cb), ("turbine", ct))
                             if v is not None},
        "not_resolved": [
            "pressure loss of the front duct, the collector and the "
            "exhaust cap",
            "thermal growth between the hot bore and the cold shell",
            "shaft, bearings and rotordynamics",
            "the heat that crosses from the combustor casing into the "
            "recuperator bore"],
        "notes": notes,
        "marks": {
            "R3_RATIO": f"[M] {R3_RATIO:g}",
            "BACK_TO_BACK_GAP": f"[M] {BACK_TO_BACK_GAP:g} r4",
            "TURN_AREA_RATIO": f"[M] {TURN_AREA_RATIO:g}",
            "BORE_CLEARANCE": f"[M] {1e3 * ax.BORE_CLEARANCE:g} mm",
            "EXHAUST_DUCT": f"[M] {1e3 * EXHAUST_DUCT_WALL:g} mm wall + "
                            f"{1e3 * EXHAUST_DUCT_GAP:g} mm gap"},
    }
    return {"stack": doc, "z_front_m": z_front, "mates": mates}


def builder(combustor=None, turbine=None, compressor=None):
    """A closure for `geometry_hx.build_contract(package=...)`: the
    geometry layer calls it on the SNAPPED core, so the stack in the
    contract is the stack of the core that is actually emitted."""
    def build(info, spec, outlets=None):
        return stack(info, spec, combustor, turbine, compressor,
                     outlets=outlets)
    return {"build": build}


# =============================================================================
# 3. The layout figure
# =============================================================================


def _f(v: float) -> str:
    return f"{v:.1f}"


def fig_layout(doc: dict, width: int = 760, height: int = 440) -> str:
    """The meridional section of the package, both halves, as an SVG
    fragment (no namespace, no external reference)."""
    env = doc["envelope"]
    parts = {p["id"]: p for p in doc["parts"]}
    z0, z1, r_max = env["z_min_mm"], env["z_max_mm"], env["r_max_mm"]
    pad_x, pad_y = 40.0, 34.0
    k = min((width - 2 * pad_x) / (z1 - z0),
            (height - 2 * pad_y) / (2.0 * r_max))
    y_axis = 0.5 * height
    x_off = 0.5 * (width - k * (z1 - z0))

    def px(z):
        return x_off + k * (z - z0)

    def band(za, zb, ra, rb, fill, stroke="#2c3e50", extra=""):
        s = ""
        for sign in (1, -1):
            ya = y_axis - sign * k * rb if sign > 0 else y_axis + k * ra
            s += (f'<rect x="{_f(px(za))}" y="{_f(ya)}" '
                  f'width="{_f(k * (zb - za))}" '
                  f'height="{_f(k * (rb - ra))}" fill="{fill}" '
                  f'stroke="{stroke}" stroke-width="0.9" {extra}/>')
        return s

    def poly(pts, fill):
        s = ""
        for sign in (1, -1):
            d = " ".join(f"{_f(px(z))},{_f(y_axis - sign * k * r)}"
                         for z, r in pts)
            s += (f'<polygon points="{d}" fill="{fill}" stroke="#2c3e50" '
                  'stroke-width="0.9"/>')
        return s

    def label(z, r, text, anchor="middle"):
        return (f'<text x="{_f(px(z))}" y="{_f(y_axis - k * r)}" '
                f'text-anchor="{anchor}" class="axis">{text}</text>')

    out = [f'<line x1="{_f(px(z0) - 12)}" y1="{_f(y_axis)}" '
           f'x2="{_f(px(z1) + 12)}" y2="{_f(y_axis)}" stroke="#7f8c8d" '
           'stroke-width="0.8" stroke-dasharray="8 3 2 3"/>']

    hx = parts["recuperator"]
    zn = hx["zones_mm"]
    cap = parts["exhaust_cap"]
    out.append(band(cap["z0_mm"], cap["z1_mm"], 0.0, cap["r_out_mm"],
                    "#f9e3df", "#b03a2e"))
    for key, fill in (("cold_in_window", "#d6eaf8"), ("core", "#f5cba7"),
                      ("cold_out_window", "#d6eaf8")):
        out.append(band(zn[key][0], zn[key][1], hx["r_in_mm"],
                        hx["r_out_mm"], fill))
    out.append(label(0.5 * (zn["core"][0] + zn["core"][1]),
                     0.5 * (hx["r_in_mm"] + hx["r_out_mm"]) - 4 / k,
                     "recuperator"))

    if "combustor" in parts:
        cb = parts["combustor"]
        out.append(band(cb["z0_mm"], cb["z_dome_mm"], cb["r_in_mm"],
                        cb["r_liner_outer_mm"], "#fad7a0", "#b9770e"))
        out.append(band(cb["z0_mm"], cb["z_dome_mm"],
                        cb["r_liner_outer_mm"], cb["r_out_mm"],
                        "#eaf2f8", "#2471a3"))
        out.append(band(cb["air_window_mm"][0], cb["air_window_mm"][1],
                        cb["r_in_mm"], cb["r_out_mm"], "#d6eaf8",
                        "#2471a3", 'stroke-dasharray="4 2"'))
        # In the lower half, in the gap between the exhaust duct and
        # the liner: the liner band itself can be a few pixels thin.
        out.append(label(0.5 * (cb["z0_mm"] + cb["z_dome_mm"]),
                         -(cb["r_in_mm"] - 7 / k), "combustor"))
    if "collector" in parts:
        co = parts["collector"]
        out.append(band(co["z0_mm"], co["z1_mm"], co["r_in_mm"],
                        co["r_out_mm"], "#fdebd0", "#b9770e"))
    if "exhaust_duct" in parts:
        du = parts["exhaust_duct"]
        out.append(band(du["z0_mm"], du["z1_mm"], 0.0, du["r_out_mm"],
                        "#f9e3df", "#b03a2e"))
    if "turbine" in parts:
        t = parts["turbine"]
        out.append(poly([(0.0, t["r5h_mm"]), (0.0, t["r4_mm"]),
                         (t["b4_mm"], t["r4_mm"]),
                         (t["z1_mm"], t["r5s_mm"]),
                         (t["z1_mm"], t["r5h_mm"])], "#aeb6bf"))
        out.append(band(t["nozzle_band_mm"][0], t["nozzle_band_mm"][1],
                        t["r4_mm"] * 1.04, t["r_out_mm"], "#d5d8dc"))
        # Below the axis, in the gap between the shroud and whatever
        # surrounds it: the upper half is where the combustor's own
        # label goes.
        out.append(label(t["b4_mm"] + 4 / k, -t["r4_mm"] - 13 / k,
                         "turbine", "start"))
    if "compressor" in parts:
        c = parts["compressor"]
        out.append(poly([(c["z0_mm"], 0.25 * c["r1_tip_mm"]),
                         (c["z0_mm"], c["r1_tip_mm"]),
                         (c["z1_mm"] - c["b2_mm"], c["r2_mm"]),
                         (c["z1_mm"], c["r2_mm"]),
                         (c["z1_mm"], 0.25 * c["r1_tip_mm"])], "#aeb6bf"))
        out.append(band(c["z1_mm"] - c["b2_mm"], c["z1_mm"], c["r2_mm"],
                        c["r_out_mm"], "#d6eaf8", "#2471a3"))
        out.append(label(c["z1_mm"], c["r_out_mm"] + 5 / k,
                         "compressor", "end"))

    out.append(label(z0, r_max + 14 / k,
                     f"package: {env['length_mm']:.0f} mm long, "
                     f"{2 * r_max:.0f} mm across; fits "
                     f"{'OK' if doc['fits_ok'] else 'NOT MET'}", "start"))
    out.append(label(0.5 * (cap["z0_mm"] + cap["z1_mm"]), -r_max - 20 / k,
                     "exhaust cap"))
    return "".join(out)


def write(path: str, doc: dict) -> dict:
    """Write the package document, and its layout next to it as a
    standalone SVG file (the only place a namespace is declared)."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    svg = p.with_suffix(".svg")
    ns = "http://www.w3.org/" + "2000/svg"
    svg.write_text(
        f'<svg xmlns="{ns}" viewBox="0 0 760 440" width="760" '
        'height="440"><style>.axis{font:11px sans-serif;fill:#2c3e50}'
        '</style><rect width="760" height="440" fill="#ffffff"/>'
        + fig_layout(doc) + "</svg>", encoding="utf-8")
    return {"package": str(p), "layout": str(svg)}


# =============================================================================
# self-test
# =============================================================================


def specimen_combustor(r_flange: float = 0.132) -> dict:
    """A hand-written `quasar-wrap-1` block, for tests that must not
    depend on Phy-CB being present on the machine."""
    return {"record": {"feasible": True}, "packaging": {
        "schema": SCHEMA_WRAP,
        "radii_mm": {"liner_inner": 78.0, "liner_outer": 118.0,
                     "casing_inner": 128.0,
                     "casing_outer": 1e3 * r_flange - 2.0,
                     "flange_outer": 1e3 * r_flange},
        "axial_mm": {"z_exit": 0.0, "z_dome": 190.0, "z_aft": 250.0,
                     "collector_depth": 28.0},
        "ports": {
            "gas_out": {"kind": "annular_face", "z_mm": 0.0,
                        "r_in_mm": 78.0, "r_out_mm": 118.0,
                        "T0_K": 1117.0, "P0_Pa": 3.42e5,
                        "mdot_kg_s": 0.313},
            "air_in": {"kind": "cylinder_window", "r_mm": 130.0,
                       "z0_mm": 190.0, "z1_mm": 250.0, "T0_K": 850.0,
                       "P0_Pa": 3.6e5, "mdot_kg_s": 0.31}}}}


def specimen_turbine() -> dict:
    return {"schema": {"id": SCHEMA_TURBINE},
            "derived": {"r4_mm": 46.7, "b4_mm": 7.9, "r5s_mm": 31.6,
                        "r5h_mm": 13.6, "Lz_mm": 57.8, "feasible": True},
            "nozzle_ring": {"present": True, "r_LE_over_r2": 1.497,
                            "height_mm": 7.9},
            "diffuser": {"length_mm": 153.0, "r_out_mm": 42.3},
            "interfaces": {
                "requires": {"T0_in_K": 1117.0, "p0_in_Pa": 3.3e5,
                             "massflow_kg_s": 0.31},
                "provides": {"T0_out_K": 886.0, "RPM": 96000.0}}}


def specimen_compressor() -> dict:
    return {"design_vector": {"R2": 54.7},
            "derived": {"b2_mm": 5.2, "R1_tip_mm": 33.0},
            "meridional": {"axial_length_mm": 49.2},
            "performance": {"PR_tt_stage": 3.62}}


def selftest() -> int:
    import design_space_hx as ds
    from dataclasses import replace
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    fam, th, spec = ax.reference_case()
    rec = ds.evaluate(fam, th, spec)
    info = ax.evaluate_core(rec["core"], spec)
    cb = read_combustor(specimen_combustor())
    ct = read_turbine(specimen_turbine())
    cc = read_compressor(specimen_compressor())

    # K1 - the bore is the combustor's flange plus the clearance.
    chk(f"K1 a combustor flange of {1e3 * cb['r_flange_outer']:.0f} mm "
        f"asks for a {1e3 * bore_radius(cb):.0f} mm bore: the annulus is "
        "sized by what goes inside it, not chosen",
        abs(bore_radius(cb) - (0.132 + ax.BORE_CLEARANCE)) < 1e-12)

    out = stack(info, spec, cb, ct, cc)
    doc = out["stack"]
    parts = {p["id"]: p for p in doc["parts"]}

    # K2 - the alignment equation.
    hx, comb = parts["recuperator"], parts["combustor"]
    c_hx = 0.5 * sum(hx["zones_mm"]["cold_out_window"])
    c_cb = 0.5 * sum(comb["air_window_mm"])
    chk(f"K2 the aft bore window is centred on the combustor air "
        f"window (z = {c_hx:.2f} mm against {c_cb:.2f} mm in the "
        "machine frame)", abs(c_hx - c_cb) < 1e-6)

    # K3 - every radial fit of the reference stack holds, and each one
    # carries its limit and its mark.
    chk(f"K3 {len(doc['fits'])} fits, all met, each with a limit and a "
        "traceability mark ("
        + "; ".join(f"{f['name']}: "
                    + (f"{f['margin_mm']:+.1f} mm" if "margin_mm" in f
                       else f"{f['overlap_fraction']:.2f}")
                    for f in doc["fits"]) + ")",
        doc["fits_ok"] and all(f.get("mark") for f in doc["fits"]))

    # K4 - a bore that is too small FAILS the fit by name.
    small = replace(spec, annulus=replace(spec.annulus, r_inner=0.125))
    bad = stack(ax.evaluate_core(rec["core"], small), small, cb, ct,
                cc)["stack"]
    miss = [f["name"] for f in bad["fits"] if not f["ok"]]
    chk(f"K4 the same core on a 125 mm bore fails "
        f"{miss[:1]} and the document says fits_ok = False",
        not bad["fits_ok"] and any("bore" in m for m in miss))

    # K5 - a combustor that was not designed for the wrap is refused.
    try:
        read_combustor({"geometry": {"casing": [[0, 60], [300, 60]]}})
        typed = False
    except PackageError:
        typed = True
    chk("K5 a combustor file with no `quasar-wrap-1` block is a typed "
        "refusal - its ports are not where the wrap needs them, and "
        "measuring a radius off its profile would hide that", typed)

    # K6 - the turbine's volute radius is not what the package uses.
    chk(f"K6 the turbine occupies r <= {parts['turbine']['r_out_mm']:.1f} "
        "mm (nozzle leading edge): the volute the contract describes is "
        "not built in this arrangement, and the document says so",
        abs(parts["turbine"]["r_out_mm"] - 46.7 * 1.497) < 1e-6
        and any("volute" in n for n in doc["notes"]))

    # K7 - the exhaust duct runs to the cap, through the combustor.
    duct, cap = parts["exhaust_duct"], parts["exhaust_cap"]
    chk(f"K7 the exhaust duct runs from the wheel to the cap at z = "
        f"{cap['z0_mm']:.0f} mm, inside the liner "
        f"(r {duct['r_out_mm']:.1f} < {comb['r_in_mm']:.1f} mm), and the "
        f"cap is {cap['depth_mm']:.0f} mm deep ({cap['sized_by']})",
        duct["z1_mm"] == cap["z0_mm"]
        and duct["r_out_mm"] < comb["r_in_mm"] and cap["depth_mm"] > 0)

    # K8 - continuity is reported, and a mismatch is a notice.
    hot = replace(spec, t_hot_in=1000.0)
    c2 = stack(info, hot, cb, ct, cc)["stack"]["continuity"]
    flagged = [c["link"] for c in c2 if c["notice"]]
    chk(f"K8 {len(doc['continuity'])} port links are compared; a "
        "recuperator specified 114 K hotter than the turbine exhausts "
        f"is flagged ({flagged[:1]})",
        len(doc["continuity"]) >= 4
        and any("turbine exhaust" in f for f in flagged))

    # K9 - the envelope contains every part.
    env = doc["envelope"]
    inside = all(p.get("z0_mm", env["z_min_mm"]) >= env["z_min_mm"] - 1e-9
                 and (p.get("z1_mm") or env["z_max_mm"])
                 <= env["z_max_mm"] + 1e-9
                 and p.get("r_out_mm", 0.0) <= env["r_max_mm"] + 1e-9
                 for p in doc["parts"])
    chk(f"K9 the package cylinder ({env['length_mm']:.0f} mm x "
        f"{2 * env['r_max_mm']:.0f} mm, {1e3 * env['volume_m3']:.1f} L) "
        f"contains every part; {100 * env['core_volume_fraction']:.0f} % "
        "of it is heat-transfer matrix", inside
        and 0.0 < env["core_volume_fraction"] < 1.0)

    # K10 - the exchanger alone still packages (no siblings given).
    solo = stack(info, spec)
    chk("K10 with no sibling the stack is the exchanger and its cap in "
        "the exchanger's own frame, with no fit to fail",
        solo["z_front_m"] == 0.0 and solo["stack"]["fits"] == []
        and solo["stack"]["fits_ok"])

    # K11 - the figure is a fragment with no external reference.
    fig = fig_layout(doc)
    chk("K11 the layout figure is a plain SVG fragment and names the "
        "four components", "http" not in fig and "src=" not in fig
        and all(w in fig for w in ("recuperator", "combustor", "turbine",
                                   "compressor")))

    # K12 - what is not resolved is data.
    chk(f"K12 {len(doc['not_resolved'])} things are declared NOT "
        "resolved, the duct losses first",
        any("pressure loss" in s for s in doc["not_resolved"]))

    # K13 - the air the recuperator DELIVERS is compared with the air
    # the combustor was designed for, once the rating is known.
    t3 = cb["air_T0"]
    near = stack(info, spec, cb, ct, cc,
                 outlets={"t_cold_out": t3 * 1.02})["stack"]["continuity"]
    far = stack(info, spec, cb, ct, cc,
                outlets={"t_cold_out": t3 * 0.80})["stack"]["continuity"]
    name = "temperature: recuperator cold outlet -> combustor air"
    pick = [next((c for c in lst if c["link"] == name), None)
            for lst in (doc["continuity"], near, far)]
    chk(f"K13 with the rated outlet the list gains '{name}': 2 % off is "
        "silent, 20 % off is a notice, and without a rating the link is "
        "absent rather than invented",
        pick[0] is None and pick[1] is not None
        and not pick[1]["notice"] and pick[2]["notice"])

    ok = sum(1 for _, c in checks if c)
    for name, good in checks:
        print(f"  [{'OK ' if good else 'FAIL'}] {name}")
    print(f"\npackage_hx: {ok}/{len(checks)} checks pass")
    return 0 if ok == len(checks) else 1


if __name__ == "__main__":
    sys.exit(selftest())
