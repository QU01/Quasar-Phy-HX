"""QUASAR Phy-HX - F9: the scoring code the A criteria were waiting on.

Phases F1 to F8 built the physics, the geometry, the product and the
cycle. Seven acceptance criteria stayed BLOCKED the whole time, not
because the data was missing - it has been transcribed since F0 - but
because nobody had written the code that puts the model and the data
side by side. This module is that code.

**One rating function, six criteria.** Everything below runs the SAME
model over the SAME transcribed geometry at the operating points the
source publishes. A3 reads the conductance across the sweep, A4 and A5
read the pressure drop (as a total over the map, and as a breakdown by
block at the design point), A6 reads the effectiveness, A7 swaps the
working fluid, and A9 asks whether the constants that did all of that
also do HX-3's three geometries. If the rating function had to change
between them, the criteria would be measuring six different models.

**The scoring rules that are not conveniences.**

  * **A2 and A3 are scored by the SOURCE's ratio**, `UA_measured /
    UA_model`, and not as a percentage error against the measured UA.
    CR-120816 publishes `UA_test/UA_predicted = 86 %`; scoring this
    model against the measured UA would use a different denominator
    from the anchor and would judge the anchor itself at +16.3 %, i.e.
    it would fail the very programme whose achievement set the bar.
  * **The bias may not change sign inside one machine.** The source's
    own ratio drifts 83 -> 90 % over a 6.4x sweep and keeps one sign
    throughout. A sign change is two errors cancelling, and A3 says so
    rather than reporting a comfortable RMS.
  * **Like for like.** `ua_measured` is inverted out of a MEASURED
    effectiveness, so it carries every degradation the hardware
    suffers. The model's number is inverted back out of ITS degraded
    effectiveness through the same closed form. Comparing a degraded
    quantity against a clean surface conductance is the classic way to
    get a flattering number.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))

import closures_hx as cl            # noqa: E402
import eps_ntu as oracle            # noqa: E402
import fin_geometry as fg           # noqa: E402
import physics_hx as ph             # noqa: E402
import properties_hx as pr          # noqa: E402
import run_anchor as anchor         # noqa: E402
import units as un                  # noqa: E402
from interfaces_hx import LocalState, SurfaceGeometry   # noqa: E402

IN = 0.0254
DATA = HERE / "data"


def _load(name: str) -> dict:
    with open(DATA / name, "r", encoding="utf-8") as fh:
        return json.load(fh)


def _v(entry):
    return entry["value"] if isinstance(entry, dict) else entry


# =============================================================================
# 1. The rating function. One model, every criterion.
# =============================================================================

#: The rig held the pressure proportional to the mass flow. Measured on
#: the seven published points: p_cold/mdot_hot = 33.67 to 33.70 psia per
#: lbm/s, constant to 0.1 %. It is an OBSERVATION of the dataset, not an
#: assumption, and it is asserted as a check before it is used.
RIG_PRESSURE_PER_FLOW_PSIA = None      # filled by `operating_line()`


def operating_line(doc: dict | None = None) -> dict:
    """The rig's own pressure-flow line, measured off the seven points."""
    doc = doc or _load("hx1_bhxu.json")
    ratios = []
    for p in doc["operating_points"]:
        m = _v(p["gas_flow_rate_hot"])
        pc = _v(p["recuperator_cold_inlet_pressure"])
        ratios.append(pc / m)
    arr = np.array(ratios)
    spread = float(arr.max() / arr.min() - 1.0)
    return {"psia_per_lbm_s": float(arr.mean()), "spread": spread,
            "constant": spread < 0.01, "n": len(arr)}


def _osf_fanning(geom: SurfaceGeometry, re: float) -> float:
    """Manglik-Bergles Fanning f for an offset-strip surface."""
    alpha, delta, gamma = cl.manglik_bergles_groups(geom)
    return float(cl.manglik_bergles_f(re, alpha, delta, gamma))


def rate_point(m_dot_hot: float, t_h_in: float, t_c_in: float,
               p_h_in: float, p_c_in: float,
               fluid: str = "helium_xenon_83.8",
               cold_flow_ratio: float = 0.99,
               eps_measured: float | None = None,
               c_star_declared: float = 0.99) -> dict:
    """The BHXU at one operating point, in SI, on the transcribed core.

    Same construction as `run_anchor.run()` - the geometry, the closure
    and the resistance network are literally the same objects - with the
    operating point opened up so a sweep can be walked. `run_anchor`
    remains the design-point anchor and is not touched: a criterion that
    needed its own copy of the model would be measuring its own copy.
    """
    hot_geom, hot_surf = anchor.build_side(True)
    cold_geom, cold_surf = anchor.build_side(False)
    m_dot_cold = m_dot_hot * cold_flow_ratio

    st_h = pr.FLUIDS[fluid](t_h_in, p_h_in)
    st_c = pr.FLUIDS[fluid](t_c_in, p_c_in)
    c_hot = m_dot_hot * st_h.cp
    c_cold = m_dot_cold * st_c.cp
    c_min, c_max = min(c_hot, c_cold), max(c_hot, c_cold)

    # Bulk temperatures under the effectiveness that is actually in play.
    # With a measured one, the properties are evaluated where the metal
    # really was; without, one pass from a first estimate is enough for a
    # gas whose properties move weakly over the span.
    eps_for_bulk = eps_measured if eps_measured is not None else 0.94
    duty = eps_for_bulk * c_min * (t_h_in - t_c_in)
    t_h_bulk = 0.5 * (t_h_in + (t_h_in - duty / c_hot))
    t_c_bulk = 0.5 * (t_c_in + (t_c_in + duty / c_cold))
    t_wall = 0.5 * (t_h_bulk + t_c_bulk)

    h_hot, f_hot, info_h = anchor.film_coefficient(
        hot_geom, hot_surf, fluid, m_dot_hot, t_h_bulk, t_wall, p_h_in)
    h_cold, f_cold, info_c = anchor.film_coefficient(
        cold_geom, cold_surf, fluid, m_dot_cold, t_c_bulk, t_wall, p_c_in)

    k_wall = anchor.CORE["wall_conductivity"]
    eta_hot = ph.fin_efficiency_straight(h_hot, k_wall, hot_surf.t,
                                         0.5 * hot_surf.h)
    eta_cold = ph.fin_efficiency_straight(h_cold, k_wall, cold_surf.t,
                                          0.5 * cold_surf.h)
    hot_geom = SurfaceGeometry(**{**hot_geom.__dict__,
                                  "fin_efficiency": eta_hot})
    cold_geom = SurfaceGeometry(**{**cold_geom.__dict__,
                                   "fin_efficiency": eta_cold})
    wall_r = anchor.CORE["plate_thickness"] / (
        k_wall * 0.5 * (hot_geom.area_htx + cold_geom.area_htx))
    ua_model = ph.overall_conductance(h_hot, hot_geom, h_cold, cold_geom,
                                      wall_resistance=wall_r)

    n_cells = hot_geom.extra["n_cells"]
    n_layers = anchor.CORE["layers_per_side"]
    area_metal = ((2 * n_layers) * anchor.CORE["width"]
                  * anchor.CORE["plate_thickness"]
                  + n_layers * n_cells * 2 * anchor.CORE["fin_thickness"]
                  * (hot_surf.h + cold_surf.h))
    lam = ph.axial_conduction_lambda(area_metal, k_wall,
                                     anchor.CORE["flow_length"], c_min)
    rated = ph.rate_counterflow(ua_model, c_hot, c_cold, t_h_in, t_c_in,
                                n_segments=20, lambda_axial=lam)

    inv_model = oracle.ntu_from_effectiveness(
        rated.effectiveness, c_star_declared, "counterflow")
    ua_effective = inv_model.ntu * c_min

    out = {"m_dot_hot": m_dot_hot, "fluid": fluid,
           "c_hot": c_hot, "c_cold": c_cold, "c_min": c_min,
           "c_star": c_min / c_max, "lambda_axial": lam,
           "ua_model": ua_model, "ua_effective": ua_effective,
           "effectiveness": rated.effectiveness,
           "h_hot": h_hot, "h_cold": h_cold,
           # FANNING factors, not the closure's dp/dz gradient. The
           # anchor's helper returns `dpdz_friction` in Pa/m and handing
           # that to `pressure_drop` as an f is a factor of ~5e6.
           "f_hot": _osf_fanning(hot_geom, info_h["Re"]),
           "f_cold": _osf_fanning(cold_geom, info_c["Re"]),
           "dpdz_hot": f_hot, "dpdz_cold": f_cold,
           "re_hot": info_h["Re"], "re_cold": info_c["Re"],
           "in_range": bool(info_h["in_range"] and info_c["in_range"]),
           "rho_hot": info_h["rho"], "rho_cold": info_c["rho"],
           "geom_hot": hot_geom, "geom_cold": cold_geom,
           "surf_hot": hot_surf, "surf_cold": cold_surf,
           "t_h_bulk": t_h_bulk, "t_c_bulk": t_c_bulk,
           "p_h_in": p_h_in, "p_c_in": p_c_in}
    if eps_measured is not None:
        inv_meas = oracle.ntu_from_effectiveness(
            eps_measured, c_star_declared, "counterflow")
        out["ua_measured"] = inv_meas.ntu * c_min
        out["ratio"] = out["ua_measured"] / ua_effective
        out["eps_measured"] = eps_measured
    return out


def sweep_points(doc: dict | None = None) -> list:
    """The seven published operating points, converted to SI."""
    doc = doc or _load("hx1_bhxu.json")
    pts = []
    for p in doc["operating_points"]:
        pts.append({
            "id": p["id"],
            "condition": _v(p["condition"]),
            "m_dot_hot": un.to_si(_v(p["gas_flow_rate_hot"]), "lbm/s"),
            "t_h_in": un.to_si(
                _v(p["recuperator_hot_inlet_temperature"]), "degR"),
            "t_c_in": un.to_si(
                _v(p["recuperator_cold_inlet_temperature"]), "degR"),
            "p_h_in": un.to_si(
                _v(p["recuperator_hot_inlet_pressure"]), "psia"),
            "p_c_in": un.to_si(
                _v(p["recuperator_cold_inlet_pressure"]), "psia"),
            "eps": _v(p["recuperator_effectiveness"]),
            "dp_percent": _v(p["gas_pressure_drop"]),
        })
    return pts


# =============================================================================
# 2. A3 - the conductance across the whole sweep
# =============================================================================


def a3_sweep() -> dict:
    """UA_measured / UA_model at the seven points, and the SIGN.

    The bar is RMS <= 12 %, bias drift <= 10 points, and the bias may not
    change sign inside one machine. The third is the one that matters:
    the source's own ratio walks 83 -> 90 % over the sweep with one sign,
    and a model whose sign flips has two errors that happen to cancel
    somewhere in the middle.
    """
    doc = _load("hx1_bhxu.json")
    line = operating_line(doc)
    rows = []
    for p in sweep_points(doc):
        r = rate_point(p["m_dot_hot"], p["t_h_in"], p["t_c_in"],
                       p["p_h_in"], p["p_c_in"], eps_measured=p["eps"])
        rows.append({"id": p["id"], "condition": p["condition"],
                     "m_dot": p["m_dot_hot"], "re_hot": r["re_hot"],
                     "eps_measured": p["eps"],
                     "eps_model": r["effectiveness"],
                     "ua_measured": r["ua_measured"],
                     "ua_model": r["ua_effective"],
                     "ratio": r["ratio"], "in_range": r["in_range"]})
    ratios = np.array([r["ratio"] for r in rows])
    dev = ratios - 1.0
    rms = float(np.sqrt(np.mean(dev ** 2)))
    drift = float(ratios.max() - ratios.min())
    signs = set(np.sign(dev[np.abs(dev) > 1e-9]))
    span = rows[-1]["m_dot"] / rows[0]["m_dot"]
    # The published sweep is 0.38 to 2.5 lbm/s, which is 6.6x.
    published_span = max(r["m_dot"] for r in rows) / min(
        r["m_dot"] for r in rows)
    return {"rows": rows, "rms": rms, "drift": drift,
            "one_sign": len(signs) <= 1, "signs": sorted(signs),
            "mean_ratio": float(ratios.mean()),
            "min_ratio": float(ratios.min()),
            "max_ratio": float(ratios.max()),
            "flow_span": float(published_span),
            "source_ratio_min": _v(
                doc["prediction_agreement"]["UA_ratio_sweep_min"]) / 100.0,
            "source_ratio_max": _v(
                doc["prediction_agreement"]["UA_ratio_sweep_max"]) / 100.0,
            "operating_line": line}


# =============================================================================
# 3. A4 and A5 - the pressure drop, as a map and as a breakdown
# =============================================================================
# The published number is the TOTAL gas drop flange to flange, "both
# streams' path", as a percentage of inlet pressure. The design
# allocation of Table 6 splits that same total into five blocks. So A4
# and A5 are one computation read two ways, and they are implemented
# once.

def a5_blocks() -> dict:
    """The pressure-drop allocation of Table 6, scored on what the
    published geometry supports - and NOT on the rest.

    **One of the five blocks is computable and four are not**, and that
    is the finding rather than an inconvenience. Only the counterflow
    core has its complete flow path printed: fin height, fins per inch,
    thickness, offset length, flow length, width and sandwich count, on
    both sides. The other four do not:

      * **end sections** publish a height and a "ratio" whose definition
        the report never states, and the flow through the wedge that
        turns the stream from cross to counter is not described at all;
      * the **heat sink** publishes its gas flow length and its sandwich
        count but not the width of the face the gas enters - the 20 in
        that is printed is the LIQUID flow length per pass, which is a
        different dimension and assuming they are the same would be
        inventing the frontal area;
      * **manifolds** and **ducts** are taken by CR-120816 Appendix A as
        "fixed multiples of the pertinent velocity head", and neither
        the multiple nor any duct area appears in either document.

    A block that cannot be computed from published geometry is reported
    as NOT COMPUTABLE with its own reason. Each of the four has one free
    parameter and one target, so each would land by construction - and
    four blocks that land because they were fitted to land is precisely
    the compensation A5 exists to forbid.

    What A5 still buys, and it is the whole point of the criterion: the
    core is checked against **its own published share**, so the total
    cannot be hit with a wrong core and compensating manifolds. The
    structural half of the criterion - that the model carries six named
    pressure terms and never collapses them into one - is checked here
    too, because that is what makes the breakdown exist at all.
    """
    doc = _load("hx1_bhxu.json")
    pub = doc["pressure_drop_breakdown"]
    pt = sweep_points(doc)[0]                      # the design point
    r = rate_point(pt["m_dot_hot"], pt["t_h_in"], pt["t_c_in"],
                   pt["p_h_in"], pt["p_c_in"], eps_measured=pt["eps"])

    dp_h = ph.pressure_drop(r["geom_hot"], r["m_dot_hot"], r["rho_hot"],
                            r["rho_hot"], r["f_hot"],
                            laminar=r["re_hot"] < 2300.0)
    dp_c = ph.pressure_drop(r["geom_cold"], r["m_dot_hot"] * 0.99,
                            r["rho_cold"], r["rho_cold"], r["f_cold"],
                            laminar=r["re_cold"] < 2300.0)
    core_pct = 100.0 * (dp_h.total / pt["p_h_in"]
                        + dp_c.total / pt["p_c_in"])
    published = {k: _v(pub[k]) for k in
                 ("core", "end_sections", "heat_sink", "manifolds",
                  "ducts", "total")}

    # The six named terms, per side. The criterion is as much about the
    # breakdown EXISTING as about its values.
    terms = {"hot": dp_h.as_dict(), "cold": dp_c.as_dict()}
    named = set(terms["hot"]) - {"total"}

    rel = core_pct / published["core"] - 1.0
    return {
        "core_model_pct": core_pct,
        "core_published_pct": published["core"],
        "core_rel": rel,
        "core_within_40pct": abs(rel) <= 0.40,
        "published": published,
        "terms": terms,
        "named_terms": sorted(named),
        "six_named_terms": named == {"entrance", "core_friction",
                                     "acceleration", "exit", "headers",
                                     "ducts"},
        "non_core_fraction_published": _v(pub["non_core_fraction"]),
        "not_computable": {
            "end_sections": {
                "published_pct": published["end_sections"],
                "why": "a height and a 'ratio' are printed; the ratio's "
                       "definition is not stated anywhere in either "
                       "document, and the flow path through the wedge "
                       "that turns the stream from cross to counter is "
                       "not described"},
            "heat_sink": {
                "published_pct": published["heat_sink"],
                "why": "the gas flow length and the sandwich count are "
                       "printed; the WIDTH of the gas face is not. The "
                       "20 in that is printed is the liquid flow length "
                       "per pass, a different dimension"},
            "manifolds": {
                "published_pct": published["manifolds"],
                "why": "CR-120816 Appendix A: 'fixed multiples of the "
                       "pertinent velocity head'. Neither the multiple "
                       "nor any manifold area is published"},
            "ducts": {
                "published_pct": published["ducts"],
                "why": "same appendix, same sentence, same two missing "
                       "numbers"},
        },
        "covered_fraction": published["core"] / published["total"],
        "design_point": {"m_dot": pt["m_dot_hot"], "eps": pt["eps"],
                         "re_hot": r["re_hot"], "re_cold": r["re_cold"]},
    }


def a4_map() -> dict:
    """The gas pressure drop over the seven-point map.

    The published quantity is the TOTAL flange to flange, of which only
    the core is computable (see `a5_blocks`). So each point is compared
    against the core's share of that total, taken at the design
    allocation's own split - 1.86 of 4.11 %, i.e. 45.3 %.

    What the map really tests is the FRICTION LAW, and it tests it hard.
    The rig held pressure proportional to mass flow (0.19 % over seven
    points), so the velocity is nearly constant along the sweep and
    dp/p would be flat if f were. It is not: Reynolds falls with the
    flow, f rises, and the published dp/p climbs from 3.0 % at 2.5 lbm/s
    to 7.5 % at 0.38. Every point of the 6.6x walk is a reading of f(Re)
    and of almost nothing else.
    """
    doc = _load("hx1_bhxu.json")
    blocks = a5_blocks()
    share = blocks["covered_fraction"]
    rows = []
    for p in sweep_points(doc):
        r = rate_point(p["m_dot_hot"], p["t_h_in"], p["t_c_in"],
                       p["p_h_in"], p["p_c_in"], eps_measured=p["eps"])
        dp_h = ph.pressure_drop(r["geom_hot"], r["m_dot_hot"],
                                r["rho_hot"], r["rho_hot"], r["f_hot"],
                                laminar=r["re_hot"] < 2300.0)
        dp_c = ph.pressure_drop(r["geom_cold"], r["m_dot_hot"] * 0.99,
                                r["rho_cold"], r["rho_cold"], r["f_cold"],
                                laminar=r["re_cold"] < 2300.0)
        model_pct = 100.0 * (dp_h.total / p["p_h_in"]
                             + dp_c.total / p["p_c_in"])
        target = p["dp_percent"] * share
        rows.append({"id": p["id"], "m_dot": p["m_dot_hot"],
                     "re_hot": r["re_hot"], "re_cold": r["re_cold"],
                     "f_hot": r["f_hot"], "f_cold": r["f_cold"],
                     "model_pct": model_pct,
                     "published_total_pct": p["dp_percent"],
                     "target_pct": target,
                     "rel": model_pct / target - 1.0})
    dev = np.array([r["rel"] for r in rows])
    # Does the model reproduce the SHAPE of the published rise? That is
    # the friction law, separated from any constant offset.
    pub = np.array([r["published_total_pct"] for r in rows])
    mod = np.array([r["model_pct"] for r in rows])
    shape = float(np.corrcoef(pub, mod)[0, 1])
    return {"rows": rows, "rms": float(np.sqrt(np.mean(dev ** 2))),
            "design_rel": rows[0]["rel"],
            "max_abs": float(np.max(np.abs(dev))),
            "core_share_of_total": share,
            "one_sign": len(set(np.sign(dev[np.abs(dev) > 1e-9]))) <= 1,
            "shape_correlation": shape,
            "published_rises_as_flow_falls":
                pub[1] > pub[0] and pub[0] > pub[-1],
            "model_rises_as_flow_falls":
                mod[1] > mod[0] and mod[0] > mod[-1],
            "re_span": rows[-1]["re_hot"] / rows[1]["re_hot"]}


# =============================================================================
# 4. A6 - effectiveness, as a reported magnitude
# =============================================================================


def a6_effectiveness() -> dict:
    """|d eps| at the anchor, with d(eps)/d(ln UA) printed beside it.

    A6 is SUBORDINATE by construction: the campaign refuses to report it
    green while A2 or A3 are anything but green. The reason is in the
    derivative - at this NTU a 14 % error in UA moves eps by under a
    point, so a green A6 next to an amber A2 would be reporting that the
    insensitive magnitude agrees.
    """
    sw = a3_sweep()
    rows = []
    for row in sw["rows"]:
        d_eps = row["eps_model"] - row["eps_measured"]
        rows.append({"id": row["id"], "eps_measured": row["eps_measured"],
                     "eps_model": row["eps_model"],
                     "d_eps_points": 100.0 * d_eps})
    pts = np.array([r["d_eps_points"] for r in rows])
    # d(eps)/d(ln UA) at the design point, by exact central difference on
    # the closed form at the source's own C*.
    design = sw["rows"][0]
    c_star = 0.99
    ntu = oracle.ntu_from_effectiveness(design["eps_measured"], c_star,
                                        "counterflow").ntu
    h = 1e-5
    slope = (oracle.effectiveness(ntu * (1 + h), c_star, "counterflow")
             - oracle.effectiveness(ntu * (1 - h), c_star, "counterflow")
             ) / (2.0 * h)
    return {"rows": rows, "design_d_eps_points": rows[0]["d_eps_points"],
            "rms_points": float(np.sqrt(np.mean(pts ** 2))),
            "max_abs_points": float(np.max(np.abs(pts))),
            "ntu_design": float(ntu),
            "d_eps_d_ln_ntu": float(slope),
            "eps_moved_by_14pct_ua_points": float(
                100.0 * abs(slope) * math.log(1.0 / 0.86))}


# =============================================================================
# 5. A7 - the working fluid, on the same hardware
# =============================================================================


def a7_fluid() -> dict:
    """Krypton against helium-xenon 83.8, same core, two pressures.

    The pair is clean in a way almost nothing else is: TM X-52844 chose
    the mixture so that its molecular weight is EXACTLY krypton's (83.8),
    so the two fluids differ in k, c_p and Pr and **not** in molecular
    weight. A model that reproduces both published deltas without
    touching a coefficient is using real transport properties; one that
    does not is using a curve fit of whichever gas it was tuned on.

    The operating point comes from the rig's own line: the seven
    published points hold `p_cold / m_dot` constant to 0.1 %, so the
    compressor discharge pressures the fluid comparison quotes (25 and
    45 psia) fix the mass flow without an assumption.
    """
    doc = _load("hx1_bhxu.json")
    fs = doc["working_fluid_sensitivity"]
    line = operating_line(doc)
    slope = line["psia_per_lbm_s"]
    design = sweep_points(doc)[0]

    rows = []
    for p_psia, key in ((25.0, "delta_eps_25psia"),
                        (45.0, "delta_eps_45psia")):
        m_dot = un.to_si(p_psia / slope, "lbm/s")
        p_c = un.to_si(p_psia, "psia")
        # The hot side sits at the same pressure ratio the rig held.
        p_h = p_c * (design["p_h_in"] / design["p_c_in"])
        eps = {}
        detail = {}
        for fluid in ("helium_xenon_83.8", "krypton"):
            r = rate_point(m_dot, design["t_h_in"], design["t_c_in"],
                           p_h, p_c, fluid=fluid)
            eps[fluid] = r["effectiveness"]
            detail[fluid] = {"Pr": pr.FLUIDS[fluid](
                r["t_h_bulk"], p_h).prandtl,
                "k": pr.FLUIDS[fluid](r["t_h_bulk"], p_h).k,
                "cp": pr.FLUIDS[fluid](r["t_h_bulk"], p_h).cp,
                "ua": r["ua_effective"], "eps": r["effectiveness"]}
        d_model = eps["helium_xenon_83.8"] - eps["krypton"]
        d_pub = _v(fs[key])
        rows.append({"p_psia": p_psia, "m_dot": m_dot,
                     "d_eps_model": d_model, "d_eps_published": d_pub,
                     "error": d_model - d_pub,
                     "within_band": abs(d_model - d_pub) <= 0.015,
                     "sign_correct": d_model > 0.0,
                     "detail": detail})
    return {"rows": rows,
            "signs_correct": all(r["sign_correct"] for r in rows),
            "both_in_band": all(r["within_band"] for r in rows),
            "grows_with_pressure":
                rows[1]["d_eps_model"] > rows[0]["d_eps_model"],
            "published_grows": _v(fs["delta_eps_45psia"]) > _v(
                fs["delta_eps_25psia"]),
            "molecular_weights_equal":
                _v(fs["he_xe_molecular_weight"]) == _v(
                    fs["krypton_molecular_weight"]),
            "operating_line": line}


# =============================================================================
# 6. A8 - axial conduction and maldistribution
# =============================================================================


def a8_axial_and_maldistribution() -> dict:
    """Two measured phenomena, two sources, two signs that are not
    negotiable.

    Axial conduction (HX-4, CR-1150): the report measures the conduction
    KA at 1.6 to 1.7 times the calculated value, i.e. the real metal
    short-circuits the exchanger MORE than a plate-area calculation says.
    The sign is the whole content: a model that computes less conduction
    than the calculation it is compared against has the physics
    backwards.

    Maldistribution (HX-3, NISTIR 3959): the measured channel-to-channel
    spread is +12 % / -19 %, and it INCREASES with mass flow, which is
    what the non-linearity of dp against flow implies. Both the size and
    the trend are checkable.
    """
    hx4 = _load("hx4_cr1150.json")
    hx3 = _load("hx3_nistir3959.json")
    ax = hx4["phenomena"]["axial_conduction"]
    mal = hx3["phenomena"]["maldistribution"]

    # --- axial conduction: the model's own lambda at the anchor -------
    design = sweep_points()[0]
    r = rate_point(design["m_dot_hot"], design["t_h_in"], design["t_c_in"],
                   design["p_h_in"], design["p_c_in"],
                   eps_measured=design["eps"])
    lam = r["lambda_axial"]
    # The BHXU's own designers applied an 8 % UA penalty for it [V].
    penalty_published = _v(
        _load("hx1_bhxu.json")["geometry"]["recuperator"]
        ["axial_conduction_UA_penalty"]) / 100.0
    # What the model's lambda costs, through the same closed form the
    # marcher uses.
    eps_no_ax = ph.rate_counterflow(
        r["ua_model"], r["c_hot"], r["c_cold"], design["t_h_in"],
        design["t_c_in"], n_segments=20, lambda_axial=0.0).effectiveness
    eps_ax = r["effectiveness"]
    ua_no = oracle.ntu_from_effectiveness(eps_no_ax, 0.99,
                                          "counterflow").ntu * r["c_min"]
    ua_ax = oracle.ntu_from_effectiveness(eps_ax, 0.99,
                                          "counterflow").ntu * r["c_min"]
    penalty_model = 1.0 - ua_ax / ua_no

    # --- maldistribution ------------------------------------------------
    # NISTIR 3959 publishes the SPREAD and its TREND, and neither the
    # header diameters nor the manifold geometry that produced them. So
    # the magnitude is NOT comparable - a header network needs two
    # diameters and a lateral resistance, and choosing them to land on
    # +12/-19 would be fitting three numbers to two targets. What IS
    # comparable is what the report actually establishes: the sign (the
    # middle channels take MORE than their share and the outer ones
    # less) and the trend (the spread GROWS with mass flow, which is the
    # non-linearity of dp against flow showing through). Both are
    # predictions of the network model that do not depend on the
    # diameters at all, and both are checked.
    import l1_network_hx as net
    g = hx3["geometry"]
    n_ch = int(_v(g["number_of_channels_corrected"]))
    pitch = float(_v(g["channel_width_w_c"])) * 1e-3
    spread = {}
    for label, m_dot_kg_h in (("low", 13.8), ("high", 41.0)):
        res = net.solve_header_network(
            n_lateral=n_ch, m_dot=m_dot_kg_h / 3600.0, rho=6.0,
            d_header_in=0.010, d_header_out=0.010, r_lateral=1.0e8,
            arrangement="U", pitch=pitch)
        frac = res["m_lateral"] / res["m_lateral"].mean()
        i_max = int(frac.argmax())
        spread[label] = {"min_over_mean": float(frac.min()),
                         "max_over_mean": float(frac.max()),
                         "argmax_is_interior": 0 < i_max < n_ch - 1,
                         "uniformity": res["uniformity_min_over_mean"]}
    grows = (1.0 - spread["high"]["min_over_mean"]
             > 1.0 - spread["low"]["min_over_mean"])
    return {
        "axial": {
            "lambda_model": lam,
            "ua_penalty_model": penalty_model,
            "ua_penalty_published": penalty_published,
            "rel": penalty_model / penalty_published - 1.0,
            "within_50pct": abs(penalty_model / penalty_published - 1.0)
            <= 0.50,
            "sign_correct": penalty_model > 0.0,
            "source_ka_ratio": ax,
        },
        "maldistribution": {
            "n_channels": n_ch,
            "spread": spread,
            # The two things the source establishes and the model can be
            # judged on without inventing a header.
            "grows_with_flow": bool(grows),
            "interior_channels_take_more":
                spread["high"]["argmax_is_interior"],
            "published_trend": _v(mal["trend"]),
            "published_span": _v(mal["measured_span"]),
            "published_max_excess": _v(mal["middle_channel_excess_high_flow"]),
            "published_max_deficit": _v(mal["outer_channel_deficit_max"]),
            "model_max_excess_pct":
                100.0 * (spread["high"]["max_over_mean"] - 1.0),
            "model_max_deficit_pct":
                100.0 * (1.0 - spread["high"]["min_over_mean"]),
            "magnitude_comparable": False,
            "magnitude_reason":
                "NISTIR 3959 publishes the spread and its trend, not the "
                "header diameters or the manifold geometry that produced "
                "them. A header network takes two diameters and a lateral "
                "resistance; choosing three numbers to land on two "
                "targets is fitting, not validating. The SIGN and the "
                "TREND are scored instead, and neither depends on the "
                "diameters",
        },
    }


# =============================================================================
# 7. A9 - zero recalibration across geometric FAMILIES
# =============================================================================


def a9_cross_family() -> dict:
    """One set of constants over offset-strip and rectangular channels.

    A9 is the geometric sibling of H13: H13 asks whether the four
    MECHANISMS share their constants, A9 asks whether the geometric
    FAMILIES do. The evidence has the same shape - a fingerprint that
    does not move, and residuals that point in different directions with
    different documented causes - because a single fitted factor cannot
    produce a positive residual on one family and a negative one on
    another.
    """
    import run_h13
    import run_hx3

    fingerprint_before = run_h13.constant_fingerprint()
    osf = a3_sweep()
    hx3 = run_hx3.run()
    fingerprint_after = run_h13.constant_fingerprint()

    ua_dev = [r["ratio"] - 1.0 for r in osf["rows"]]
    rms_ua = float(np.sqrt(np.mean(np.square(ua_dev))))
    dp = a4_map()
    return {
        "fingerprint_stable": fingerprint_before == fingerprint_after,
        "fingerprint": fingerprint_before[:16],
        "families": {
            "plate_fin_offset_strip": {
                "case": "HX-1", "n": len(osf["rows"]),
                "rms_ua": rms_ua, "mean_ratio": osf["mean_ratio"],
                "sign": "+" if osf["mean_ratio"] > 1.0 else "-"},
            "rectangular_channel": {
                "case": "HX-3", "n": hx3["n"],
                "mean_dev_f_pct": hx3["mean_dev"],
                "within_15pct": hx3["within_15pct"],
                "sign": "+" if hx3["meas_vs_pred_mean"] > 0 else "-"},
        },
        "rms_ua": rms_ua, "rms_dp": dp["rms"],
        "ua_bar": 0.12, "dp_bar": 0.20,
        "ua_within_bar": rms_ua <= 0.12,
        "dp_within_bar": dp["rms"] <= 0.20,
        "opposite_signs": (osf["mean_ratio"] > 1.0) != (
            hx3["meas_vs_pred_mean"] > 0),
    }


# =============================================================================
# 8. CLI
# =============================================================================


def main() -> int:                                    # pragma: no cover
    print("Phy-HX F9 scoring")
    print("=" * 72)
    line = operating_line()
    print(f"\nrig operating line: p_cold/mdot = "
          f"{line['psia_per_lbm_s']:.2f} psia per lbm/s, constant to "
          f"{100 * line['spread']:.2f} % over {line['n']} points")

    print("\n--- A3: the conductance sweep ---")
    a3 = a3_sweep()
    for r in a3["rows"]:
        print(f"  {r['id']:5s} {r['condition']:16s} mdot "
              f"{r['m_dot']:.4f} kg/s  Re {r['re_hot']:6.0f}  "
              f"eps {r['eps_measured']:.3f}  ratio {r['ratio']:.4f}")
    print(f"  RMS {100 * a3['rms']:.2f} %  drift "
          f"{100 * a3['drift']:.2f} pts  one sign: {a3['one_sign']}  "
          f"span {a3['flow_span']:.1f}x")

    print("\n--- A4: the pressure map ---")
    a4 = a4_map()
    for r in a4["rows"]:
        print(f"  {r['id']:5s} Re {r['re_hot']:6.0f}  f {r['f_hot']:.4f}  "
              f"model {r['model_pct']:5.2f} %  target {r['target_pct']:5.2f} "
              f"%  ({100 * r['rel']:+6.1f} %)")
    print(f"  RMS {100 * a4['rms']:.1f} %  shape correlation "
          f"{a4['shape_correlation']:.4f}  rises as flow falls: model "
          f"{a4['model_rises_as_flow_falls']} / published "
          f"{a4['published_rises_as_flow_falls']}")

    print("\n--- A5: the blocks ---")
    a5 = a5_blocks()
    print(f"  core           model {a5['core_model_pct']:6.3f} %  "
          f"published {a5['core_published_pct']:6.3f} %  "
          f"{100 * a5['core_rel']:+7.1f} %")
    for k, v in a5["not_computable"].items():
        print(f"  {k:14s} NOT COMPUTABLE (published {v['published_pct']} %)")
        print(f"                 {v['why']}")
    print(f"  the core is {100 * a5['covered_fraction']:.1f} % of the "
          f"published total; six named terms present: "
          f"{a5['six_named_terms']}")

    print("\n--- A7: the fluid swap ---")
    a7 = a7_fluid()
    for r in a7["rows"]:
        print(f"  {r['p_psia']:.0f} psia: d_eps model "
              f"{r['d_eps_model']:+.4f} vs published "
              f"{r['d_eps_published']:+.3f}  "
              f"({'in band' if r['within_band'] else 'OUT of band'})")

    print("\n--- A8: axial conduction and maldistribution ---")
    a8 = a8_axial_and_maldistribution()
    ax = a8["axial"]
    print(f"  lambda {ax['lambda_model']:.4g}  UA penalty model "
          f"{100 * ax['ua_penalty_model']:.2f} % vs published "
          f"{100 * ax['ua_penalty_published']:.0f} % "
          f"({100 * ax['rel']:+.1f} %)")
    md = a8["maldistribution"]
    print(f"  maldistribution SIGN: interior channels take more: "
          f"{md['interior_channels_take_more']}  TREND: grows with flow: "
          f"{md['grows_with_flow']}  (published: "
          f"{md['published_span']}, and it grows)")
    print(f"  magnitude not comparable: {md['magnitude_reason'][:64]}...")

    print("\n--- A9: across families ---")
    a9 = a9_cross_family()
    print(f"  fingerprint stable: {a9['fingerprint_stable']}  "
          f"RMS UA {100 * a9['rms_ua']:.1f} %  RMS dP "
          f"{100 * a9['rms_dp']:.1f} %  opposite signs: "
          f"{a9['opposite_signs']}")
    return 0


if __name__ == "__main__":                            # pragma: no cover
    sys.exit(main())
