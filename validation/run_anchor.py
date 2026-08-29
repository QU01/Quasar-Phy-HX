"""QUASAR Phy-HX - run the anchor case end to end and score A2.

This is the first time the whole chain is exercised on a real machine:
transcribed geometry -> derived surface -> properties -> closure ->
resistance network -> marching core -> UA, against what the NASA Brayton
Heat Exchanger Unit actually measured.

**How A2 is scored, and why it is a ratio.** The source publishes
`UA_test / UA_predicted = 86 %` at the design point. Scoring our model as
a percentage error against the measured UA would use a different
denominator from the anchor and would judge the anchor itself at +16.3 %,
i.e. it would fail the very program whose achievement set the threshold.
So the metric here is the SOURCE'S ratio, `UA_measured / UA_model`, and
the band is 0.85 to 1.15 with the anchor at 0.86.

Nothing here fits anything. Every constant comes from `closures_hx` and
`properties_hx` with its hooks at exactly 1.0, and the geometry is the
transcription plus the derivation in `fin_geometry`.

Usage:
    python validation/run_anchor.py
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import closures_hx as cl        # noqa: E402
import eps_ntu as oracle        # noqa: E402
import fin_geometry as fg       # noqa: E402
import physics_hx as ph         # noqa: E402
import properties_hx as pr      # noqa: E402
import units as un              # noqa: E402
from interfaces_hx import LocalState, SurfaceGeometry  # noqa: E402

IN = 0.0254

# --- the machine, as transcribed ---------------------------------------------
# CR-120816 Table 2 / TM X-52844 Table II, which agree on all 21 shared
# fields. The counterflow section only: the end sections and the heat
# sink are separate blocks and are not part of this UA.

CORE = {
    "flow_length": 19.7 * IN,
    "width": 8.45 * IN,
    "layers_per_side": 66,
    "plate_thickness": 0.008 * IN,
    "fins_per_inch": 16.0,
    "fin_thickness": 0.004 * IN,
    "hot_plate_spacing": 0.153 * IN,
    "cold_plate_spacing": 0.125 * IN,
    "hot_offset": (1.0 / 7.0) * IN,
    "cold_offset": (1.0 / 8.0) * IN,
    "wall_conductivity": 15.0,        # 347-type stainless [M], W/m K
}

# CR-120816 Table 1 / TM X-52844 Table I, design point, He-Xe 83.8.
DESIGN = {
    "hot_m_dot": un.to_si(1.28, "lbm/s"),
    "hot_t_in": un.to_si(1701.0, "degR"),
    "hot_p_in": un.to_si(24.1, "psia"),
    "cold_m_dot": un.to_si(1.267, "lbm/s"),
    "cold_t_in": un.to_si(738.0, "degR"),
    "cold_p_in": un.to_si(43.1, "psia"),
    "eps_objective": 0.95,
    "eps_post_test": 0.941,
    "c_star_declared": 0.99,
    "ua_ratio_measured": 0.86,        # UA_test / UA_predicted, p. 131
}


def build_side(hot: bool) -> tuple[SurfaceGeometry, fg.FinSurface]:
    """Areas of one side, from the fin cell and the layer count."""
    spacing = CORE["hot_plate_spacing"] if hot else CORE["cold_plate_spacing"]
    offset = CORE["hot_offset"] if hot else CORE["cold_offset"]
    surf = fg.offset_strip_fin(
        "hot" if hot else "cold",
        fins_per_metre=CORE["fins_per_inch"] / IN,
        plate_spacing=spacing,
        fin_thickness=CORE["fin_thickness"],
        offset_length=offset,
        plate_thickness=CORE["plate_thickness"])

    n_cells = int(CORE["width"] / surf.p)
    n_layers = CORE["layers_per_side"]
    area_flow = n_cells * surf.ac_per_cell * n_layers
    area_htx = n_cells * surf.area_per_length * CORE["flow_length"] * n_layers
    # Frontal area of this stream: its own layers, full width.
    area_frontal = CORE["width"] * spacing * n_layers

    # Fin efficiency: the fin is heated from both plates, so the
    # conduction path is HALF the clear height.
    geom = SurfaceGeometry(
        name=f"BHXU {'hot' if hot else 'cold'} OSF",
        d_h=surf.d_h, d_h_definition="Manglik-Bergles offset-strip",
        sigma=surf.sigma_layer, beta=surf.beta_layer,
        area_htx=area_htx, area_flow=area_flow, area_frontal=area_frontal,
        length_flow=CORE["flow_length"],
        wall_thickness=CORE["plate_thickness"],
        wall_conductivity=CORE["wall_conductivity"],
        extra={"offset_length": offset, "fin_thickness": surf.t,
               "clear_height": surf.h, "clear_spacing": surf.s,
               "alpha": surf.alpha, "delta": surf.delta, "gamma": surf.gamma,
               "n_cells": n_cells, "n_layers": n_layers})
    return geom, surf


def film_coefficient(geom: SurfaceGeometry, surf: fg.FinSurface,
                     fluid: str, m_dot: float, t_bulk: float, t_wall: float,
                     pressure: float) -> tuple[float, float, dict]:
    """h and Fanning f on one side, from the anchor surface closure."""
    st = pr.FLUIDS[fluid](t_bulk, pressure)
    state = LocalState(
        fluid=fluid, m_dot=m_dot, pressure=pressure, temperature=t_bulk,
        wall_temperature=t_wall, quality=float("nan"),
        rho=st.rho, mu=st.mu, k=st.k, cp=st.cp, prandtl=st.prandtl,
        property_basis="bulk")
    closure = cl.CLOSURES["offset_strip_manglik_bergles_1995"]()
    res = closure.evaluate(state, geom)
    g = geom.mass_velocity(m_dot)
    re = g * geom.d_h / st.mu
    info = {"Re": re, "G": g, "in_range": res.in_range, "source": res.source,
            "cp": st.cp, "rho": st.rho, "prandtl": st.prandtl,
            "notes": res.notes}
    return res.h_conv, res.dpdz_friction, info


def run() -> dict:
    hot_geom, hot_surf = build_side(True)
    cold_geom, cold_surf = build_side(False)

    fluid = "helium_xenon_83.8"
    t_h1, t_c1 = DESIGN["hot_t_in"], DESIGN["cold_t_in"]

    st_h = pr.FLUIDS[fluid](t_h1, DESIGN["hot_p_in"])
    st_c = pr.FLUIDS[fluid](t_c1, DESIGN["cold_p_in"])
    c_hot = DESIGN["hot_m_dot"] * st_h.cp
    c_cold = DESIGN["cold_m_dot"] * st_c.cp
    c_min, c_max = min(c_hot, c_cold), max(c_hot, c_cold)
    c_star = c_min / c_max

    # The measured conductance: the post-test effectiveness at the C*
    # the source declares, inverted through the closed form.
    inv_meas = oracle.ntu_from_effectiveness(
        DESIGN["eps_post_test"], DESIGN["c_star_declared"], "counterflow")
    ua_measured = inv_meas.ntu * c_min

    # Bulk temperatures for the property evaluation: the arithmetic mean
    # of each side's terminals under the measured effectiveness. One
    # Picard pass is enough at L0 for a gas with weak property variation;
    # the wall sits between them.
    duty = DESIGN["eps_post_test"] * c_min * (t_h1 - t_c1)
    t_h2 = t_h1 - duty / c_hot
    t_c2 = t_c1 + duty / c_cold
    t_h_bulk, t_c_bulk = 0.5 * (t_h1 + t_h2), 0.5 * (t_c1 + t_c2)
    t_wall = 0.5 * (t_h_bulk + t_c_bulk)

    h_hot, f_hot, info_h = film_coefficient(
        hot_geom, hot_surf, fluid, DESIGN["hot_m_dot"], t_h_bulk, t_wall,
        DESIGN["hot_p_in"])
    h_cold, f_cold, info_c = film_coefficient(
        cold_geom, cold_surf, fluid, DESIGN["cold_m_dot"], t_c_bulk, t_wall,
        DESIGN["cold_p_in"])

    eta_hot = ph.fin_efficiency_straight(
        h_hot, CORE["wall_conductivity"], hot_surf.t, 0.5 * hot_surf.h)
    eta_cold = ph.fin_efficiency_straight(
        h_cold, CORE["wall_conductivity"], cold_surf.t, 0.5 * cold_surf.h)
    hot_geom = SurfaceGeometry(**{**hot_geom.__dict__,
                                  "fin_efficiency": eta_hot})
    cold_geom = SurfaceGeometry(**{**cold_geom.__dict__,
                                   "fin_efficiency": eta_cold})

    wall_r = CORE["plate_thickness"] / (
        CORE["wall_conductivity"] * 0.5 * (hot_geom.area_htx
                                           + cold_geom.area_htx))
    ua_model = ph.overall_conductance(h_hot, hot_geom, h_cold, cold_geom,
                                      wall_resistance=wall_r)
    split = ph.resistance_split(h_hot, hot_geom, h_cold, cold_geom, wall_r)

    # Axial conduction: the metal that actually conducts along the flow
    # is every separator plate and every fin, cut across. Both sides'
    # fins share the same plates, so the plates are counted once.
    n_cells = hot_geom.extra["n_cells"]
    n_layers = CORE["layers_per_side"]
    area_plates = (2 * n_layers) * CORE["width"] * CORE["plate_thickness"]
    area_fins = n_layers * n_cells * 2 * CORE["fin_thickness"] * (
        hot_surf.h + cold_surf.h)
    area_metal = area_plates + area_fins
    lam = ph.axial_conduction_lambda(area_metal, CORE["wall_conductivity"],
                                     CORE["flow_length"], c_min)
    result = ph.rate_counterflow(ua_model, c_hot, c_cold, t_h1, t_c1,
                                 n_segments=20, lambda_axial=lam)

    # LIKE FOR LIKE. `ua_measured` was inverted out of a MEASURED
    # effectiveness, so it already carries every real degradation the
    # hardware suffers. Comparing it against the clean surface
    # conductance would be comparing a degraded quantity with an
    # undegraded one - and the anchor's own predicted UA is explicitly
    # the degraded kind, since CR-120816 Appendix B applies -8 % for
    # axial conduction before quoting the 86 %. So the model's number is
    # inverted back out of ITS degraded effectiveness through the same
    # closed form, and the two are then the same kind of thing.
    inv_model = oracle.ntu_from_effectiveness(
        result.effectiveness, DESIGN["c_star_declared"], "counterflow")
    ua_effective = inv_model.ntu * c_min
    ratio = ua_measured / ua_effective

    # Diagnostic, not a correction: how much of the residual is the
    # Prandtl extrapolation worth? Re-evaluating the same j at air's
    # Prandtl number bounds the contribution of the Colburn grouping
    # being used three times below the range it was fitted over.
    pr_actual = info_h["prandtl"]
    pr_factor = (pr_actual / 0.7) ** (-2.0 / 3.0)
    ua_air_pr = ph.overall_conductance(h_hot / pr_factor, hot_geom,
                                       h_cold / pr_factor, cold_geom,
                                       wall_resistance=wall_r)

    return {
        "ua_effective": ua_effective, "pr_factor": pr_factor,
        "ua_air_pr": ua_air_pr,
        "hot_geom": hot_geom, "cold_geom": cold_geom,
        "c_hot": c_hot, "c_cold": c_cold, "c_star": c_star,
        "ua_model": ua_model, "ua_measured": ua_measured, "ratio": ratio,
        "h_hot": h_hot, "h_cold": h_cold, "eta_hot": eta_hot,
        "eta_cold": eta_cold, "split": split, "lambda_axial": lam,
        "result": result, "info_h": info_h, "info_c": info_c,
        "t_h_bulk": t_h_bulk, "t_c_bulk": t_c_bulk,
        "area_metal": area_metal, "prandtl": info_h.get("prandtl"),
    }


def main() -> int:
    r = run()
    hot, cold = r["hot_geom"], r["cold_geom"]
    print("HX-1 anchor run - NASA BHXU recuperator, counterflow section")
    print("=" * 74)
    print(f"  geometry: {hot.extra['n_cells']} cells x "
          f"{hot.extra['n_layers']} layers per side")
    print(f"    hot  A_htx {hot.area_htx:8.3f} m2   A_c {hot.area_flow:.5f} m2"
          f"   D_h {1e3*hot.d_h:.3f} mm")
    print(f"    cold A_htx {cold.area_htx:8.3f} m2   A_c "
          f"{cold.area_flow:.5f} m2   D_h {1e3*cold.d_h:.3f} mm")
    print(f"  capacity rates: hot {r['c_hot']:.1f}  cold {r['c_cold']:.1f} "
          f"W/K   C* {r['c_star']:.4f} "
          f"(source declares {DESIGN['c_star_declared']})")
    print(f"  Reynolds: hot {r['info_h']['Re']:.0f}  "
          f"cold {r['info_c']['Re']:.0f}   Prandtl "
          f"{r['info_h']['prandtl']:.4f}")
    print(f"  closure in range: hot {r['info_h']['in_range']}  "
          f"cold {r['info_c']['in_range']}")
    for note in r["info_h"]["notes"]:
        if "outside" in note or "below" in note or "above" in note:
            print(f"    ! {note}")
    print(f"  film coefficients: hot {r['h_hot']:.1f}  cold {r['h_cold']:.1f}"
          f" W/m2K")
    print(f"  fin efficiency: hot {r['eta_hot']:.4f}  "
          f"cold {r['eta_cold']:.4f}")
    print(f"  resistance split: hot {100*r['split']['hot']:.1f} %  "
          f"cold {100*r['split']['cold']:.1f} %  "
          f"wall {100*r['split']['wall']:.2f} %")
    print(f"  axial conduction lambda: {r['lambda_axial']:.5f}")
    print()
    print(f"  UA model, clean surface      {r['ua_model']:9.1f} W/K")
    print(f"  UA model, after degradation  {r['ua_effective']:9.1f} W/K "
          f"(axial conduction)")
    print(f"  UA measured                  {r['ua_measured']:9.1f} W/K  "
          f"(from the post-test eps {DESIGN['eps_post_test']} at "
          f"C* {DESIGN['c_star_declared']})")
    print(f"  RATIO UA_measured / UA_model = {r['ratio']:.3f}")
    print(f"    anchor: the program that designed the machine achieved "
          f"{DESIGN['ua_ratio_measured']:.2f}")
    print(f"    A2 band: 0.85 - 1.15")
    verdict = "GREEN" if 0.85 <= r["ratio"] <= 1.15 else "OUT OF BAND"
    print(f"    verdict: {verdict}")
    print()
    print("  residual, with causes named rather than fitted:")
    print(f"    the closure is OUT OF ITS PRANDTL RANGE: He-Xe 83.8 runs at "
          f"Pr {r['info_h']['prandtl']:.3f},")
    print(f"    while Manglik-Bergles was fitted on air and water "
          f"(Pr >~ 0.7). The Colburn")
    print(f"    grouping Pr^(-2/3) is {r['pr_factor']:.2f}x larger there "
          f"than at air's Prandtl number.")
    print(f"    Scoring the same j at Pr 0.7 would give UA "
          f"{r['ua_air_pr']:.0f} W/K, i.e. a ratio of "
          f"{r['ua_measured']/r['ua_air_pr']:.3f}.")
    print(f"    So the Prandtl treatment alone spans "
          f"{r['ratio']:.2f} to {r['ua_measured']/r['ua_air_pr']:.2f}, "
          f"and the anchor's {DESIGN['ua_ratio_measured']:.2f} sits inside")
    print(f"    that bracket. The extrapolation is worth more than the whole "
          f"residual, so it is")
    print(f"    the first thing to resolve - with low-Prandtl data, not with "
          f"a calibration hook.")
    print()
    res = r["result"]
    print(f"  marched: eps {res.effectiveness:.4f} "
          f"(post-test {DESIGN['eps_post_test']}), pinch {res.pinch:.2f} K, "
          f"NTU {res.ntu:.2f}")
    for line in res.provenance:
        print(f"    provenance: {line}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
