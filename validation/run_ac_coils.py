"""QUASAR Phy-HX - the air-conditioning pair: condenser and evaporator.

The third and fourth mechanisms, run end to end on the same core and the
same constants as the recuperator and the helium channel. Together with
`run_anchor.py` and `run_hx3.py` this is what lets H13 speak about four
mechanisms instead of two.

**What HX-7 is, and what it is not.** The case is an *oracle agreement*
- two public-domain codes, EVAP-COND and HPDM, compared against each
other - and convention M1 keeps that label: codes agreeing is evidence
about the codes, never about the world. Its absolute-capacity leg (H6)
therefore stays BLOCKED here, because neither oracle has been run.

But **H7 does not need the oracle**, and that is the point of it. The
published drop-in comparison is a set of RELATIVE observables between
R134a and R1234yf on fixed geometry, and relative observables can be
reproduced by a model that has no absolute reference at all. It is the
criterion that cannot be hit by compensation - the analogue of Phy-CT's
A9 - because one set of constants has to get several signs right at
once.

Of the five published observables, three are reachable with coils alone
and two are not, and the difference is stated rather than blurred:

    reachable    cooling capacity (R134a higher by 12.4 %)
    reachable    evaporating pressure (R1234yf higher)
    reachable    the capacity gap narrows on a microchannel geometry
    needs cycle  system COP (R134a higher by 9 %)
    needs cycle  superheat and subcooling (R1234yf higher)

The last two are properties of a loop with a compressor and an expansion
device, not of a heat exchanger, and claiming them from a coil model
would be claiming something the model cannot see.

Usage:
    python validation/run_ac_coils.py
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import refrigerants_hx as rf     # noqa: E402
import twophase_hx as tp         # noqa: E402
import wet_surface_hx as ws      # noqa: E402
import zones_hx as zh            # noqa: E402

CP_AIR = 1006.0                  # J/kg K, dry air near ambient

# --- the two coils, as geometry and an operating point -----------------------
# A representative automotive pair. The numbers are ordinary rather than
# taken from a specific machine: nothing here is scored against measured
# data, so a plausible coil is enough and pretending otherwise would be
# worse than saying so.

CONDENSER = {
    "m_ref": 0.030,              # kg/s
    "t_sat": 323.15,             # K, 50 degC condensing
    "superheat_in": 20.0,        # K at the compressor discharge
    "subcool_out": 5.0,          # K target
    "m_air": 0.50,               # kg/s
    "t_air_in": 308.15,          # K, 35 degC
    "area_air": 14.0,            # m2
    "area_ratio": 15.0,          # A_air / A_ref
    "h_air": 75.0,               # W/m2 K, louvered fin
    "eta_0_air": 0.85,
    "d_ref": 7.0e-3,             # m, round tube
    "mass_flux": 300.0,          # kg/m2 s in the refrigerant tube
}

EVAPORATOR = {
    # Chosen so the coil operates INSIDE the quality range the L0 model
    # integrates over. At 0.030 kg/s this coil evaporates the whole
    # charge and runs past the dryout limit, i.e. it is being asked for
    # an answer in a region the model has declared it does not have.
    "m_ref": 0.075,
    "t_sat": 278.15,             # K, 5 degC evaporating
    "superheat_out": 5.0,        # K
    "m_air": 0.35,
    "t_air_in": 300.15,          # K, 27 degC
    "rh_air_in": 0.55,
    "area_air": 9.0,
    "area_ratio": 15.0,
    "h_air": 65.0,
    "eta_0_air": 0.85,
    "d_ref": 7.0e-3,
    "mass_flux": 250.0,
    "lewis_factor": 1.20,        # inside the measured 0.92-1.62 band
    "k_fin": 205.0,              # aluminium
    "fin_thickness": 1.1e-4,
    "fin_length": 8.0e-3,
    "area_fin_fraction": 0.90,
}


def _two_phase_state(fluid: str, t_sat: float, x: float, g: float,
                     d: float) -> tp.TwoPhaseState:
    sat = rf.saturation(t_sat, fluid)
    return tp.TwoPhaseState(
        quality=x, mass_flux=g, diameter=d,
        rho_l=float(sat.liquid.rho), rho_v=float(sat.vapour.rho),
        mu_l=float(sat.liquid.mu), mu_v=float(sat.vapour.mu),
        k_l=float(sat.liquid.k), cp_l=float(sat.liquid.cp),
        pr_l=float(sat.liquid.prandtl), h_fg=float(sat.h_fg),
        sigma=float(sat.surface_tension), p_reduced=float(sat.p_reduced))


def _u_air_basis(h_ref: float, spec: dict) -> float:
    """Overall U referred to the AIR area.

    Convention C3 in miniature: the refrigerant coefficient enters
    divided by the area ratio, because it acts on a smaller area. Pairing
    a coefficient with the wrong area is the transplant this project
    watches for above all others.
    """
    return 1.0 / (1.0 / (spec["eta_0_air"] * spec["h_air"])
                  + spec["area_ratio"] / h_ref)


def _single_phase_h(fluid: str, t_sat: float, spec: dict,
                    phase: str) -> float:
    """Vapour or liquid coefficient in the tube, Dittus-Boelter base."""
    sat = rf.saturation(t_sat, fluid)
    side = sat.vapour if phase == "vapour" else sat.liquid
    re = spec["mass_flux"] * spec["d_ref"] / float(side.mu)
    nu = 0.023 * re ** 0.8 * float(side.prandtl) ** 0.4
    return nu * float(side.k) / spec["d_ref"]


# --- the condenser -----------------------------------------------------------

def run_condenser(fluid: str = "R134a", spec: dict = None) -> dict:
    """Three zones: desuperheat, condense, subcool."""
    spec = dict(CONDENSER if spec is None else spec)
    sat = rf.saturation(spec["t_sat"], fluid)
    cp_v = float(sat.vapour.cp)
    cp_l = float(sat.liquid.cp)
    h_fg = float(sat.h_fg)
    m = spec["m_ref"]
    c_air = spec["m_air"] * CP_AIR

    # The condensing coefficient varies with quality, so the zone gets
    # the duty-weighted HARMONIC mean over the quality range - not the
    # arithmetic one, which would overstate it (zones_hx docstring).
    def u_of_x(x):
        st = _two_phase_state(fluid, spec["t_sat"], x, spec["mass_flux"],
                              spec["d_ref"])
        return _u_air_basis(tp.shah_condensation(st).h_conv, spec)

    tp_mean = zh.two_phase_effective_conductance(u_of_x, 0.02, 0.98)
    u_vap = _u_air_basis(_single_phase_h(fluid, spec["t_sat"], spec,
                                         "vapour"), spec)
    u_liq = _u_air_basis(_single_phase_h(fluid, spec["t_sat"], spec,
                                         "liquid"), spec)

    zones = [
        zh.Zone("desuperheat", "single_phase", m * cp_v * spec["superheat_in"],
                spec["t_sat"] + spec["superheat_in"], m * cp_v, u_vap),
        zh.Zone("condense", "two_phase", m * h_fg, spec["t_sat"], math.inf,
                tp_mean["harmonic"]),
        # The subcooling is a TARGET, so the zone carries its duty and
        # any area left over means the coil is oversized. Making it the
        # terminal zone instead - swallowing whatever remains - reported
        # 21 % of the area against a published 5-15 %, which was the
        # coil being over-surfaced rather than the split being wrong.
        zh.Zone("subcool", "single_phase", m * cp_l * spec["subcool_out"],
                spec["t_sat"], m * cp_l, u_liq),
    ]
    res = zh.solve_zones(zones, spec["area_air"], c_air, spec["t_air_in"])

    areas = [z.area for z in res["zones"]]
    total = sum(areas)
    sub = res["zones"][2]
    subcool = (spec["t_sat"] - sub.t_ref_out) if sub.area > 0 else 0.0
    h_ref = {
        "desuperheat": _single_phase_h(fluid, spec["t_sat"], spec, "vapour"),
        "condense": float(zh.two_phase_effective_conductance(
            lambda x: tp.shah_condensation(_two_phase_state(
                fluid, spec["t_sat"], x, spec["mass_flux"],
                spec["d_ref"])).h_conv, 0.02, 0.98)["harmonic"]),
        "subcool": _single_phase_h(fluid, spec["t_sat"], spec, "liquid"),
    }
    return {"fluid": fluid, "spec": spec, "result": res, "h_ref": h_ref,
            "u": {"desuperheat": u_vap, "condense": tp_mean["harmonic"],
                  "subcool": u_liq},
            "u_two_phase": tp_mean,
            "area_fractions": [a / total for a in areas],
            "duty": res["duty"], "subcool_achieved": subcool,
            "p_sat": float(sat.pressure)}


# --- the evaporator ----------------------------------------------------------

def run_evaporator(fluid: str = "R134a", spec: dict = None) -> dict:
    """A wet evaporating zone plus a dry superheat zone.

    The evaporating zone runs through `wet_surface_hx`, because on a
    dehumidifying coil the driving potential is enthalpy and not
    temperature (convention P3), and the sensible heat ratio is an
    OUTPUT of that coupling rather than an input (P4).
    """
    spec = dict(EVAPORATOR if spec is None else spec)
    sat = rf.saturation(spec["t_sat"], fluid)
    h_fg = float(sat.h_fg)
    m = spec["m_ref"]
    w_in = float(ws.humidity_ratio_from_rh(spec["t_air_in"],
                                           spec["rh_air_in"]))

    def u_of_x(x):
        st = _two_phase_state(fluid, spec["t_sat"], x, spec["mass_flux"],
                              spec["d_ref"])
        # Boiling: Chen without a nucleate contribution at L0, since the
        # wall superheat is itself an outcome. The convective branch is
        # what the quality sweep is about.
        f, _ = tp.chen_factors(st)
        re_l = st.mass_flux * (1 - x) * st.diameter / st.mu_l
        h_l = 0.023 * re_l ** 0.8 * st.pr_l ** 0.4 * st.k_l / st.diameter
        return f * h_l

    # DRYOUT IS NOT MODELLED AT L0, so the integration stops before it.
    # Past roughly x = 0.8 the liquid film breaks down, the convective
    # branch collapses and the Dittus-Boelter base is being evaluated on
    # a liquid Reynolds number of a few hundred - far below its range.
    # Integrating harmonically through that region let the collapsed end
    # dominate the mean and dragged the coefficient down about sixfold,
    # which in turn put the surface above its dew point and reported a
    # DRY evaporator. The limit is declared rather than papered over.
    x_dryout = spec.get("x_dryout", 0.80)
    h_tp = zh.two_phase_effective_conductance(u_of_x, 0.20, x_dryout)

    wet = ws.dehumidifying_coil(
        t_air=spec["t_air_in"], w_air=w_in, t_refrigerant=spec["t_sat"],
        area_air=spec["area_air"], h_conv_air=spec["h_air"],
        # THE AREA PAIRING, and it is the archetype this project watches
        # for. `resistance_cold_side` is a TOTAL resistance in K/W -
        # `R_wall + 1/(eta_i h_i A_i)` - while the air side is passed as
        # a coefficient AND an area separately. Handing it a per-unit-area
        # resistance instead, as the first version did, inflated the
        # refrigerant-side resistance by the refrigerant area and put the
        # surface at 21 degC: above the dew point, so the model reported a
        # DRY evaporator and the whole wet-surface path went untested. It
        # is the same class of error that cost Phy-CT 45 % in mass flow -
        # a coefficient paired with the wrong area - and it fails quietly
        # both times.
        resistance_cold_side=1.0 / (
            h_tp["harmonic"] * spec["area_air"] / spec["area_ratio"]),
        lewis_factor=spec["lewis_factor"], k_fin=spec["k_fin"],
        fin_thickness=spec["fin_thickness"], fin_length=spec["fin_length"],
        area_fin_fraction=spec["area_fin_fraction"])

    x_out = min(1.0, spec.get("x_in", 0.20) + wet.duty / (m * h_fg))
    # CONSISTENCY, checked rather than assumed: if the coil drives the
    # refrigerant past the dryout quality, the two-phase coefficient it
    # was given was averaged over a range the refrigerant never occupies,
    # and the answer is outside the model's declared domain.
    within_domain = x_out <= x_dryout + 1e-9
    return {"fluid": fluid, "spec": spec, "wet": wet,
            "h_two_phase": h_tp, "duty": wet.duty, "shr": wet.shr,
            "quality_out": x_out, "x_dryout": x_dryout,
            "within_domain": within_domain,
            "p_sat": float(sat.pressure), "w_in": w_in}


# --- H7: the drop-in comparison ----------------------------------------------

#: The published observables of the R134a -> R1234yf drop-in studies.
#: Relative, which is why they can be scored without an oracle.
H7_PUBLISHED = {
    "capacity": ("R134a higher", 12.4),
    "evaporating_pressure": ("R1234yf higher", None),
    "microchannel_narrows_gap": ("gap reduces", None),
    "cop": ("R134a higher by 9 %", None),          # needs the cycle
    "superheat_subcool": ("R1234yf higher", None),  # needs the cycle
}


def dropin_comparison() -> dict:
    """Same geometry, two fluids, one set of constants."""
    ev = {f: run_evaporator(f) for f in ("R134a", "R1234yf")}
    cd = {f: run_condenser(f) for f in ("R134a", "R1234yf")}

    cap_gap = 100.0 * (ev["R134a"]["duty"] / ev["R1234yf"]["duty"] - 1.0)
    p_gap = 100.0 * (ev["R1234yf"]["p_sat"] / ev["R134a"]["p_sat"] - 1.0)

    # Observable 5: the SAME comparison on a microchannel geometry. A
    # smaller hydraulic diameter at the same mass flux raises both
    # coefficients, and the published result is that the gap between the
    # fluids narrows.
    micro = dict(EVAPORATOR)
    micro.update(d_ref=1.2e-3, mass_flux=200.0, area_ratio=9.0)
    ev_micro = {f: run_evaporator(f, micro) for f in ("R134a", "R1234yf")}
    cap_gap_micro = 100.0 * (
        ev_micro["R134a"]["duty"] / ev_micro["R1234yf"]["duty"] - 1.0)

    return {"evaporator": ev, "condenser": cd, "micro": ev_micro,
            "capacity_gap_pct": cap_gap,
            "pressure_gap_pct": p_gap,
            "capacity_gap_micro_pct": cap_gap_micro,
            "observables": {
                "capacity": {"model_pct": cap_gap, "published_pct": 12.4,
                             "sign_ok": cap_gap > 0.0},
                "evaporating_pressure": {"model_pct": p_gap,
                                         "sign_ok": p_gap > 0.0},
                "microchannel_narrows_gap": {
                    "model_round": cap_gap, "model_micro": cap_gap_micro,
                    "sign_ok": abs(cap_gap_micro) < abs(cap_gap)},
            }}


def main() -> int:
    print("HX-7 - the air-conditioning pair, condenser and evaporator")
    print("=" * 74)

    cd = run_condenser("R134a")
    fr = cd["area_fractions"]
    names = [z.zone.name for z in cd["result"]["zones"]]
    print("\nCONDENSER (R134a, 50 degC condensing, air at 35 degC)")
    print(f"  duty {cd['duty']/1e3:.2f} kW over "
          f"{cd['spec']['area_air']:.1f} m2 of air-side area")
    for n, f, z in zip(names, fr, cd["result"]["zones"]):
        print(f"    {n:14s} {100*f:5.1f} % of area, "
              f"U {z.zone.u_mean:6.1f} W/m2K, duty {z.duty/1e3:6.2f} kW")
    print(f"  published area split: desuperheat 5-15 %, condensation "
          f"70-85 %, subcool 5-15 %")
    ok_split = (0.05 <= fr[0] <= 0.15 and 0.70 <= fr[1] <= 0.85
                and 0.05 <= fr[2] <= 0.15)
    print(f"  -> {'MATCHES' if ok_split else 'OUTSIDE'} the published split")
    rel_u = cd["u"]["condense"] / cd["u"]["desuperheat"]
    rel_h = cd["h_ref"]["condense"] / cd["h_ref"]["desuperheat"]
    print(f"  refrigerant-side h: condensing is {rel_h:.1f}x the "
          f"desuperheating one (report 07 says about 10x)")
    print(f"  overall U: only {rel_u:.1f}x, because the air side is in "
          f"series and dominates - the same physics, referred to the "
          f"other area")
    tpm = cd["u_two_phase"]
    print(f"  quality averaging: harmonic {tpm['harmonic']:.1f} vs "
          f"arithmetic {tpm['arithmetic']:.1f} W/m2K "
          f"({100*(tpm['arithmetic']/tpm['harmonic']-1):.1f} % if averaged "
          f"the wrong way)")

    ev = run_evaporator("R134a")
    w = ev["wet"]
    print("\nEVAPORATOR (R134a, 5 degC evaporating, air 27 degC / 55 % RH)")
    print(f"  duty {ev['duty']/1e3:.2f} kW, surface {w.regime}, "
          f"T_surface {w.t_surface - 273.15:.2f} degC")
    print(f"  SHR {w.shr:.3f} (an OUTPUT, convention P4), latent fraction "
          f"{w.latent_fraction:.3f}")
    print(f"  fin efficiency wet {w.eta_0_wet:.4f} against dry "
          f"{w.eta_0_dry:.4f} - a {100*(w.eta_0_dry-w.eta_0_wet):.1f} point "
          f"penalty the dry value would have hidden")
    print(f"  condensate {1e3*w.condensate_rate:.2f} g/s, quality "
          f"{ev['spec'].get('x_in', 0.20):.2f} -> {ev['quality_out']:.3f} "
          f"(dryout limit {ev['x_dryout']:.2f}) - "
          f"{'inside' if ev['within_domain'] else 'OUTSIDE'} the declared "
          f"domain")

    print("\nH7 - the drop-in comparison, one set of constants")
    print("-" * 74)
    d = dropin_comparison()
    o = d["observables"]
    print(f"  1. cooling capacity      model R134a "
          f"{o['capacity']['model_pct']:+.1f} %   published +12.4 %   "
          f"sign {'OK' if o['capacity']['sign_ok'] else 'WRONG'}")
    print(f"  2. evaporating pressure  model R1234yf "
          f"{o['evaporating_pressure']['model_pct']:+.1f} %   published "
          f"'R1234yf higher'   "
          f"sign {'OK' if o['evaporating_pressure']['sign_ok'] else 'WRONG'}")
    print(f"  3. microchannel gap      round tube "
          f"{o['microchannel_narrows_gap']['model_round']:+.1f} % -> "
          f"microchannel "
          f"{o['microchannel_narrows_gap']['model_micro']:+.1f} %   "
          f"published 'narrows'   "
          f"sign "
          f"{'OK' if o['microchannel_narrows_gap']['sign_ok'] else 'WRONG'}")
    print(f"  4. system COP            NOT REACHABLE from a coil model - "
          f"it is a property of the loop")
    print(f"  5. superheat/subcooling  NOT REACHABLE from a coil model - "
          f"set by the expansion device")
    n_ok = sum(1 for k in ("capacity", "evaporating_pressure",
                           "microchannel_narrows_gap")
               if o[k]["sign_ok"])
    print(f"\n  H7 PARTIAL: {n_ok}/3 reachable observables reproduced in "
          f"sign, 2 of 5 need the cycle.")
    print("  H6 (absolute capacity) stays BLOCKED: it needs EVAP-COND or")
    print("  HPDM to be run, and neither oracle has been. Codes agreeing")
    print("  would be evidence about the codes in any case, never about")
    print("  the world - which is why HX-7 is labelled oracle_agreement.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
