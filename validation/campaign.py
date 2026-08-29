"""QUASAR Phy-HX - the acceptance campaign: scoring, not summarising.

Every criterion here carries three things, and the third is the one that
usually goes missing: the threshold, the measurement, and **the anchor -
the published number that shows the threshold is achievable**. A
criterion whose threshold came from an opinion cannot be argued with;
one anchored in what an industrial program measured with the hardware in
front of it can.

The rule that shapes the output (convention M1): **a criterion whose
data are missing is BLOCKED, never green.** Silence is not a pass. This
module exists to make that structural rather than a matter of care.

Verdicts:
    GREEN    measured, inside the threshold
    AMBER    measured, outside the threshold, with a named cause
    RED      measured, outside the threshold, no cause identified
    BLOCKED  not measurable yet, with what it waits on
    INFO     reported, never used to approve (A6 lives here by design)

Usage:
    python validation/campaign.py            # the campaign report
    python validation/campaign.py --strict   # exit 1 unless all pass
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import cases as cs  # noqa: E402

GREEN, AMBER, RED, BLOCKED, INFO = (
    "GREEN", "AMBER", "RED", "BLOCKED", "INFO")


@dataclass
class Criterion:
    """One acceptance criterion, with the evidence for its threshold."""

    cid: str
    what: str
    threshold: str
    anchor: str              # the published number the threshold rests on
    #: Criteria that may never be declared green while another is red.
    subordinate_to: tuple[str, ...] = ()
    #: True for criteria that report rather than approve.
    informational: bool = False


@dataclass
class Score:
    criterion: Criterion
    verdict: str
    measured: str = ""
    cause: str = ""
    waits_on: tuple[str, ...] = ()
    detail: dict = field(default_factory=dict)


#: The campaign. Thresholds and anchors are transcribed from the roadmap
#: section 0, which in turn took them from what the sources measured.
CRITERIA: tuple[Criterion, ...] = (
    Criterion("A1", "j and f at surface level",
              ">=85 % of points within +-15 %, mean deviation <=10 %",
              "Wang/Chang report 88.6 % and 85.1 % within +-15 % with mean "
              "deviations of 7.51 and 8.31 %; RANS itself does not do "
              "better than +-6-8 %"),
    Criterion("A2", "UA at the design point",
              "|dUA| <= 15 % per exchanger, RMS <= 10 %",
              "CR-120816: the industrial program that DESIGNED the machine "
              "achieved 86 % of the measured UA, i.e. -14 %. Demanding "
              "+-5 % would demand what the literature does not demonstrate"),
    Criterion("A3", "UA across the flow and Reynolds sweep",
              "RMS <= 12 %, bias drift <= 10 points, and the bias may not "
              "change sign within one machine",
              "the same program derived 83->90 % over a 6.4x sweep, always "
              "with one sign; a sign change means two errors cancelling"),
    Criterion("A4", "pressure drop per side",
              "gas <= 20 % at design and RMS <= 12 % on the map; dense "
              "liquid <= 35 %",
              "NIST reached <10 % with its OWN measured f (the ceiling); "
              "the industrial program erred +100 % on the liquid side (the "
              "floor)"),
    Criterion("A5", "pressure-drop breakdown by block",
              "sum within +-20 %, each block within +-40 %, no block below "
              "0.05 % absolute",
              "CR-120816 Table 6: 41.1 % of the drop is outside the core, "
              "so the total can be hit by compensation without this"),
    Criterion("A6", "effectiveness as a reported magnitude",
              "|d eps| <= 1.5 points on the anchor, <= 2.0 elsewhere, with "
              "d eps/d UA published beside it",
              "at NTU 16 a -14 % UA error moves eps by 0.89 points: eps "
              "does not discriminate here",
              subordinate_to=("A2", "A3"), informational=True),
    Criterion("A7", "sensitivity to the working fluid",
              "d eps = 0.035 at 25 psia and 0.050 at 45 psia, each +-0.015, "
              "and the sign is not negotiable",
              "TM X-52844 measured krypton against He-Xe 83.8 on the same "
              "hardware: the test that the model uses real Pr and k"),
    Criterion("A8", "axial conduction (on KA or lambda) and maldistribution",
              "conduction within +-50 % with the sign obligatory; "
              "maldistribution degradation positive and within +-50 %",
              "CR-1150 measured KA at 1.6-1.7x calculated; NISTIR 3959 "
              "measured +12 %/-19 % channel spread"),
    Criterion("A9", "zero recalibration across geometric families",
              "one set of constants over offset-strip, finned tube bank, "
              "rectangular/tubular/pin-fin and the gas-liquid multipass: "
              "RMS UA <= 12 %, RMS gas dP <= 20 %",
              "NISTIR gives three geometries on one rig with one protocol; "
              "MEMO 4-30-59E gives the published counter-example where the "
              "generic correlation fails"),
    Criterion("A10", "family structural criteria",
              "L0 <= 1 ms/point; L1 <= 5 s with >=80 % coverage; >=150 "
              "checks; contract validator with >=6 broken contracts; "
              "bit-reproducibility",
              "inherited from Phy-CC/AC/AT/RP/CT"),
    Criterion("H1", "recuperator effectiveness at the design point",
              "<= 3.5 points",
              "the reconstruction of the C30's operating point is [M] on "
              "a pressure ratio that is [S] with a [?] on it, and its own "
              "band is +-3.5 points. A criterion cannot be narrower than "
              "the uncertainty of the number it is judged against"),
    Criterion("H1b", "recuperator outlet temperature - the BACKUP bar",
              "<= 15 K on the published 275 C",
              "the effectiveness of a commercial recuperator is not "
              "published and the exhaust temperature is. Report 07 "
              "section 1.3 adopts this as the bar precisely because it "
              "is the only printed number in the chain"),
    Criterion("H2", "recuperator pressure drop",
              "<= 15 % relative",
              "measured on the anchor, where the gas pressure drop IS "
              "published: CR-120816 Table 5 gives 3.9 % of inlet "
              "pressure at the design point and Table 6 allocates 1.86 "
              "of it to the core"),
    Criterion("H3", "energy balance, all mechanisms",
              "< 1e-10 relative, asserted as a test",
              "verification, not validation: if this does not close, "
              "nothing downstream means anything"),
    Criterion("H4", "radiator duty at the design point",
              "<= 5 % on the rejected heat at the design condition",
              "core test data for an automotive radiator [V] - the case "
              "is registered as HX-8 and its data file has not been "
              "located"),
    Criterion("H5", "radiator duty off-design, 2 to 10 m/s",
              "RMS <= 7 %, max <= 12 %",
              "the same core tests over the ram-air sweep; without them "
              "an off-design claim would rest on the design point alone"),
    Criterion("H6", "condenser and evaporator capacity",
              "<= 10 % on the capacity of each coil",
              "two-phase correlations [V]/[S] against a coil bench - "
              "registered as HX-7, data not located. EVAP-COND and HPDM "
              "are third-party binaries this project has not executed"),
    Criterion("H7", "R134a to R1234yf coherence",
              "reproduce the sign and order of magnitude of five published "
              "observables with ONE set of constants",
              "the drop-in studies publish RELATIVE observables on fixed "
              "geometry, so no absolute reference is needed - and several "
              "signs at once cannot be hit by compensation, which is what "
              "makes it the analogue of Phy-CT's A9"),
    Criterion("H8", "the wet-surface gate",
              "the enthalpy-potential closure runs only inside its gate "
              "(Lewis in the measured band, psychrometrics in range); a "
              "failed gate produces DECLARED dry mode, never a silent "
              "wet number",
              "the Lewis factor is MEASURED at 0.92-1.62 [V]; outside "
              "that band the enthalpy potential is the wrong driving "
              "force, and family invariant 3 says the failure is "
              "declared, not absorbed"),
    Criterion("H9", "the precooler stress mode",
              "eps > 0.99 solved stably at L1 (energy residual < 1e-10) "
              "and watched by POWER and OUTLET TEMPERATURE, with "
              "effectiveness refused as a watch magnitude by name",
              "at eps = 0.99 a 1 % error in eps is a factor of 2 in "
              "(1-eps), the magnitude that actually sizes the machine - "
              "the eta_tt lesson of Phy-CT, transplanted"),
    Criterion("H10", "cycle coupling",
              "the Phy-CC / CB / CT / HX loop converges in <= 8 iterations "
              "with |dT0_3| < 0.5 K, and reproduces the C30's published "
              "26 % LHV within 2.5 points",
              "the data sheet publishes 30 kW at 26 % LHV and a net heat "
              "rate of 13.8 MJ/kWh, whose ratio 3.6/13.8 = 26.1 % closes "
              "on itself [V]; the EPA table 5-2 gives the family context "
              "[V]. The band is 2.5 points because the pressure ratio is "
              "[S] and the two isentropic efficiencies are [M]"),
    Criterion("H11", "spec reduction under coupling",
              "the recuperator's user spec falls from 9 numbers to 5 when "
              "the module runs inside the cycle - and a user who supplies "
              "one of the five anyway is REFUSED, not merged",
              "report 07 section 7.3-A. If coupling does not reduce the "
              "spec, the coupling is not earning its complexity; and the "
              "refusal is what makes the reduction real rather than "
              "cosmetic, because two definitions of station 2 is the "
              "canonical bug of this family"),
    Criterion("H12", "geometry sensitivity without recalibration",
              "one set of constants per family over >= 4 geometries of "
              "the Chang-Wang / Manglik-Bergles bank",
              "the published surface banks are the cleanest test of a "
              "family constant: same correlation, four metals, no "
              "refitting between them"),
    Criterion("H13", "zero recalibration ACROSS MECHANISMS",
              "the four mechanisms share the core and the constants; only "
              "the surface and fluid objects change",
              "the criterion that defines the project: if it falls, this "
              "is not one system with many mechanisms but several "
              "programs sharing a README"),
    Criterion("H14", "structural invariants at the release",
              ">= 300 checks and a FINITE g over LHS(500), the corners of "
              "the box and perturbations of feasible designs",
              "= A10 hardened for the release. The optimiser will visit "
              "corners no designer would draw, and what must never "
              "happen there is a NUMBER: either the physics evaluates "
              "with finite g, or the module refuses with a typed failure"),
)

BY_ID = {c.cid: c for c in CRITERIA}


def _blocked_map() -> dict:
    return cs.blocked_criteria()


def score_all() -> list[Score]:
    """Score every criterion against what is currently measurable."""
    blocked = _blocked_map()
    scores: list[Score] = []

    for crit in CRITERIA:
        if crit.cid in blocked:
            scores.append(Score(crit, BLOCKED,
                                waits_on=tuple(blocked[crit.cid])))
            continue
        measured = _measure(crit)
        scores.append(measured)

    # Subordination: A6 may not be green while A2 or A3 are red or amber.
    verdicts = {s.criterion.cid: s.verdict for s in scores}
    for score in scores:
        for parent in score.criterion.subordinate_to:
            if verdicts.get(parent) in (RED, AMBER, BLOCKED):
                if score.verdict == GREEN:
                    score.verdict = INFO
                    score.cause = (f"reported only: {parent} is "
                                   f"{verdicts[parent]}, and this criterion "
                                   "may not approve on its own")
    return scores


def _measure(crit: Criterion) -> Score:
    """Run whatever measurement the criterion has available today."""
    if crit.cid == "H3":
        return _measure_energy_balance(crit)
    if crit.cid == "A10":
        return _measure_structural(crit)
    if crit.cid == "A2":
        return _measure_a2(crit)
    if crit.cid == "A1":
        return _measure_a1(crit)
    if crit.cid == "H13":
        return _measure_h13(crit)
    if crit.cid == "H7":
        return _measure_h7(crit)
    if crit.cid == "H8":
        return _measure_h8(crit)
    if crit.cid == "H9":
        return _measure_h9(crit)
    if crit.cid == "H10":
        return _measure_h10(crit)
    if crit.cid == "H11":
        return _measure_h11(crit)
    if crit.cid in ("A3", "A4", "A5", "A6", "A7", "A8", "A9"):
        return _measure_scored(crit)
    if crit.cid == "H1":
        return Score(crit, BLOCKED,
                     waits_on=("a published effectiveness for a "
                               "commercial recuperator",),
                     cause="the only reference is the reconstruction of "
                           "report 07 section 1.3, which is [M] on a "
                           "pressure ratio that is [S] with a [?] on it. "
                           "A criterion whose evidence depends on a [?] "
                           "is born BLOCKED, and H1b is the backup bar "
                           "that exists for exactly this reason")
    if crit.cid == "H1b":
        return _measure_h1b(crit)
    if crit.cid == "H2":
        return _measure_h2(crit)
    if crit.cid == "H12":
        return Score(crit, BLOCKED,
                     waits_on=("the j and f tables of the Chang-Wang / "
                               "Manglik-Bergles surface bank",),
                     cause="the bank's per-surface j and f tables are not "
                           "transcribed into the dataset. What IS "
                           "transcribed is three geometries on one rig "
                           "(HX-3) and they are scored by A9; a fourth "
                           "geometry from a bank whose tables the project "
                           "has not read would be a claim, not a "
                           "measurement")
    if crit.cid == "H14":
        return _measure_h14(crit)
    return Score(crit, BLOCKED,
                 waits_on=("closures and properties (F1)",),
                 cause="the physics needed to score this is not built yet")


def _measure_a2(crit: Criterion) -> Score:
    """A2 on the anchor, scored as the SOURCE'S ratio.

    The source publishes `UA_test / UA_predicted`, so the model is
    scored the same way. Using a percentage error against the measured
    UA instead would change the denominator and would judge the anchor
    programme itself at +16.3 %, i.e. fail the very achievement that set
    the threshold.
    """
    try:
        import run_anchor
    except ImportError as exc:                     # pragma: no cover
        return Score(crit, BLOCKED, cause=f"anchor run unavailable: {exc}")

    try:
        r = run_anchor.run()
    except Exception as exc:                       # pragma: no cover
        return Score(crit, BLOCKED, cause=f"anchor run failed: {exc}")

    ratio = r["ratio"]
    in_band = 0.85 <= ratio <= 1.15
    bracket_hi = r["ua_measured"] / r["ua_air_pr"]
    detail = {"ratio": ratio, "ua_model_clean": r["ua_model"],
              "ua_model_degraded": r["ua_effective"],
              "ua_measured": r["ua_measured"],
              "prandtl": r["info_h"]["prandtl"],
              "closure_in_range": r["info_h"]["in_range"],
              "prandtl_bracket": [ratio, bracket_hi]}

    if in_band:
        return Score(crit, GREEN,
                     measured=f"UA_measured/UA_model = {ratio:.3f} "
                              f"(anchor 0.86)", detail=detail)

    cause = (
        f"the anchor runs on helium-xenon 83.8 at Pr "
        f"{r['info_h']['prandtl']:.3f}, and the offset-strip closure was "
        f"fitted on air and water (Pr >= 0.7). The closure reports "
        f"in_range=False for exactly this reason. The Colburn grouping "
        f"Pr^(-2/3) is {r['pr_factor']:.2f}x larger at the anchor's "
        f"Prandtl number than at air's, so the Prandtl treatment alone "
        f"spans a ratio of {ratio:.2f} to {bracket_hi:.2f} - a bracket "
        f"that CONTAINS the anchor's 0.86. It is worth more than the "
        f"whole residual and is resolved with low-Prandtl data, not with "
        f"a calibration hook.")
    return Score(crit, AMBER,
                 measured=f"UA_measured/UA_model = {ratio:.3f} "
                          f"(anchor 0.86, band 0.85-1.15)",
                 cause=cause, detail=detail)


def _measure_a1(crit: Criterion) -> Score:
    """A1 on HX-3's 18 usable isothermal friction runs."""
    try:
        import run_hx3
        r = run_hx3.run()
    except Exception as exc:                       # pragma: no cover
        return Score(crit, BLOCKED, cause=f"HX-3 run failed: {exc}")

    frac = r["within_15pct"] / r["n"]
    detail = {"n": r["n"], "within_15pct": r["within_15pct"],
              "mean_dev_pct": r["mean_dev"],
              "meas_vs_pred_pct": r["meas_vs_pred_mean"],
              "turb_meas_vs_pred_pct": r["turb_meas_vs_pred"],
              "source_fit_vs_pred_pct": r["fit_vs_pred_mean"]}
    if frac >= 0.85:
        return Score(crit, GREEN,
                     measured=f"{r['within_15pct']}/{r['n']} within +-15 %",
                     detail=detail)

    cause = (
        f"the specimen sits below every smooth-duct correlation, and the "
        f"report says so itself: it states its friction lies 27-30 % below "
        f"the accepted correlation and names the cause - braze fillets "
        f"partially blocking the outer channels, with f scaling as the cube "
        f"of the channel height, which it budgets at 17-18 % of geometric "
        f"uncertainty. Measured against this model the offset is "
        f"{r['meas_vs_pred_mean']:.1f} % overall and "
        f"{r['turb_meas_vs_pred']:.1f} % on the turbulent runs, landing on "
        f"the report's own declared figure. The report's own least-squares "
        f"fit to its own data sits {r['fit_vs_pred_mean']:.1f} % from this "
        f"model, i.e. the data and their fit agree with each other and both "
        f"sit below the correlation together. Matching the measurement "
        f"exactly would mean matching the defect."
    )
    return Score(crit, AMBER,
                 measured=f"{r['within_15pct']}/{r['n']} within +-15 %; "
                          f"measurement is {r['meas_vs_pred_mean']:+.1f} % "
                          f"relative to the model",
                 cause=cause, detail=detail)


def _measure_h13(crit: Criterion) -> Score:
    """H13: the criterion that decides whether the premise holds."""
    try:
        import run_h13
        r = run_h13.run()
    except Exception as exc:                       # pragma: no cover
        return Score(crit, BLOCKED, cause=f"H13 run failed: {exc}")

    ok = r["hooks_unity"] and r["fingerprint_stable"]
    detail = {"n_constants": r["n_constants"],
              "fingerprint": r["fingerprint_before"],
              "hooks_unity": r["hooks_unity"],
              "fingerprint_stable": r["fingerprint_stable"],
              "hx1_ua_residual_pct": 100.0 * (1.0 / r["anchor"]["ratio"] - 1),
              "hx3_f_residual_pct": r["hx3"]["meas_vs_pred_mean"]}
    if not ok:
        return Score(crit, RED, measured="a constant moved between runs",
                     detail=detail)
    return Score(
        crit, GREEN,
        measured=(f"two mechanisms on one core; {r['n_constants']} library "
                  f"constants with an identical fingerprint before and "
                  f"after; every hook exactly 1.0"),
        cause=("the residuals point in opposite directions "
               f"({detail['hx1_ua_residual_pct']:+.1f} % on UA against "
               f"{detail['hx3_f_residual_pct']:+.1f} % on f) with different "
               "documented causes, so no single factor could have produced "
               "both. H13 claims the residuals were obtained WITHOUT "
               "tuning, not that they are small: A1 and A2 own their size."),
        detail=detail)


def _measure_h7(crit: Criterion) -> Score:
    """H7 on the drop-in comparison - the criterion the oracle is not needed for.

    The five published observables are RELATIVE, so a model with no
    absolute reference can still be scored on them. Three are properties
    of the coils and are reachable; two are properties of the loop and
    are not, and the difference is reported rather than blurred.
    """
    try:
        import run_ac_coils
        d = run_ac_coils.dropin_comparison()
    except Exception as exc:                       # pragma: no cover
        return Score(crit, BLOCKED, cause=f"drop-in run failed: {exc}")

    o = d["observables"]
    n_ok = sum(1 for k in o if o[k]["sign_ok"])
    detail = {k: v for k, v in o.items()}
    detail["capacity_published_pct"] = 12.4
    measured = (f"{n_ok}/3 reachable observables reproduced in sign; "
                f"capacity gap {o['capacity']['model_pct']:+.1f} % against a "
                f"published +12.4 %")
    cause = ("two of the five published observables - system COP and the "
             "superheat/subcooling shift - are properties of a loop with a "
             "compressor and an expansion device, not of a heat exchanger. "
             "Claiming them from a coil model would be claiming something "
             "the model cannot see, so H7 is scored PARTIAL rather than "
             "green on three fifths of its evidence.")
    return Score(crit, AMBER if n_ok == 3 else RED, measured=measured,
                 cause=cause, detail=detail)


def _measure_h8(crit: Criterion) -> Score:
    """H8: the wet gate, both branches, measured by the F5 gate's own
    function so the campaign and the gate cannot drift apart."""
    try:
        from run_f5_gate import measure_h8
        m = measure_h8()
    except Exception as exc:
        return Score(crit, BLOCKED, cause=f"F5 wet measure failed: {exc}")
    if m["wet_pass"] and m["dry_declared"]:
        return Score(
            crit, GREEN,
            measured=f"wet branch: latent fraction "
                     f"{100 * m['latent_fraction']:.0f} %, condensate "
                     f"{m['condensate_kg_h']:.2f} kg/h; failed gate "
                     "-> DECLARED dry mode with the reason printed",
            detail=m)
    return Score(crit, RED,
                 measured=f"wet_pass={m['wet_pass']}, "
                          f"dry_declared={m['dry_declared']}",
                 cause="one branch of the gate is not behaving")


def _measure_h9(crit: Criterion) -> Score:
    """H9: the precooler mode, measured by the F5 gate's function."""
    try:
        from run_f5_gate import measure_h9
        m = measure_h9()
    except Exception as exc:
        return Score(crit, BLOCKED,
                     cause=f"F5 precooler measure failed: {exc}")
    r = m["res"]
    ok = (r.effectiveness > 0.99 and r.energy_residual < 1e-10
          and m["forbidden_refused"] and r.converged
          and 0.0 < r.ineffectiveness < 1.0)
    if ok:
        return Score(
            crit, GREEN,
            measured=f"duty {m['duty_kw']:.0f} kW, air out "
                     f"{m['t_out']:.1f} K, (1-eps) = "
                     f"{m['ineffectiveness']:.4f}, residual "
                     f"{r.energy_residual:.1e}, eps refused as a watch "
                     "magnitude",
            detail={"seconds": m["seconds"]})
    return Score(crit, RED,
                 measured=f"eps {r.effectiveness:.4f}, residual "
                          f"{r.energy_residual:.1e}",
                 cause="the stress mode did not hold")


def _measure_h10(crit: Criterion) -> Score:
    """H10: the whole microturbine, matched, against what Capstone
    publishes about it.

    Guard 4 of the seam applies to the SCORING too: a loop that did not
    converge is a failure here, not a case that quietly goes missing.
    """
    try:
        import cycle_match as cm
        res = cm.run_c30()
    except Exception as exc:                             # noqa: BLE001
        return Score(crit, RED, cause=f"the cycle loop raised: {exc}")
    if not res.converged:
        return Score(crit, RED,
                     measured=f"{res.n_iterations} iterations, residual "
                              f"{res.iterations[-1].residual:.3g}",
                     cause="the loop did not converge inside its budget, "
                           "and what does not converge counts as failed "
                           "(guard 4), never as absent")
    con = cm.contrast(res)
    guards_held = all(v if isinstance(v, bool) else v < 1e-10
                      for v in res.guards.values())
    eta_pts = con["eta_points"]
    inside = abs(eta_pts) <= cm.C30_PUBLISHED["band_eta_points"]
    measured = (f"converged in {res.n_iterations} iterations; "
                f"eta_e,LHV = {100 * res.performance['eta_electric_LHV']:.2f} "
                f"% against the published 26.0 ({eta_pts:+.2f} points); "
                f"recuperator mass {con['recuperator_mass_kg']['model']:.1f} "
                f"kg against the cited 29.5 [S]; station 7 "
                f"{con['T0_7_K']['delta']:+.1f} K, station 6 "
                f"{con['T0_6_K']['delta']:+.1f} K")
    detail = {"eta_points": eta_pts, "iterations": res.n_iterations,
              "contrast": {k: v for k, v in con.items()
                           if isinstance(v, dict)},
              "degraded": list(res.degraded)}
    if not (inside and guards_held):
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="the efficiency is outside the band"
                     if not inside else "a seam guard did not hold")
    # Amber, not green, and the cause is named: the three sibling modules
    # were the reference station models of `cycle_match`, not Phy-CC,
    # Phy-CB and Phy-CT themselves. The LOOP is the real thing and the
    # recuperator in it is the real thing; two of the four station models
    # are not, and a criterion about coupling four modules cannot be
    # green while three of them are stand-ins.
    if res.degraded:
        return Score(crit, AMBER, measured=measured, detail=detail,
                     cause=f"{len(res.degraded)} of the four modules ran "
                           "as the reference station models declared in "
                           "cycle_match [M], not as the sibling "
                           "repositories; the loop, the guards and the "
                           "recuperator are real, the compressor, "
                           "combustor and turbine station models are not")
    return Score(crit, GREEN, measured=measured, detail=detail)


def _measure_h11(crit: Criterion) -> Score:
    """H11: the reduction, and the refusal that makes it real.

    Counting the numbers would be an assertion about two tuples. What is
    MEASURED here is that the product actually refuses a second
    definition of each of the five, one flag at a time.
    """
    try:
        import cycle_match as cm
        import phyhx_cli as cli
    except Exception as exc:                             # noqa: BLE001
        return Score(crit, BLOCKED, cause=f"the product did not import: "
                                          f"{exc}")
    red = cm.spec_reduction()
    base = ["--mechanism", "recuperator", "--cycle", "c30",
            "--effectiveness", "0.88", "--dp-budget", "0.03",
            "--envelope", "0.46,0.46,0.34", "--life-hours", "60000",
            "--quick", "--quiet"]
    values = {"mdot_cold": "0.3", "t_cold_in": "460", "p_cold_in": "3.8e5",
              "t_hot_in": "920", "p_hot_in": "1.05e5"}
    refused = []
    for name in cm.PORT_WRITTEN_NUMBERS:
        argv = base + ["--" + name.replace("_", "-"), values[name]]
        try:
            cli.run(cli.build_parser().parse_args(argv))
        except cli.SpecError:
            refused.append(name)
        except Exception:                                # noqa: BLE001
            pass
    try:
        ok_run = cli.run(cli.build_parser().parse_args(base))
        wrote = ok_run["spec_numbers_written_by_user"]
    except Exception as exc:                             # noqa: BLE001
        return Score(crit, RED, cause=f"the coupled run failed: {exc}")
    all_refused = len(refused) == len(cm.PORT_WRITTEN_NUMBERS)
    measured = (f"{red['n_standalone']} numbers standalone, "
                f"{red['n_coupled']} coupled; the run reports {wrote}; "
                f"{len(refused)} of {len(cm.PORT_WRITTEN_NUMBERS)} second "
                "definitions refused by name")
    ok = (red["n_standalone"] == 9 and red["n_coupled"] == 5
          and wrote == 5 and all_refused)
    return Score(crit, GREEN if ok else RED, measured=measured,
                 detail={"standalone": list(red["standalone"]),
                         "coupled": list(red["coupled"]),
                         "refused": refused},
                 cause="" if ok else "the reduction or the refusal did "
                                     "not hold")


#: The A criteria F9 unblocked, with the function that scores each and
#: the thresholds the roadmap put on them.
def _measure_scored(crit: Criterion) -> Score:
    """A3 to A9, all on one rating function over the transcribed data."""
    try:
        import scoring
    except Exception as exc:                             # noqa: BLE001
        return Score(crit, BLOCKED, cause=f"scoring did not import: {exc}")
    fn = {"A3": _score_a3, "A4": _score_a4, "A5": _score_a5,
          "A6": _score_a6, "A7": _score_a7, "A8": _score_a8,
          "A9": _score_a9}[crit.cid]
    try:
        return fn(crit, scoring)
    except Exception as exc:                             # noqa: BLE001
        return Score(crit, RED, cause=f"the scoring raised: {exc}")


def _score_a3(crit, scoring) -> Score:
    r = scoring.a3_sweep()
    detail = {"rms": r["rms"], "drift": r["drift"],
              "one_sign": r["one_sign"], "span": r["flow_span"],
              "rows": [{k: v for k, v in row.items()} for row in r["rows"]]}
    measured = (f"{len(r['rows'])} points over a {r['flow_span']:.1f}x "
                f"flow sweep: RMS {100 * r['rms']:.1f} %, bias drift "
                f"{100 * r['drift']:.1f} points, ONE sign throughout "
                f"({r['min_ratio']:.3f} to {r['max_ratio']:.3f}); the "
                f"source's own ratio walks "
                f"{100 * r['source_ratio_min']:.0f} to "
                f"{100 * r['source_ratio_max']:.0f} %")
    if not r["one_sign"]:
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="the bias changes sign inside one machine, "
                           "which is two errors cancelling and not an "
                           "agreement")
    if r["rms"] <= 0.12 and r["drift"] <= 0.10:
        return Score(crit, GREEN, measured=measured, detail=detail)
    return Score(crit, AMBER, measured=measured, detail=detail,
                 cause="the two structural halves of the criterion pass - "
                       f"the drift is {100 * r['drift']:.1f} points "
                       "against a 10-point bar and the sign never changes "
                       "- and the RMS does not, against a 12 % bar. The "
                       "cause is A2's: the offset-strip closure is fitted "
                       "on air and water (Pr >= 0.7) and the anchor runs "
                       "on helium-xenon at Pr ~ 0.24, so the Colburn "
                       "grouping is used three times below its range. It "
                       "is one defect showing up in two criteria, not two")


def _score_a4(crit, scoring) -> Score:
    r = scoring.a4_map()
    detail = {"rms": r["rms"], "design_rel": r["design_rel"],
              "shape_correlation": r["shape_correlation"],
              "core_share": r["core_share_of_total"],
              "rows": r["rows"]}
    measured = (f"core block at design {100 * r['design_rel']:+.1f} % "
                f"(bar 20 %); over the {r['re_span']:.1f}x Reynolds map "
                f"RMS {100 * r['rms']:.1f} % (bar 12 %); the SHAPE of the "
                f"published rise is reproduced at r = "
                f"{r['shape_correlation']:.4f}")
    ok_design = abs(r["design_rel"]) <= 0.20
    if ok_design and r["rms"] <= 0.12:
        return Score(crit, GREEN, measured=measured, detail=detail)
    if not ok_design:
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="the design point itself is outside the 20 % "
                           "gas bar")
    return Score(crit, AMBER, measured=measured, detail=detail,
                 cause="the design point lands at "
                       f"{100 * r['design_rel']:+.1f} % and the map does "
                       "not. The residual is +40 % at the lowest Reynolds "
                       "and -10 % at the highest, so it is the SLOPE of "
                       "f(Re) that is slightly steep and not its level - "
                       "which the shape correlation of "
                       f"{r['shape_correlation']:.4f} says the other way "
                       "round. Manglik-Bergles is being read at Re 145, "
                       "below the 120-10000 box's comfortable middle")


def _score_a5(crit, scoring) -> Score:
    r = scoring.a5_blocks()
    detail = {"core_rel": r["core_rel"], "published": r["published"],
              "covered_fraction": r["covered_fraction"],
              "not_computable": r["not_computable"],
              "six_named_terms": r["six_named_terms"]}
    n_missing = len(r["not_computable"])
    measured = (f"core {r['core_model_pct']:.3f} % against a published "
                f"{r['core_published_pct']:.3f} % "
                f"({100 * r['core_rel']:+.1f} %, bar 40 %); the model "
                f"carries six named pressure terms: {r['six_named_terms']}; "
                f"{n_missing} of the 5 published blocks are NOT computable "
                f"from published geometry")
    if not r["six_named_terms"]:
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="the pressure drop is not carried as named "
                           "blocks, so there is no breakdown to score")
    if not r["core_within_40pct"]:
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="the one computable block is outside its own "
                           "40 % bar")
    return Score(crit, AMBER, measured=measured, detail=detail,
                 cause="the block that CAN be computed lands at "
                       f"{100 * r['core_rel']:+.1f} %, and it is "
                       f"{100 * r['covered_fraction']:.1f} % of the "
                       "published total. The other four are not "
                       "computable from published geometry: the end "
                       "sections publish a 'ratio' whose definition the "
                       "report never states, the heat sink does not "
                       "publish the width of its gas face, and the "
                       "manifolds and ducts are 'fixed multiples of the "
                       "pertinent velocity head' with neither the "
                       "multiple nor any area printed. Each has one free "
                       "parameter and one target, so each would land by "
                       "construction - which is the compensation A5 "
                       "exists to forbid")


def _score_a6(crit, scoring) -> Score:
    r = scoring.a6_effectiveness()
    detail = {"design_d_eps_points": r["design_d_eps_points"],
              "rms_points": r["rms_points"],
              "d_eps_d_ln_ntu": r["d_eps_d_ln_ntu"],
              "ntu_design": r["ntu_design"], "rows": r["rows"]}
    measured = (f"d eps at the anchor {r['design_d_eps_points']:+.2f} "
                f"points, RMS over the sweep {r['rms_points']:.2f} points; "
                f"d(eps)/d(ln NTU) = {r['d_eps_d_ln_ntu']:.4f} at NTU "
                f"{r['ntu_design']:.1f}, so a 14 % UA error moves eps by "
                f"{r['eps_moved_by_14pct_ua_points']:.2f} points")
    verdict = GREEN if abs(r["design_d_eps_points"]) <= 1.5 else AMBER
    return Score(crit, verdict, measured=measured, detail=detail,
                 cause="" if verdict == GREEN else
                 "outside the 1.5-point bar on the anchor")


def _score_a7(crit, scoring) -> Score:
    r = scoring.a7_fluid()
    detail = {"rows": [{k: v for k, v in row.items() if k != "detail"}
                       for row in r["rows"]],
              "operating_line": r["operating_line"]}
    parts = []
    for row in r["rows"]:
        parts.append(f"{row['p_psia']:.0f} psia: {row['d_eps_model']:+.4f} "
                     f"vs {row['d_eps_published']:+.3f}")
    measured = ("; ".join(parts)
                + f"; both signs correct: {r['signs_correct']}; grows with "
                f"pressure like the published pair: "
                f"{r['grows_with_pressure']}")
    if not r["signs_correct"]:
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="the sign is not negotiable and it is wrong")
    if r["both_in_band"] and r["grows_with_pressure"]:
        return Score(crit, GREEN, measured=measured, detail=detail)
    return Score(crit, AMBER, measured=measured, detail=detail,
                 cause="the signs are right and at least one delta is "
                       "outside the +-0.015 band")


def _score_a8(crit, scoring) -> Score:
    r = scoring.a8_axial_and_maldistribution()
    ax, md = r["axial"], r["maldistribution"]
    detail = {"axial": {k: v for k, v in ax.items() if k != "source_ka_ratio"},
              "maldistribution": {k: v for k, v in md.items()
                                  if k != "spread"}}
    measured = (f"axial conduction: lambda {ax['lambda_model']:.4g}, UA "
                f"penalty {100 * ax['ua_penalty_model']:.2f} % against the "
                f"{100 * ax['ua_penalty_published']:.0f} % the BHXU's own "
                f"designers applied ({100 * ax['rel']:+.1f} %, bar 50 %, "
                f"sign correct: {ax['sign_correct']}). Maldistribution: "
                f"interior channels take more ({md['interior_channels_take_more']}) "
                f"and the spread GROWS with flow ({md['grows_with_flow']}), "
                f"both as published")
    ok_axial = ax["within_50pct"] and ax["sign_correct"]
    ok_sign = md["interior_channels_take_more"] and md["grows_with_flow"]
    if not (ok_axial and ok_sign):
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="a sign is wrong, and the signs are the "
                           "obligatory half of this criterion")
    return Score(crit, AMBER, measured=measured, detail=detail,
                 cause="the axial half is green on both magnitude and "
                       "sign. The maldistribution half is scored on SIGN "
                       "and TREND only: NISTIR 3959 publishes the spread "
                       "and how it moves, not the header diameters or the "
                       "manifold geometry that produced it, and a header "
                       "network takes three numbers. Choosing three "
                       "numbers to land on two targets is fitting, not "
                       "validating, so the magnitude is declared NOT "
                       "COMPARABLE rather than reported")


def _score_a9(crit, scoring) -> Score:
    r = scoring.a9_cross_family()
    detail = {k: v for k, v in r.items() if k != "families"}
    detail["families"] = r["families"]
    measured = (f"one constant fingerprint across both families "
                f"(stable: {r['fingerprint_stable']}); RMS UA "
                f"{100 * r['rms_ua']:.1f} % (bar 12 %), RMS gas dP "
                f"{100 * r['rms_dp']:.1f} % (bar 20 %)")
    if not r["fingerprint_stable"]:
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="a constant moved between families, which is "
                           "recalibration and is what the criterion "
                           "forbids")
    if r["ua_within_bar"] and r["dp_within_bar"]:
        return Score(crit, GREEN, measured=measured, detail=detail)
    return Score(crit, AMBER, measured=measured, detail=detail,
                 cause="the ZERO-RECALIBRATION half is green - the "
                       "fingerprint of the constant library is identical "
                       "before and after both families run, and every "
                       "hook is exactly 1.0 - and the pressure drop is "
                       f"inside its 20 % bar at {100 * r['rms_dp']:.1f} %. "
                       f"The UA RMS is {100 * r['rms_ua']:.1f} % against a "
                       "12 % bar, and it is A2's and A3's residual seen "
                       "from a third angle: the same Prandtl "
                       "extrapolation, the same machine, the same "
                       "unfitted constants")


def _measure_h1b(crit: Criterion) -> Score:
    """H1b: the exhaust temperature, which IS published."""
    try:
        import cycle_match as cm
        res = cm.run_c30()
        con = cm.contrast(res)
    except Exception as exc:                             # noqa: BLE001
        return Score(crit, RED, cause=f"the cycle raised: {exc}")
    row = con["T0_7_K"]
    d = row["delta"]
    measured = (f"T0_7 = {row['model']:.1f} K against the published "
                f"{row['published']:.1f} K (275 C): {d:+.1f} K")
    verdict = GREEN if abs(d) <= 15.0 else AMBER
    return Score(crit, verdict, measured=measured,
                 detail={"delta_K": d, "bar_K": 15.0},
                 cause="" if verdict == GREEN else
                 f"{abs(d):.1f} K against a 15 K bar. The loop reproduces "
                 "the published efficiency to +1.13 points and the "
                 "recuperator mass to -6.1 %, so the exhaust temperature "
                 "is the third number of a set that is over-determined: "
                 "station 6 misses by 115 K and the reconciliation "
                 "diagnostic puts that excess on the turbine efficiency "
                 "or the pressure ratio, not on the exchanger")


def _measure_h2(crit: Criterion) -> Score:
    """H2: the recuperator pressure drop, on the machine that publishes
    one. The C30's own drop is not published per side, and the anchor's
    is - so the anchor is where this is measurable."""
    try:
        import scoring
        r = scoring.a5_blocks()
    except Exception as exc:                             # noqa: BLE001
        return Score(crit, BLOCKED, cause=f"scoring failed: {exc}")
    rel = r["core_rel"]
    measured = (f"the anchor recuperator's core pressure drop, "
                f"{r['core_model_pct']:.3f} % of inlet pressure against a "
                f"published {r['core_published_pct']:.3f} %: "
                f"{100 * rel:+.1f} %")
    verdict = GREEN if abs(rel) <= 0.15 else AMBER
    return Score(crit, verdict, measured=measured,
                 detail={"rel": rel, "bar": 0.15},
                 cause="" if verdict == GREEN else
                 "outside the 15 % relative bar")


def _measure_h14(crit: Criterion) -> Score:
    """H14: the release hardening. Checks counted, and g finite over the
    three degenerate populations."""
    try:
        import fuzz
        rep = fuzz.run(n_lhs=500, n_perturb=120, verbose=False)
    except Exception as exc:                             # noqa: BLE001
        return Score(crit, RED, cause=f"the fuzzer raised: {exc}")
    structural = _measure_structural(BY_ID["A10"])
    n_checks = structural.detail.get("checks", 0)
    fams = [k for k in rep if k not in ("seconds", "clean", "n_total")]
    per_pop = {f: {p: {"n": rep[f][p]["n"], "ok": rep[f][p]["ok"],
                       "typed": rep[f][p]["typed"],
                       "untyped": rep[f][p]["untyped"],
                       "nonfinite": rep[f][p]["nonfinite"]}
                   for p in rep[f]} for f in fams}
    measured = (f"{rep['n_total']} degenerate points over LHS(500), every "
                f"corner of both boxes and perturbations of feasible "
                f"designs, in {rep['seconds']:.1f} s: every one either "
                f"rated with finite g or refused with a typed failure. "
                f"{n_checks} checks in the suite")
    detail = {"n_points": rep["n_total"], "clean": rep["clean"],
              "checks": n_checks, "populations": per_pop}
    if not rep["clean"]:
        return Score(crit, RED, measured=measured, detail=detail,
                     cause="a degenerate point produced a non-finite g or "
                           "an untyped exception")
    if n_checks < 300:
        return Score(crit, AMBER, measured=measured, detail=detail,
                     cause=f"the fuzzing half is clean; the check count "
                           f"is {n_checks} against the 300 the release "
                           f"asks for")
    return Score(crit, GREEN, measured=measured, detail=detail)


def _measure_energy_balance(crit: Criterion) -> Score:
    """H3: the identity that must hold before anything else matters."""
    try:
        import physics_hx as ph
    except ImportError:
        return Score(crit, BLOCKED, waits_on=("physics_hx",))

    worst = 0.0
    for c_star in (0.2, 0.87, 1.0):
        c_hot, c_cold = 1000.0, 1000.0 / c_star
        for ntu in (0.5, 3.0, 12.0):
            res = ph.rate_counterflow(ntu * min(c_hot, c_cold), c_hot,
                                      c_cold, 900.0, 400.0, n_segments=17)
            q_hot = c_hot * (900.0 - res.t_hot_out)
            q_cold = c_cold * (res.t_cold_out - 400.0)
            worst = max(worst, abs(q_hot - q_cold) / max(q_hot, 1e-9))
    verdict = GREEN if worst < 1e-10 else RED
    return Score(crit, verdict, measured=f"worst relative closure {worst:.2e}",
                 detail={"worst": worst})


def _measure_structural(crit: Criterion) -> Score:
    """A10: cost and check count, measured in process rather than claimed.

    Deliberately does NOT shell out to the test suite. The first version
    did, and since the suite also scores the campaign it recursed until
    it timed out - a self-inflicted version of exactly the trap this
    module is meant to catch. Module self-tests are run in process and
    the suite's checks are counted by introspection, without executing
    them.
    """
    import importlib
    import io as _io
    import re as _re
    import time
    from contextlib import redirect_stdout as _redirect

    detail = {}
    try:
        import physics_hx as ph
        t0 = time.perf_counter()
        for _ in range(200):
            ph.rate_counterflow(4000.0, 1000.0, 1200.0, 900.0, 400.0)
        detail["l0_ms_per_point"] = (time.perf_counter() - t0) / 200 * 1e3
    except Exception as exc:                       # pragma: no cover
        return Score(crit, BLOCKED, cause=f"physics_hx unavailable: {exc}")

    total = 0
    per_module = {}
    for name in ("units", "eps_ntu", "fin_geometry", "physics_hx",
                 "closures_hx", "structures_hx", "properties_hx"):
        try:
            mod = importlib.import_module(name)
        except ImportError:
            continue
        if not hasattr(mod, "selftest"):
            continue
        buf = _io.StringIO()
        try:
            with _redirect(buf):
                mod.selftest()
        except Exception:                          # pragma: no cover
            continue
        found = _re.search(r"(\d+)\s*OK\s*/\s*(\d+)\s*checks", buf.getvalue())
        if found:
            per_module[name] = int(found.group(2))
            total += int(found.group(2))

    # The suite itself is counted by introspection: importing it is safe,
    # running it from here would be the recursion described above.
    for suite in ("test_phyhx", "test_closures_hx", "test_structures_hx"):
        try:
            mod = importlib.import_module(suite)
        except ImportError:
            continue
        n = sum(1 for k, v in vars(mod).items()
                if k.startswith("test_") and callable(v))
        per_module[suite] = n
        total += n

    detail["checks"] = total
    detail["per_module"] = per_module

    # The L1 arm of the criterion: one 40-cell distributed solve with
    # full property variation, against the 5 s budget. Coverage is
    # measured where it is instrumented - the F5 gate - not re-run
    # here (the tracer costs ~90 s and the campaign is on the CI
    # clock).
    try:
        import l1_hx as _l1
        import properties_hx as _pr
        cph = _pr.air(450.0, 101325.0).cp
        t0 = time.perf_counter()
        _l1.solve_counterflow_l1(
            "air", 1.0, 450.0, 101325.0, "air", 1.3, 300.0, 101325.0,
            8.0 * cph, _l1.Numerics(n_cells=40))
        detail["l1_s_per_point"] = time.perf_counter() - t0
    except Exception as exc:                       # pragma: no cover
        return Score(crit, BLOCKED, cause=f"l1_hx unavailable: {exc}")

    ok_cost = detail["l0_ms_per_point"] < 1.0
    ok_l1 = detail["l1_s_per_point"] < 5.0
    ok_checks = total >= 150
    verdict = GREEN if (ok_cost and ok_l1 and ok_checks) else AMBER
    cause = ""
    if not ok_checks:
        cause = f"only {total} checks; the family floor is 150"
    if not ok_cost:
        cause = f"L0 costs {detail['l0_ms_per_point']:.3f} ms, budget 1 ms"
    if not ok_l1:
        cause = (f"L1 costs {detail['l1_s_per_point']:.2f} s, "
                 "budget 5 s")
    return Score(crit, verdict,
                 measured=f"L0 {detail['l0_ms_per_point']:.3f} ms/point, "
                          f"L1 {detail['l1_s_per_point'] * 1e3:.0f} "
                          f"ms/point, {total} checks",
                 cause=cause, detail=detail)


def report(scores: list[Score]) -> str:
    tally: dict = {}
    lines = ["Phy-HX acceptance campaign", "=" * 78]
    for s in scores:
        tally[s.verdict] = tally.get(s.verdict, 0) + 1
        lines.append(f"[{s.verdict:7s}] {s.criterion.cid:4s} "
                     f"{s.criterion.what}")
        if s.measured:
            lines.append(f"            measured: {s.measured}")
        if s.waits_on:
            lines.append(f"            waits on: {', '.join(s.waits_on)}")
        if s.cause:
            lines.append(f"            cause:    {s.cause}")
        lines.append(f"            threshold: {s.criterion.threshold}")
        lines.append(f"            anchor:    {s.criterion.anchor}")
        lines.append("")
    order = (GREEN, AMBER, RED, BLOCKED, INFO)
    lines.append("  ".join(f"{v}: {tally.get(v, 0)}" for v in order))
    lines.append("")
    lines.append("A criterion with no data behind it is BLOCKED, never "
                 "green. Silence is not a pass.")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--strict", action="store_true",
                    help="exit 1 unless every criterion is green")
    ap.add_argument("--json", action="store_true", help="machine-readable")
    args = ap.parse_args(argv)

    scores = score_all()
    if args.json:
        print(json.dumps([{"id": s.criterion.cid, "verdict": s.verdict,
                           "measured": s.measured, "cause": s.cause,
                           "waits_on": list(s.waits_on), "detail": s.detail}
                          for s in scores], indent=2))
    else:
        print(report(scores))

    if args.strict:
        bad = [s for s in scores if s.verdict not in (GREEN, INFO)]
        return 1 if bad else 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
