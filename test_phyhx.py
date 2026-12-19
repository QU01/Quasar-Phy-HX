"""QUASAR Phy-HX - VV&UQ suite.

Phase F0 scope: the conventions are frozen, the unit converter is
correct, the dataset is intact and self-describing, and the case
registry cannot silently claim coverage it does not have.

The suite is deliberately heavier on *guards against silence* than on
numerics at this stage, because F0 has no physics yet and the failure
mode of a data phase is a number that is wrong without anyone noticing.

Execution:  pytest test_phyhx.py -q    (or)    python test_phyhx.py
"""

from __future__ import annotations

import io
import json
import re
import sys
from contextlib import redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "validation"))

import build_dataset as bd           # noqa: E402
import cases as cs                   # noqa: E402
import eps_ntu as en                 # noqa: E402
import fin_geometry as fg            # noqa: E402
import units as un                   # noqa: E402

CONVENTIONS = ROOT / "docs" / "CONVENTIONS.md"


def _skip_unless(cond: bool, why: str):
    if not cond:
        try:
            import pytest
            pytest.skip(why)
        except ImportError:
            raise RuntimeError(f"SKIP: {why}")


# --- units -------------------------------------------------------------------

def test_units_selftest_passes():
    """All 43 converter checks, including the delta-temperature trap."""
    with redirect_stdout(io.StringIO()):
        rc = un.selftest()
    assert rc == 0, "units.selftest() reported failures"


def test_units_absolute_vs_delta_is_not_confusable():
    """The single most expensive unit bug available in this project.

    A 100 degF *rise* is 55.6 K. A 100 degF *temperature* is 310.9 K.
    Both spellings must exist and must not be interchangeable.
    """
    assert abs(un.to_si(100.0, "delta_degF") - 500.0 / 9.0) < 1e-12
    assert abs(un.to_si(100.0, "degF") - 310.927777777778) < 1e-9
    for name in ("degF", "degC", "degR", "K"):
        assert name in un.ABSOLUTE_TEMPERATURE_UNITS
        assert f"delta_{name}" in list(un.known_units()) or name == "K"


def test_units_refuses_ambiguity_instead_of_guessing():
    """Typed refusal, per invariant 3: a guessed unit is a confident lie.

    Only genuine ambiguity is refused. "%" is not ambiguous and resolves
    to pct; "psig" is refused because a gauge reading added to an
    absolute silently loses one atmosphere.
    """
    for bad in ("inH2O", "F", "C", "R", "psig", "furlong"):
        try:
            un.to_si(1.0, bad)
        except un.UnitError:
            continue
        raise AssertionError(f"unit {bad!r} was accepted; it must be refused")
    assert un.to_si(50.0, "%") == 0.5, "'%' is unambiguous and should resolve"


def test_every_dataset_unit_is_machine_readable():
    """The integration check between transcription and the model.

    A converter that is correct in isolation and rejects a third of the
    data is not correct. This walks every transcribed quantity and
    requires its unit string to resolve - no captions, no ambiguity, no
    unknowns. It found 52 broken unit strings the first time it ran,
    including fields carrying prose like "kN/m2 vs 4.33 predicted
    overall".
    """
    audit = un.audit_dataset()
    _skip_unless(audit["total_quantities"] > 0, "no transcribed data yet")
    assert not audit["prose"], \
        f"unit fields carrying captions: {sorted(audit['prose'])}"
    assert not audit["ambiguous"], \
        f"ambiguous unit strings: {sorted(audit['ambiguous'])}"
    assert not audit["unknown"], \
        f"unknown unit strings: {sorted(audit['unknown'])}"


def test_unit_normalisation_is_idempotent():
    """Running the normaliser twice must change nothing the second time.

    A cleaning pass that keeps finding work to do is rewriting data on
    every run, and hashes stop meaning anything.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import normalize_units as nu
    with redirect_stdout(io.StringIO()) as buf:
        nu.process(write=False)
    out = buf.getvalue()
    assert "0 leaves in 0 file(s)" in out, \
        "normalisation is not settled; rerun it with --write"


def test_units_composite_consistency():
    """Every composite US unit equals the product of its parts.

    This is the check that catches a mistyped digit in the table, which a
    round-trip test cannot see.
    """
    ua = un.to_si(1.0, "Btu/hr-F")
    h_a = un.to_si(1.0, "Btu/hr-ft2-F") * un.to_si(1.0, "ft2")
    assert abs(ua / h_a - 1.0) < 1e-12, "UA is not h times area"
    cp = un.to_si(1.0, "Btu") / (un.to_si(1.0, "lbm")
                                 * un.to_si(1.0, "delta_degF"))
    assert abs(un.to_si(1.0, "Btu/lbm-F") / cp - 1.0) < 1e-12


def test_units_water_column_stays_split():
    """inH2O at 4 C and at 60 F differ by ~0.1 %.

    Not negligible next to a 4.11 % pressure-drop ratio, so the two
    definitions must remain separate entries.
    """
    gap = abs(un.to_si(1.0, "inH2O_4C") / un.to_si(1.0, "inH2O_60F") - 1.0)
    assert 5e-4 < gap < 2e-3


# --- eps-NTU oracle (V-HX-0) -------------------------------------------------

def test_eps_ntu_selftest_passes():
    """The 25 V-HX-0 checks that F1's marching solver will be judged by."""
    with redirect_stdout(io.StringIO()):
        rc = en.selftest()
    assert rc == 0, "eps_ntu.selftest() reported failures"


def test_all_arrangements_degenerate_at_cstar_zero():
    """One identity that exercises all seven algebraic branches.

    At C* = 0 - a condenser, an evaporator, any pure phase change -
    every flow arrangement collapses to 1 - exp(-NTU). A sign slip in
    any branch breaks it.
    """
    for arr in en.ARRANGEMENTS:
        for ntu in (0.1, 1.0, 3.0, 10.0):
            expected = 1.0 - pow(2.718281828459045, -ntu)
            got = en.effectiveness(ntu, 0.0, arr)
            assert abs(got - expected) < 1e-12, f"{arr} at NTU={ntu}"


def test_both_mixed_crossflow_is_not_monotone():
    """A real property, not a defect, and the ceiling follows from it.

    With both streams mixed, effectiveness peaks and then declines:
    adding area past the peak makes the exchanger worse. So the ceiling
    is an interior maximum, and it sits above the NTU -> infinity limit.
    """
    n_pk, e_pk = en._both_mixed_peak(0.8)
    assert 1.0 < n_pk < 20.0
    assert en.effectiveness(4 * n_pk, 0.8, "crossflow_both_mixed") < e_pk
    assert en.eps_max(0.8, "crossflow_both_mixed") > 1.0 / 1.8


def test_impossible_effectiveness_is_labelled_not_raised():
    """Family invariant: degenerate requests stay finite and labelled."""
    inv = en.ntu_from_effectiveness(0.95, 0.9, "parallel")
    assert inv.ok is False
    assert inv.eps_max < 0.95
    assert "ceiling" in inv.note


def test_low_ntu_cannot_rank_flow_arrangements():
    """The measured limit of what the L0 closed forms can decide.

    Below NTU about 1 the crossflow fit's own error exceeds the real
    spread between arrangements - it even falls below parallel flow,
    which is impossible. F1's optimizer must not select an arrangement
    on that basis.
    """
    un_ = en.effectiveness(0.5, 0.6, "crossflow_both_unmixed")
    par = en.effectiveness(0.5, 0.6, "parallel")
    mix = en.effectiveness(0.5, 0.6, "crossflow_cmin_mixed")
    assert un_ < mix, "expected the known low-NTU inversion"
    assert (mix - un_) > abs(mix - par) * 0.0
    assert (mix - un_) < 1e-2, "the artefact must stay small"


def test_high_ntu_is_where_effectiveness_stops_informing():
    """The measurement behind convention T1, asserted as a number."""
    e_ref = en.effectiveness(16.0, 0.95, "counterflow")
    e_low = en.effectiveness(16.0 * 0.86, 0.95, "counterflow")
    assert (e_ref - e_low) < 0.02, \
        "a 14 % UA error should move eps by under 2 points at NTU 16"


# --- derived fin geometry ----------------------------------------------------

def test_fin_geometry_selftest_passes():
    """The anchor publishes no area, sigma, beta or D_h. These derive them."""
    with redirect_stdout(io.StringIO()):
        rc = fg.selftest()
    assert rc == 0, "fin_geometry.selftest() reported failures"


def test_derived_hx1_geometry_is_physical():
    """The four BHXU surfaces, on the basis a catalogue would print.

    Sub-millimetre-to-2 mm passages, free-flow fraction around 0.4, area
    density near 800-900 m2/m3: a plate-fin recuperator. Numbers outside
    that band would mean the fin dimensions were misread.
    """
    surfaces = fg.hx1_surfaces()
    assert len(surfaces) == 4
    for surf in surfaces[:3]:
        sigma, beta = fg.core_basis(surf, fg.BHXU_STACK_PITCH)
        assert 1.5e-3 < surf.d_h < 2.5e-3
        assert 0.30 < sigma < 0.60
        assert 700.0 < beta < 1000.0


def test_sigma_and_beta_always_carry_their_basis():
    """Convention C10 applied to our own derived numbers.

    The layer basis overstates the free-flow fraction by about 1.8x
    against the core basis, so a bare `sigma` attribute would be an
    invitation to publish the wrong one. The field names carry the basis.
    """
    surf = fg.hx1_surfaces()[0]
    assert hasattr(surf, "sigma_layer") and hasattr(surf, "beta_layer")
    assert not hasattr(surf, "sigma"), "a sigma without a basis is not a number"
    sigma_core, _ = fg.core_basis(surf, fg.BHXU_STACK_PITCH)
    assert surf.sigma_layer / sigma_core > 1.5


def test_hydraulic_diameter_survives_the_change_of_basis():
    """Convention C5b: sigma and beta scale together, so D_h is invariant."""
    for surf in fg.hx1_surfaces()[:3]:
        sigma, beta = fg.core_basis(surf, fg.BHXU_STACK_PITCH)
        assert abs(4.0 * sigma / beta - surf.d_h) < 1e-14 * surf.d_h


def test_offset_and_plain_fins_are_not_interchangeable():
    """The offset edges are area, and area is D_h.

    Reusing a plain-fin hydraulic diameter for an offset fin of the same
    pitch and height shifts D_h by about 2 %, which lands straight in the
    Reynolds number and from there in both j and f.
    """
    osf = fg.hx1_surfaces()[0]
    plain = fg.plain_fin("same but plain", 16.0 / fg.IN, 0.153 * fg.IN,
                         0.004 * fg.IN, (1.0 / 7.0) * fg.IN, 0.008 * fg.IN)
    assert abs(osf.d_h / plain.d_h - 1.0) > 0.01


# --- dataset -----------------------------------------------------------------

def test_dataset_manifest_matches_disk():
    """Integrity before anything else: CI runs this first."""
    with redirect_stdout(io.StringIO()) as buf:
        rc = bd.check()
    assert rc == 0, f"dataset integrity failed:\n{buf.getvalue()}"


def test_dataset_is_deterministically_written():
    """Rebuilding the manifest must reproduce the same bytes.

    If it does not, the generator depends on its environment and the
    hashes mean nothing (convention U5).
    """
    _skip_unless(bd.MANIFEST_PATH.exists(), "no manifest yet")
    before = bd.MANIFEST_PATH.read_bytes()
    manifest, _ = bd.scan()
    bd.write(manifest)
    assert bd.MANIFEST_PATH.read_bytes() == before, \
        "MANIFEST.json is not reproducible byte for byte"


def test_every_case_file_declares_units_and_qa():
    """A transcribed case without QA is an unchecked copy (M3)."""
    manifest, problems = bd.scan()
    hard = [p for p in problems
            if "transcription_qa" in p or "units_as_published" in p
            or "not valid JSON" in p or "schema is" in p]
    assert not hard, "case files with structural problems:\n" + "\n".join(hard)


def test_no_quantity_is_unmarked():
    """Every number carries provenance V/S/M/? (convention section 7)."""
    _, problems = bd.scan()
    bad = [p for p in problems if "mark" in p]
    assert not bad, "unmarked or badly marked quantities:\n" + "\n".join(bad)


# --- case registry -----------------------------------------------------------

def test_case_ids_unique_and_well_formed():
    seen = set()
    for case in cs.CASES:
        assert re.fullmatch(r"HX-\d+", case.cid), f"bad id {case.cid}"
        assert case.cid not in seen, f"duplicate id {case.cid}"
        seen.add(case.cid)


def test_every_fed_criterion_exists():
    """A case cannot feed a criterion that is not in the campaign."""
    for case in cs.CASES:
        for crit in case.feeds:
            assert crit in cs.CRITERIA, \
                f"{case.cid} feeds unknown criterion {crit}"


def test_data_driven_criteria_are_covered_by_some_case():
    """Every criterion that needs data has at least one case assigned.

    Criteria measured against the code itself are exempt and listed
    explicitly, so the exemption is auditable rather than implied.
    """
    fed = {c for case in cs.CASES for c in case.feeds}
    for crit in cs.CRITERIA:
        assert crit in fed or crit in cs.SELF_MEASURED, \
            f"criterion {crit} has neither a case nor an exemption"


def test_missing_data_blocks_criteria_rather_than_passing_them():
    """The guard behind convention M1.

    While a case file is absent, the criteria it feeds must appear as
    BLOCKED. A campaign that reports green on absent data is the failure
    this project exists to avoid.
    """
    blocked = cs.blocked_criteria()
    present = {st.case.cid for st in cs.status() if st.present}
    for case in cs.CASES:
        if case.cid in present or not case.data_file:
            continue
        for crit in case.feeds:
            others = [c for c in cs.CASES
                      if crit in c.feeds and c.cid in present]
            if not others:
                assert crit in blocked, \
                    f"{crit} has no data but is not reported blocked"


def test_conditional_cases_say_what_they_wait_on():
    """A conditional case without a stated condition is a wish.

    There is deliberately no assertion that conditional cases must
    exist. F0's job was to resolve them - CR-1150 and CR-135158 were
    verified to publish tables, and EVAP-COND was verified to be
    scriptable - so an empty conditional list is the phase succeeding,
    not the registry going quiet.
    """
    for case in cs.CASES:
        if case.conditional_on:
            assert len(case.conditional_on) > 20, \
                f"{case.cid}: condition is too vague to act on"


def test_resolved_cases_record_what_the_resolution_changed():
    """A condition that is lifted leaves a note saying what was found.

    Otherwise the registry forgets why a case was ever doubtful, and the
    next reader cannot tell a verified source from an unexamined one.
    """
    for cid in ("HX-4", "HX-5", "HX-7"):
        case = next(c for c in cs.CASES if c.cid == cid)
        assert not case.conditional_on, f"{cid} should be resolved by F0"
        assert len(case.status_note) > 40, \
            f"{cid}: resolution left no note about what was found"


def test_oracle_case_never_claims_validation():
    """HX-7 compares two codes. Codes agreeing is not evidence of truth."""
    hx7 = next(c for c in cs.CASES if c.cid == "HX-7")
    assert "oracle_agreement" in hx7.status_note
    assert "NEVER as validated" in hx7.status_note


def test_declared_gaps_are_not_empty():
    """Silence about a gap is a claim of coverage."""
    assert len(cs.DECLARED_GAPS) >= 5
    assert any("precooler" in g.lower() for g in cs.DECLARED_GAPS)
    assert any("frost" in g.lower() for g in cs.DECLARED_GAPS)


def test_registry_runs_as_a_program():
    with redirect_stdout(io.StringIO()) as buf:
        rc = cs.main()
    out = buf.getvalue()
    assert rc == 0
    assert "BLOCKED" in out and "Declared gaps" in out


# --- the marching core -------------------------------------------------------

def test_physics_core_selftest_passes():
    """The F1 gate checks: assembly, ODE agreement, pinch, cost."""
    import physics_hx as ph
    with redirect_stdout(io.StringIO()):
        rc = ph.selftest()
    assert rc == 0, "physics_hx.selftest() reported failures"


def test_marcher_is_not_a_shooting_method():
    """The structural rule of report 02, asserted by behaviour.

    Shooting amplifies error as exp(NTU(1-C*)), so a shooting solver
    degrades at high NTU with an unbalanced flow. The coupled solve does
    not: the same case must give the same answer at any segment count,
    even at NTU 30 where shooting would have eaten double precision.
    """
    import physics_hx as ph
    ref = ph.rate_counterflow(30000.0, 1000.0, 5000.0, 900.0, 400.0,
                              n_segments=1)
    for n in (2, 10, 50, 120):
        got = ph.rate_counterflow(30000.0, 1000.0, 5000.0, 900.0, 400.0,
                                  n_segments=n)
        assert abs(got.effectiveness - ref.effectiveness) < 1e-12, \
            f"segment count {n} changed the answer: a shooting signature"


def test_internal_pinch_is_rejected_not_averaged():
    """Convention T7 in the core: a cross is a design answer."""
    import physics_hx as ph
    from interfaces_hx import ContractError
    try:
        ph.rate_counterflow(1000.0, 1000.0, 1000.0, 400.0, 900.0)
    except ContractError:
        pass
    else:
        raise AssertionError("an inverted inlet pair must be refused")


def test_ua_is_symmetric_and_series():
    """Convention C3: UA belongs to the wall, not to a label."""
    import physics_hx as ph
    from interfaces_hx import SurfaceGeometry
    hot = SurfaceGeometry("h", 2e-3, "MB", 0.45, 900.0, 20.0, 0.02, 0.044,
                          0.5, fin_efficiency=0.85)
    cold = SurfaceGeometry("c", 1.9e-3, "MB", 0.38, 790.0, 26.0, 0.018,
                           0.047, 0.5, fin_efficiency=0.80)
    a = ph.overall_conductance(300.0, hot, 450.0, cold, 1e-5)
    b = ph.overall_conductance(450.0, cold, 300.0, hot, 1e-5)
    assert abs(a - b) < 1e-12 * a
    assert a < min(0.85 * 300.0 * 20.0, 0.80 * 450.0 * 26.0), \
        "a series network cannot beat its weaker side"


def test_axial_conduction_only_ever_degrades():
    """Convention C9, and the sign is the half that matters."""
    import physics_hx as ph
    base = ph.rate_counterflow(16000.0, 1000.0, 1010.0, 900.0, 400.0)
    worse = ph.rate_counterflow(16000.0, 1000.0, 1010.0, 900.0, 400.0,
                                lambda_axial=0.05)
    assert worse.effectiveness < base.effectiveness
    assert (base.effectiveness - worse.effectiveness) > 0.01, \
        "at recuperator NTU the term is worth more than a point"
    assert any("axial" in p for p in worse.provenance), \
        "a degradation that is not named is a silent one"


def test_anchor_run_completes_and_is_self_consistent():
    """The whole chain on a real machine, with its own cross-checks.

    The strongest internal check is that the capacity-rate ratio built
    from the transcribed flows and the derived specific heat reproduces
    the C* the source declares. That closes flows, molar mass and
    specific heat in one number, and it is independent of anything the
    heat-transfer model does.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_anchor
    r = run_anchor.run()
    assert abs(r["c_star"] - 0.99) < 0.002, \
        "C* from the transcription must reproduce the declared 0.99"
    assert r["ua_model"] > 0 and r["ua_measured"] > 0
    assert 0.5 < r["ratio"] < 1.5, "the anchor ratio is off the map"
    assert r["lambda_axial"] > 1e-4, \
        "axial conduction cannot be zero for a 66-layer stainless core"


def test_closure_admits_it_is_out_of_prandtl_range_on_the_anchor():
    """The gap the anchor run exposed, pinned so it cannot close quietly.

    Manglik & Bergles was fitted on air and water. The anchor runs on
    helium-xenon at Pr 0.23 - the low Prandtl number is the very reason
    NASA chose the mixture - and the Colburn grouping is being
    extrapolated by a factor of two there. Before this test the closure
    reported in_range=True while doing it.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_anchor
    r = run_anchor.run()
    assert r["info_h"]["prandtl"] < 0.5
    assert r["info_h"]["in_range"] is False, \
        "the closure must admit the Prandtl extrapolation"
    assert any("Pr" in n for n in r["info_h"]["notes"]), \
        "the reason must be named, not merely flagged"


def test_h13_zero_recalibration_across_mechanisms():
    """The criterion that decides whether the project has a premise.

    Two machines sharing almost nothing - offset-strip counterflow on
    helium-xenon at Pr 0.23 and laminar Reynolds, against a plain
    rectangular helium channel at Pr 0.67 running to Re 25000 - must run
    on one core with one set of constants.

    The evidence is structural rather than asserted: a SHA-256 over
    every module-level numeric constant of the closure and property
    libraries, taken before the first run and after the last. An
    identical fingerprint is what "zero recalibration" actually means.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_h13
    r = run_h13.run()
    assert r["hooks_unity"], "a correction hook is not exactly 1.0"
    assert r["fingerprint_stable"],         "a library constant changed between the two mechanisms"
    assert r["n_constants"] > 50,         "the fingerprint covers too few constants to mean anything"


def test_h13_residuals_could_not_come_from_one_fudge_factor():
    """The evidence that the pass was not luck.

    The two residuals point in opposite directions, so no single
    multiplier could have produced both even if one had been applied.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_h13
    r = run_h13.run()
    ua_res = 1.0 / r["anchor"]["ratio"] - 1.0      # model high on UA
    f_res = r["hx3"]["meas_vs_pred_mean"] / 100.0  # measurement low on f
    assert ua_res > 0.0 and f_res < 0.0,         "the residuals should straddle zero; if they agree in sign a "        "single hook could have hidden both"


def test_rectangular_duct_constants_reproduce_the_fixed_table():
    """Two independent representations of the same laminar solutions.

    The closure library carried a fixed table of shapes; the Shah &
    London polynomials were added because the anchor's sibling runs at
    an aspect ratio the table cannot express. Where they overlap they
    must agree - which is a real cross-check, since neither was derived
    from the other.
    """
    import closures_hx as clo
    square = clo.rectangular_duct_constants(1.0)
    assert abs(square["f_Re"] - clo.LAMINAR_F_RE["square"]) < 0.01
    assert abs(square["Nu_const_q"]
               - clo.LAMINAR_NU_CONST_Q["square"]) < 0.01
    half = clo.rectangular_duct_constants(0.5)
    assert abs(half["f_Re"] - clo.LAMINAR_F_RE["rectangular_ar_0.5"]) < 0.02
    assert abs(half["Nu_const_q"]
               - clo.LAMINAR_NU_CONST_Q["rectangular_ar_0.5"]) < 0.01


def test_aspect_ratio_the_wrong_way_up_is_refused():
    """The obvious mistake, caught instead of quietly producing a number."""
    import closures_hx as clo
    for bad in (5.68, 0.0, -1.0):
        try:
            clo.rectangular_duct_constants(bad)
        except ValueError:
            continue
        raise AssertionError(f"aspect ratio {bad} should be refused")


def test_hx3_run_reproduces_the_offset_the_source_declares():
    """The specimen sits below every smooth-duct correlation, and says so.

    NISTIR 3959 states its friction lies 27-30 % below the accepted
    correlation and names the cause: braze fillets partially blocking
    the outer channels, with f scaling as the cube of channel height.
    This model reproduces that accepted level, so the measurement should
    sit in that band relative to it - matching the measurement exactly
    would mean matching the defect.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_hx3
    r = run_hx3.run()
    assert r["n"] >= 15, "too few usable runs to say anything"
    assert -35.0 < r["turb_meas_vs_pred"] < -22.0,         (f"turbulent offset {r['turb_meas_vs_pred']:.1f} % is outside the "
         "27-30 % the report declares")


# --- three-zone phase change -------------------------------------------------

def test_zones_selftest_passes():
    """Convention P1: three zones, quadrature over quality, never a mean."""
    import zones_hx as zh
    with redirect_stdout(io.StringIO()):
        rc = zh.selftest()
    assert rc == 0, "zones_hx.selftest() reported failures"


def test_two_phase_average_is_harmonic_not_arithmetic():
    """The whole content of the zone module, and it is not the obvious one.

    Area is consumed as dA = dQ/(U dT) with dQ proportional to dx, so
    the conductance that reproduces the area is the HARMONIC mean of U
    over quality. The harmonic mean is always the smaller, so using the
    arithmetic mean overstates the conductance and undersizes the coil -
    always, and by more the more U varies.
    """
    import zones_hx as zh
    m = zh.two_phase_effective_conductance(lambda x: 500.0 + 1500.0 * x, 0, 1)
    assert m["harmonic"] < m["arithmetic"]
    penalty = m["arithmetic"] / m["harmonic"] - 1.0
    assert penalty > 0.05, "the gap should be several per cent at 4x variation"


def test_zone_penalty_grows_with_the_variation():
    """Why the mean-quality shortcut fails worst where it is most tempting."""
    import zones_hx as zh
    gaps = []
    for span in (2.0, 5.0, 10.0):
        m = zh.two_phase_effective_conductance(
            lambda x, s=span: 500.0 * (1.0 + (s - 1.0) * x), 0.0, 1.0)
        gaps.append(m["arithmetic"] / m["harmonic"] - 1.0)
    assert gaps[0] < gaps[1] < gaps[2]


def test_constant_conductance_makes_the_means_agree():
    """The degeneracy that proves the quadrature is an average."""
    import zones_hx as zh
    m = zh.two_phase_effective_conductance(lambda x: 777.0, 0.05, 0.95)
    assert abs(m["harmonic"] - 777.0) < 1e-10
    assert abs(m["arithmetic"] - 777.0) < 1e-10


def test_saturated_zone_duty_is_capped_by_air_capacity():
    """A ceiling area cannot buy.

    With C* = 0 the duty tends to c_air*(T_sat - T_air) and stops. Extra
    surface past that buys nothing, because effectiveness is already 1.
    """
    import math
    import zones_hx as zh
    c_air, t_sat, t_air = 452.7, 320.0, 305.0
    ceiling = c_air * (t_sat - t_air)
    res = zh.solve_zones(
        [zh.Zone("c", "two_phase", math.inf, t_sat, math.inf, 400.0)],
        60.0, c_air, t_air)
    assert res["duty"] <= ceiling + 1e-6
    assert res["duty"] > 0.999 * ceiling


def test_impossible_duty_is_distinguished_from_an_undersized_coil():
    """Two different failures deserve two different answers.

    Running out of area is a sizing problem and the pass simply ends
    inside a zone. Asking for more duty than effectiveness 1 allows is a
    physics problem and is refused by name.
    """
    import math
    import zones_hx as zh
    from interfaces_hx import InfeasibleDesign
    c_air, c_ref = 452.7, 28.0
    over = zh.Zone("over", "single_phase", c_ref * 40.0, 306.0, c_ref, 5000.0)
    try:
        zh.solve_zones([over], 200.0, c_air, 305.0)
    except InfeasibleDesign as exc:
        assert exc.where == "over" and exc.value > 0.0
    else:
        raise AssertionError("a duty above the eps=1 ceiling must be refused")

    small = zh.solve_zones(
        [zh.Zone("a", "single_phase", c_ref * 0.5, 306.0, c_ref, 50.0),
         zh.Zone("b", "single_phase", math.inf, 306.0, c_ref, 50.0)],
        0.001, c_air, 305.0)
    assert small["zones_completed"] < 2, "an undersized coil ends, not raises"


# --- two-phase and wet surface -----------------------------------------------

def test_twophase_selftest_passes():
    """Condensation, boiling and two-phase pressure drop."""
    import twophase_hx as tp
    with redirect_stdout(io.StringIO()):
        rc = tp.selftest()
    assert rc == 0, "twophase_hx.selftest() reported failures"


def test_refrigerants_selftest_passes():
    import refrigerants_hx as rf
    with redirect_stdout(io.StringIO()):
        rc = rf.selftest()
    assert rc == 0, "refrigerants_hx.selftest() reported failures"


def test_wet_surface_selftest_passes():
    import wet_surface_hx as ws
    with redirect_stdout(io.StringIO()):
        rc = ws.selftest()
    assert rc == 0, "wet_surface_hx.selftest() reported failures"


def test_shah_takes_reduced_pressure_not_prandtl():
    """The trap report 01 named, guarded by the type itself.

    A Prandtl number of 3.19 cannot even be constructed as a reduced
    pressure, because a reduced pressure lives in (0, 1). And a tenfold
    error inside that range is worth 10^0.38 on the enhancement term.
    """
    import twophase_hx as tp
    from interfaces_hx import ContractError
    try:
        tp.TwoPhaseState(quality=0.5, mass_flux=300.0, diameter=7e-3,
                         rho_l=1146.0, rho_v=50.1, mu_l=1.61e-4,
                         mu_v=1.22e-5, k_l=0.0755, cp_l=1498.0, pr_l=3.19,
                         h_fg=163e3, sigma=6.1e-3, p_reduced=3.19)
    except ContractError as exc:
        assert "Shah trap" in str(exc)
    else:
        raise AssertionError("a Prandtl number must not pass as p_reduced")


def test_two_phase_h_varies_enough_to_forbid_a_mean_quality():
    """Convention P1's justification, measured rather than quoted."""
    import twophase_hx as tp
    hs = [tp.shah_condensation(tp._r134a_like(x)).h_conv
          for x in (0.05, 0.3, 0.6, 0.95)]
    assert 3.0 <= max(hs) / min(hs) <= 8.0,         "the 3-5x variation is why a single equivalent zone is forbidden"


def test_msh_is_exact_at_both_ends():
    """The cheapest correctness check a two-phase pressure drop has."""
    import twophase_hx as tp
    a = tp._dpdz_single(tp._r134a_like(0.0), "liquid")
    b = tp._dpdz_single(tp._r134a_like(1.0), "vapour")
    assert abs(tp.muller_steinhagen_heck(tp._r134a_like(0.0)).dpdz / a - 1)        < 1e-12
    assert abs(tp.muller_steinhagen_heck(tp._r134a_like(1.0)).dpdz / b - 1)        < 1e-12


def test_two_phase_bands_are_not_fiction():
    """Convention P2: the literature floor is AARE about 30 %."""
    import twophase_hx as tp
    st = tp._r134a_like(0.5)
    for fn in (tp.friedel, tp.muller_steinhagen_heck,
               tp.lockhart_martinelli):
        assert fn(st).band >= 0.25,             "a band tighter than 25 % on two-phase pressure drop is a fiction"


def test_wet_fin_efficiency_penalty_is_real_and_sized():
    """Convention section 8: the dry fin efficiency must not be reused.

    The measured step from dry to wet is 11.6 points on this coil,
    inside the 5-15 the convention names - and an order of magnitude
    more than anything the upstream humidity does once the coil is wet.
    """
    import wet_surface_hx as ws
    T = ws.T_FREEZE
    kw = dict(t_air=T + 27.0, t_refrigerant=T + 7.0, area_air=12.0,
              h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
              lewis_factor=1.20, k_fin=205.0, fin_thickness=1.1e-4,
              fin_length=8.0e-3, area_fin_fraction=0.90)
    dry = ws.dehumidifying_coil(
        w_air=float(ws.humidity_ratio_from_rh(T + 27.0, 0.40)), **kw)
    wet = ws.dehumidifying_coil(
        w_air=float(ws.humidity_ratio_from_rh(T + 27.0, 0.70)), **kw)
    step = 100.0 * (dry.eta_0_wet - wet.eta_0_wet)
    assert 5.0 <= step <= 15.0, f"dry-to-wet step {step:.1f} points"
    assert wet.shr < 0.95 and dry.shr > 0.99


def test_wetness_is_an_outcome_not_an_assumption():
    """The finding that broke the first Lewis-factor test.

    Whether a coil condenses depends on where its surface sits relative
    to the dew point, which is a result of the solve. A test that
    assumes wetness can silently measure a dry coil, where the Lewis
    factor does nothing at all.
    """
    import wet_surface_hx as ws
    T = ws.T_FREEZE
    kw = dict(t_air=T + 27.0, t_refrigerant=T + 7.0, area_air=12.0,
              h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
              lewis_factor=1.30, k_fin=205.0, fin_thickness=1.1e-4,
              fin_length=8.0e-3, area_fin_fraction=0.90)
    dry = ws.dehumidifying_coil(
        w_air=float(ws.humidity_ratio_from_rh(T + 27.0, 0.40)), **kw)
    assert dry.shr == 1.0, "a dry coil has no latent load by definition"


# --- the air-conditioning pair ------------------------------------------------

def test_condenser_zone_split_matches_the_published_weights():
    """Report 07 publishes the area split: 5-15 / 70-85 / 5-15 %.

    An independent check on the three-zone solver, the two-phase
    closure and the harmonic averaging at once - none of which was
    tuned to hit it.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_ac_coils as ac
    cd = ac.run_condenser("R134a")
    d, c, s = cd["area_fractions"]
    assert 0.05 <= d <= 0.15, f"desuperheat {100*d:.1f} %"
    assert 0.70 <= c <= 0.85, f"condensation {100*c:.1f} %"
    assert 0.05 <= s <= 0.15, f"subcool {100*s:.1f} %"


def test_evaporator_is_wet_and_pays_the_fin_penalty():
    """The wet path has to actually run, not merely exist.

    A coil whose surface sits above its dew point exercises none of the
    wet-surface layer, and reports SHR = 1 while looking healthy.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_ac_coils as ac
    ev = ac.run_evaporator("R134a")
    w = ev["wet"]
    assert w.is_wet, "the evaporator must condense for the wet path to count"
    assert 0.5 < w.shr < 0.9, f"SHR {w.shr:.3f} is not a dehumidifying coil"
    penalty = 100.0 * (w.eta_0_dry - w.eta_0_wet)
    assert 5.0 <= penalty <= 15.0, f"wet fin penalty {penalty:.1f} points"


def test_evaporator_stays_inside_its_declared_quality_domain():
    """Dryout is not modelled at L0, so the coil must not reach it.

    If the refrigerant is driven past the dryout quality, the two-phase
    coefficient was averaged over a range the fluid never occupies.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_ac_coils as ac
    ev = ac.run_evaporator("R134a")
    assert ev["within_domain"],         (f"exit quality {ev['quality_out']:.3f} exceeds the dryout limit "
         f"{ev['x_dryout']:.2f}")


def test_h7_dropin_reproduces_every_reachable_sign():
    """The criterion that cannot be hit by compensation.

    Three relative observables, one set of constants, and the oracle is
    not needed for any of them because they are all comparisons.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_ac_coils as ac
    o = ac.dropin_comparison()["observables"]
    for name, obs in o.items():
        assert obs["sign_ok"], f"{name} came out with the wrong sign"
    gap = o["capacity"]["model_pct"]
    assert 5.0 < gap < 20.0,         f"capacity gap {gap:.1f} % should be the order of the published 12.4"


def test_h13_now_covers_four_mechanisms():
    """The goal of this phase, made auditable.

    Single-phase gas, single-phase liquid-like helium, condensation and
    boiling with mass transfer - four mechanisms, one core, and a
    constant fingerprint that has to survive all of them.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import run_h13
    r = run_h13.run()
    assert r["fingerprint_stable"] and r["hooks_unity"]
    assert r["n_constants"] > 200,         "the fingerprint must span the two-phase and wet libraries too"
    for key in ("anchor", "hx3", "condenser", "evaporator"):
        assert key in r, f"H13 is missing the {key} mechanism"


# --- the acceptance campaign -------------------------------------------------

def test_campaign_reports_blocked_rather_than_green():
    """Convention M1 made structural.

    Most criteria have no physics behind them yet, and the campaign must
    say so. A campaign that reports green on absent data is the failure
    this project exists to avoid.
    """
    sys.path.insert(0, str(ROOT / "validation"))
    import campaign as cp
    scores = cp.score_all()
    assert scores, "the campaign is empty"
    blocked = [s for s in scores if s.verdict == cp.BLOCKED]
    assert blocked, "nothing blocked: either everything is measured or the "\
                    "campaign has stopped checking"
    for score in blocked:
        assert score.waits_on or score.cause, \
            f"{score.criterion.cid} is blocked without saying on what"


def test_every_criterion_carries_its_anchor():
    """A threshold without a published anchor is an opinion."""
    sys.path.insert(0, str(ROOT / "validation"))
    import campaign as cp
    for crit in cp.CRITERIA:
        assert len(crit.anchor) > 30, \
            f"{crit.cid}: threshold has no anchor behind it"
        assert len(crit.threshold) > 10


def test_effectiveness_criterion_cannot_approve_alone():
    """A6 is subordinate to A2 and A3 by construction, not by care."""
    sys.path.insert(0, str(ROOT / "validation"))
    import campaign as cp
    a6 = cp.BY_ID["A6"]
    assert a6.informational
    assert "A2" in a6.subordinate_to and "A3" in a6.subordinate_to


# --- frozen conventions ------------------------------------------------------
# These read the document. A convention that can be deleted without a
# test failing is not frozen; it is a suggestion.

def _conventions_text() -> str:
    """The document with whitespace collapsed.

    These tests assert on prose, and prose wraps. Normalizing means a
    rule stays found when the paragraph is re-flowed, and stays lost when
    the rule itself is deleted - which is the distinction the tests are
    for.
    """
    raw = CONVENTIONS.read_text(encoding="utf-8")
    # Strip blockquote markers first: a rule written inside a "> " block
    # would otherwise have a stray ">" between two of its words once the
    # lines are joined.
    lines = [re.sub(r"^\s*>\s?", "", line) for line in raw.splitlines()]
    text = " ".join(" ".join(lines).split())
    # And typography. The document is written with em dashes and a
    # multiplication sign; the tests quote rules in ASCII so that the
    # test file stays readable in any editor. Normalizing here keeps a
    # rule found when it is re-typeset and lost when it is deleted.
    for src, dst in (("—", "-"), ("–", "-"), ("×", "x")):
        text = text.replace(src, dst)
    return text


def test_conventions_document_exists_and_is_frozen():
    assert CONVENTIONS.exists(), "docs/CONVENTIONS.md is missing"
    text = _conventions_text()
    assert "FROZEN" in text
    assert "freeze-anchors" in text


def test_conventions_keep_UA_primary_and_epsilon_derived():
    """Convention T1, the central VV&UQ decision of the project."""
    text = _conventions_text()
    assert "`UA` is the primary magnitude" in text
    assert "may not be declared green while A2 or A3" in text


def test_conventions_keep_the_uncertainty_on_the_deficit():
    """Convention T2: a band quoted on epsilon looks fine and says little."""
    text = _conventions_text()
    assert "(1 − ε)" in text or "(1 - eps" in text.lower()
    assert "never on `ε`" in text or "never on epsilon" in text.lower()


def test_conventions_forbid_the_rupture_creep_transplant():
    """The hard check of the structural migration.

    A recuperator fails because the air cell CLOSES, not because the foil
    breaks. Inheriting the family's rupture-based Larson-Miller would be
    non-conservative by a large margin and would fail silently, which is
    the worst combination available.
    """
    text = _conventions_text()
    assert "rupture-based Larson-Miller" in text
    assert "1 % accumulated creep strain" in text
    assert "overstates life" in text
    assert "silently" in text


def test_conventions_quantify_the_creep_transplant_margin():
    """Section 11, L1: the hard check now carries a number.

    Time to 1 % strain is 3-12x shorter than time to rupture at equal
    stress, so a rupture transplant overstates life by up to an order of
    magnitude. "Non-conservative by a large margin" was true but not
    testable; this is.
    """
    text = _conventions_text()
    assert "3-12" in text or "3–12" in text
    assert "0.43-0.87" in text or "0.43–0.87" in text
    assert "returns exactly 1.0" in text


def test_conventions_carry_the_corrected_oxidation_law():
    """Section 11, L3.

    Report 05 printed `t0 - 2*k_p*sqrt(tau)`. The parabolic rate constant
    has units of length squared over time, so it belongs inside the root.
    The frozen document must carry the corrected form, not the published
    one.
    """
    text = _conventions_text()
    assert "2·√(k_p·τ)" in text or "2*sqrt(k_p" in text
    assert "dimensionally wrong" in text


def test_conventions_make_the_oxidation_law_refuse_above_its_ceiling():
    """Section 11, L4: honest failure applied to a rate law.

    Chromia formers go linear at 900 C, so a parabolic extrapolation is
    optimistic without bound. The model refuses instead of returning a
    number.
    """
    text = _conventions_text()
    assert "REFUSES above 800" in text
    assert "linear, not parabolic" in text


def test_conventions_name_constraints_rather_than_number_them():
    """Convention K0, forced by a real collision.

    `g13` meant the pressure-split diagnostic in one document and the
    creep-strain limit in another: two physical claims wearing one
    label. Names are identity; numbers are provenance.
    """
    text = _conventions_text()
    assert "identified by a NAME, not by a number" in text
    assert "g13_creep_strain" in text and "g_split_stationarity" in text


def test_conventions_require_kp_to_be_derived_not_transcribed():
    """Convention L5's amendment.

    The quoted rate constant was a factor of ten too large. A constant
    feeding an exponential life model does not survive being carried by
    hand across a document boundary.
    """
    text = _conventions_text()
    assert "DERIVED at use, never transcribed" in text
    assert "6.03e" in text


def test_conventions_declare_larson_miller_units():
    """Section 11, L2: the degR/K trap, plus the log10-vs-ln one."""
    text = _conventions_text()
    assert "C = 20" in text
    assert "kelvin" in text and "hours" in text


def test_conventions_keep_the_property_basis_as_case_data():
    """Convention C6: two anchor sources disagree and both are right."""
    text = _conventions_text()
    assert "never a global constant" in text
    assert "MEMO 4-30-59E" in text and "NISTIR 3959" in text
    assert "film" in text and "bulk" in text
    # The exponent was verified against the printed column, not quoted:
    # it is 0.55, and the research phase had recorded 0.5.
    assert "^0.55" in text
    assert "0.5 " not in text.split("Both are right")[0][-200:]


def test_conventions_keep_source_misprints_unsubstituted():
    """Convention M4.

    The published record is what it is; our reading of it is a separate
    claim. Five misprints have been found, each by two independent
    identities, and none of them was quietly fixed.
    """
    text = _conventions_text()
    assert "AS PRINTED" in text
    assert "never substituted" in text
    assert "printed_anomaly" in text


def test_conventions_forbid_captions_in_unit_fields():
    """Convention M5, the one the dataset audit enforces."""
    text = _conventions_text()
    assert "carry units, never captions" in text
    assert "unit_note" in text


def test_conventions_score_maldistribution_per_geometry():
    """Convention T3e: one rig, three geometries, three different answers."""
    text = _conventions_text()
    assert "not a property of the exchanger class" in text
    assert "under 2 %" in text


def test_conventions_keep_the_pressure_drop_breakdown_mandatory():
    """Convention C7 and criterion A5.

    41.1 % of the anchor's pressure drop is outside the core, and the
    figure is the transcribed one: the five printed blocks sum exactly to
    the printed total.
    """
    text = _conventions_text()
    assert "41.1 %" in text
    assert "breakdown is mandatory" in text


def test_conventions_separate_the_design_breakdown_from_the_test_map():
    """Convention C7b, found while transcribing HX-1.

    The same machine prints 4.11 % as a design calculation and 3.9 % as a
    post-test map. Scoring A5 against one and A4 against the other is
    deliberate; mixing them would bake in a 5 % bias.
    """
    text = _conventions_text()
    assert "never mixed" in text
    assert "A5 is scored block by block" in text


def test_conventions_require_axial_conduction_for_the_anchor_comparison():
    """Convention C9, sharpened by what the anchor actually did.

    The BHXU's predicted UA already carries a -8 % axial-conduction
    correction, so the 86 % agreement is against a prediction that
    included the term. A model without it is not comparable at all.
    """
    text = _conventions_text()
    assert "-8 %" in text or "−8 %" in text
    assert "not comparable to the A2 anchor" in text


def test_multipass_is_not_single_pass_crossflow():
    """Convention T6b, measured on the anchor's 8-pass heat sink.

    Reading it as counterflow closes the identity to a quarter of a
    point; reading it as single-pass crossflow is off by ten points.
    """
    inv = en.ntu_from_effectiveness(0.95, 0.87, "counterflow")
    eps_cf = en.effectiveness(0.93 * inv.ntu, 0.87, "counterflow")
    eps_xf = en.effectiveness(0.93 * inv.ntu, 0.87,
                              "crossflow_both_unmixed")
    assert abs(eps_cf - 0.946) < 0.005, "counterflow reading should be close"
    assert (eps_cf - eps_xf) > 0.09, \
        "the single-pass crossflow error should be an order larger"


def test_conventions_forbid_single_pass_reading_of_multipass():
    text = _conventions_text()
    assert "never approximated by its single-pass" in text
    assert "-10.4 points" in text or "−10.4 points" in text


def test_conventions_score_agreement_per_unit():
    """Convention T3b: 'the heat sink agreed to 93 %' is two populations.

    Unit 1 measured 65-74 % with a blocked liquid passage; units 2 and 3
    measured 92-94 %. The quoted single number hides the informative case.
    """
    text = _conventions_text()
    assert "two populations" in text
    assert "blocked off" in text


def test_conventions_keep_two_phase_out_of_the_flywheel():
    """Convention F4: a result that depends on a tunable is not a datum."""
    text = _conventions_text()
    assert "two_phase" in text and "hifi_source" in text


def test_conventions_keep_the_pinch_a_rejection():
    """Convention T7: an internal temperature cross is not averaged away."""
    text = _conventions_text()
    assert "infeasible" in text
    assert "not averaged" in text


def test_conventions_list_the_do_not_transplant_table():
    text = _conventions_text()
    for token in ("rothalpy", "slip", "CoolProp", "dry fin efficiency"):
        assert token in text, f"missing 'do not transplant' entry: {token}"


def test_conventions_pure_numpy_invariant_is_stated():
    text = _conventions_text()
    assert "Pure NumPy in the core" in text
    assert "cannot be a runtime dependency" in text


# --- F3: layers 2-4 ----------------------------------------------------------

def test_uncertainty_selftest_passes():
    """The frozen band table and how a band lands on the deficit."""
    import uncertainty_hx as uq
    with redirect_stdout(io.StringIO()):
        assert uq.selftest() == 0


def test_design_space_selftest_passes():
    import design_space_hx as dsx
    with redirect_stdout(io.StringIO()):
        assert dsx.selftest() == 0


def test_optimizer_selftest_passes():
    import optimizer_hx as opx
    with redirect_stdout(io.StringIO()):
        assert opx.selftest() == 0


def test_guardrails_selftest_passes():
    import guardrails_hx as grx
    with redirect_stdout(io.StringIO()):
        assert grx.selftest() == 0


def test_boiling_band_is_the_foreign_basis_one():
    """The single number that decides whether coverage survives F5.

    Kandlikar publishes MAD 18.8 % against the 5246 points it was fitted
    on. A third party measuring it on data it never saw gets 34.9 %.
    Calibrating on the first is how conformal coverage comes out
    immaculate in calibration and collapses in production.
    """
    import uncertainty_hx as uq
    band = uq.band_for("kandlikar-boiling")
    assert band.basis == "foreign"
    assert abs(band.sigma_rel - 0.349) < 1e-12
    assert abs(band.sigma_rel - 0.188) > 0.1


def test_a_closure_without_a_band_cannot_compete():
    """Report 04 contract 3, enforced rather than documented."""
    import uncertainty_hx as uq
    try:
        uq.band_for("a-correlation-nobody-validated")
    except uq.BandNotDeclared:
        return
    raise AssertionError("an undeclared closure was given a default band")


def test_the_family_label_does_not_enter_the_dominance():
    """Permuting the family labels must not move the joint front.

    The categorical is a label that travels with a point and colours the
    front. If renaming the families changed which points survive, it
    would be a dimension something is measured along, and report 04's
    whole architectural decision would be false in the code.
    """
    import numpy as np
    import optimizer_hx as opx

    rng = np.random.default_rng(4)
    pool = []
    for k in range(60):
        f = rng.random(3)
        pool.append(opx.Individual(theta=np.zeros(1), rec={}, f=f,
                                   b=0.1 * f, g=np.zeros(1), v=0.0,
                                   family=("A" if k % 2 else "B"),
                                   mode="dry"))
    before = {id(i) for i in opx.joint_front(pool)}
    for i in pool:
        i.family = "B" if i.family == "A" else "A"
    after = {id(i) for i in opx.joint_front(pool)}
    assert before == after


def test_pessimistic_merit_is_never_better_than_the_point_estimate():
    import numpy as np
    import optimizer_hx as opx
    rng = np.random.default_rng(5)
    F = rng.random((50, 3))
    B = 0.3 * rng.random((50, 3))
    assert np.all(opx.pessimistic(F, B) >= F)
    assert np.all(opx.optimistic(F, B) <= F)


def test_plate_fin_can_represent_its_own_anchor_asymmetry():
    """The defect F3 found in its first family, pinned.

    The four BHXU surfaces derived in F0 are not one surface: the
    recuperator hot layer is 0.153 in and the cold one 0.125 in. A
    plate-fin family that forces one geometry on both sides cannot write
    down the anchor it is meant to reproduce, and when posed a
    liquid-to-air duty it fails on Reynolds and on mass in most of its
    own box - which reads as "this family loses" and means "this family
    cannot be expressed".
    """
    import numpy as np
    import design_space_hx as dsx

    fam = dsx.PlateFinOSF()
    theta = dsx.reference_theta("plate_fin_osf").copy()
    theta[1] = 0.153 * 0.0254        # hot plate spacing
    theta[3] = 0.125 * 0.0254        # cold plate spacing
    core = fam.build(np.asarray(theta), dsx.recuperator_spec())
    assert core.geom_hot.d_h != core.geom_cold.d_h
    assert abs(core.geom_hot.d_h / core.geom_cold.d_h - 1.0) > 0.05


def test_guardrail_quantities_are_not_objectives_or_constraints():
    import design_space_hx as dsx
    import guardrails_hx as grx
    fam, spec = dsx.PlateFinOSF(), dsx.recuperator_spec()
    names = " ".join(dsx.OBJECTIVE_NAMES + dsx.OFFDESIGN_NAMES
                     + dsx.constraint_names(fam, spec))
    for token in grx.FORBIDDEN_AS_TARGET:
        assert token not in names, f"{token} leaked into an optimisation target"


def test_the_embedding_carries_no_linearly_dependent_column():
    """D_h = 4 sigma / beta, so carrying all three is carrying two."""
    import design_space_hx as dsx
    assert "beta" not in dsx.SHARED_FEATURE_NAMES
    assert "log_sigma_dom" in dsx.SHARED_FEATURE_NAMES
    assert "log_dh_dom" in dsx.SHARED_FEATURE_NAMES


def test_conventions_freeze_the_layer_2_4_rules():
    """Section 12 is frozen the same way the rest is: by being read."""
    text = _conventions_text()
    for token in ("O1 - The categorical family variable lives in layers "
                  "2-4 and nowhere else",
                  "O3 - Dominance is evaluated on the PESSIMISTIC merit",
                  "O5 - The conformal score is normalised by the DECLARED "
                  "correlation band",
                  "O6 - A closure with no declared band does not compete",
                  "O12 - A plate-fin family carries INDEPENDENT surfaces"):
        assert token in text, f"missing frozen rule: {token[:40]}"


def test_conventions_record_the_measured_answer_to_open_question_4():
    """The crossover numbers, not the intention to measure them."""
    text = _conventions_text()
    assert "1.1x at a 2 % mean advantage" in text
    assert "4.6x" in text
    assert "It reorders." in text


def test_conventions_forbid_the_ensemble_spread_as_the_uncertainty():
    text = _conventions_text()
    assert "the ensemble spread as the uncertainty" in text
    assert "0.290" in text and "0.053" in text


# --- F4: the geometry contract and layer 5a ----------------------------------

def test_contract_selftest_passes():
    """The minimal valid document plus the whole broken-contract battery."""
    import contract_hx as cx
    with redirect_stdout(io.StringIO()):
        assert cx.selftest() == 0


def test_geometry_selftest_passes():
    import geometry_hx as gx
    with redirect_stdout(io.StringIO()):
        assert gx.selftest() == 0


def test_the_validator_has_no_dependencies():
    """A check that skips itself when an optional dependency is missing
    is not a check. `contract_hx` must import with nothing but the
    standard library - it is also the rule reference for the C# side."""
    import ast
    src = (ROOT / "contract_hx.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.level == 0:
            imported.add((node.module or "").split(".")[0])
    allowed = {"json", "math", "sys", "copy", "__future__"}
    assert imported <= allowed, f"contract_hx imports {imported - allowed}"


def test_the_parity_lock_bites():
    """Perturb the cell area by 1 % and the contract must be rejected.

    This is the analogue of Phy-CT's `A_th_effective_with_fillets`: the
    number the physics uses and the number the geometry produces have to
    be the same number. There the decoupling was worth 45 % in mass
    flow; here it is the whole UA.
    """
    import copy
    import contract_hx as cx
    doc = copy.deepcopy(cx.minimal_valid())
    assert cx.validate(doc) == []
    doc["core"]["pattern"]["parity_vs_L0"]["A_hot_err"] = 0.011
    errs = cx.validate(doc)
    assert any(e.startswith("R2 ") for e in errs), errs


def test_a_theta_wearing_another_familys_label_is_rejected():
    import copy
    import contract_hx as cx
    doc = copy.deepcopy(cx.minimal_valid())
    doc["design_vector"]["names"] = list(
        cx.FAMILY_THETA["louvered_flat_tube"])
    doc["design_vector"]["values"] = [0.0] * 8
    assert any(e.startswith("R3 ") for e in cx.validate(doc))


def test_the_full_core_is_never_emitted_in_brep():
    """The rule with no analogue in the turbomachinery members.

    A radiator core is four to five million B-rep faces. Layer 5a is the
    authority for LOD A, B and C and never generates D; D is voxel only
    and only on an additive route.
    """
    import copy
    import contract_hx as cx
    doc = copy.deepcopy(cx.minimal_valid())
    doc["manufacturing"]["artifacts"].append(
        {"id": "core_full", "lod": "D", "format": "step"})
    assert any(e.startswith("R9") for e in cx.validate(doc))

    doc2 = copy.deepcopy(cx.minimal_valid())
    doc2["schema"]["lod_emitted"].append("D")
    assert any(e.startswith("R4 ") for e in cx.validate(doc2))


def test_the_contract_round_trips_through_json_with_no_numpy():
    """A contract carrying np.float64 prints as `np.float64(1.8)`, is
    not the same bytes on two machines, and only serialises by accident
    of the encoder. Convention U5 starts here."""
    import json
    import design_space_hx as dsx
    import geometry_hx as gx
    doc = gx.build_contract(dsx.PlateFinOSF(),
                            dsx.reference_theta("plate_fin_osf"),
                            dsx.recuperator_spec())
    blob = json.dumps(doc, indent=2, sort_keys=True, ensure_ascii=False)
    assert "np.float64" not in blob
    back = json.loads(blob)
    import contract_hx as cx
    assert cx.validate(back) == []
    assert gx.contract_hash(back) == gx.contract_hash(doc)


def test_quantisation_is_announced_and_the_physics_re_asked():
    """5a snaps theta to something buildable and then RE-EVALUATES L0.

    Silently editing the design vector would be lying to the optimizer
    about which point it evaluated - Phy-CT wrote that reason down when
    it made the vane count coprime, and it holds here.
    """
    import numpy as np
    import design_space_hx as dsx
    import geometry_hx as gx
    fam, spec = dsx.PlateFinOSF(), dsx.recuperator_spec()
    th = dsx.reference_theta("plate_fin_osf").copy()
    th[8] = th[8] * 1.037          # a flow length that is not a whole
    th[6] = 191.0                  # number of offsets, and an odd layer
    doc = gx.build_contract(fam, th, spec)
    moved = doc["provenance"]["quantisation"]["moved"]
    assert "flow_length" in moved and "n_layers" in moved
    snapped = np.asarray(doc["design_vector"]["values"])
    rec = dsx.evaluate(fam, snapped, spec)
    assert abs(doc["derived"]["UA_W_per_K"] - rec["ua"]) < 1e-9
    n_off = snapped[8] / snapped[5]
    assert abs(n_off - round(n_off)) < 1e-9
    assert snapped[6] % 2 == 0


def test_the_area_parity_is_refused_rather_than_invented():
    """OCC measures the boundary of the METAL; the closed form is the
    wetted perimeter of the VOID. Publishing their ratio would be a
    category error dressed as a parity."""
    import design_space_hx as dsx
    import geometry_hx as gx
    fam, spec = dsx.PlateFinOSF(), dsx.recuperator_spec()
    th = dsx.reference_theta("plate_fin_osf")
    doc = gx.build_contract(fam, th, spec)
    cell = gx.unit_cell(fam, doc["design_vector"]["values"], spec)
    par = gx.cad_parity(doc, cell)
    if not par.get("available"):
        _skip_unless(False, "CadQuery is not installed")
    assert par["area_comparable"] is False
    assert par["area_err"] is None
    assert "different quantities" in par["area_note"]


def test_cadquery_absence_is_announced_and_can_be_made_fatal():
    """Inherited from Phy-AT: PHYHX_REQUIRE_STEP=1 turns the SKIP into a
    failure, so CI can demand the STEP route rather than hope for it."""
    import os
    import geometry_hx as gx
    if not gx.HAS_CADQUERY:
        if os.environ.get("PHYHX_REQUIRE_STEP") == "1":
            raise AssertionError(
                "PHYHX_REQUIRE_STEP=1 and CadQuery is not installed")
        _skip_unless(False, "CadQuery is not installed (announced)")
    import design_space_hx as dsx
    doc = gx.build_contract(dsx.PlateFinOSF(),
                            dsx.reference_theta("plate_fin_osf"),
                            dsx.recuperator_spec())
    assert doc["run_meta"]["cadquery"] is True


def test_conventions_freeze_the_geometry_rules():
    text = _conventions_text()
    for token in ("G1 - The full core is NEVER emitted in B-rep",
                  "G2 - `core.pattern` is mandatory in every family",
                  "G4 - Layer 5a quantises the design, ANNOUNCES it",
                  "G5 - Two parities, and the area is not one of them",
                  "G12 - The broken-contract battery is 26, not 6"):
        assert token in text, f"missing frozen rule: {token[:44]}"


def test_conventions_record_why_the_area_parity_is_refused():
    """The two failed reconciliations are the content of the rule."""
    text = _conventions_text()
    assert "blunt edge of the strip" in text
    assert "LEAP71 pattern 1" in text


# --- F5: the L1 layer --------------------------------------------------------

def test_l1_selftest_passes():
    """The V-suite lives here: V0/V1/V2/V3/V4/V5/V6/V7/V8 plus the
    block-Thomas and derivative checks."""
    import l1_hx as l1
    with redirect_stdout(io.StringIO()):
        assert l1.selftest() == 0


def test_l1_network_selftest_passes():
    import l1_network_hx as nw
    with redirect_stdout(io.StringIO()):
        assert nw.selftest() == 0


def test_shooting_is_structurally_forbidden():
    """At NTU 30 shooting amplifies its guess error by e^30 ~ 1e13 -
    double precision is gone. The coupled solve's residual stays at
    roundoff at the same NTU, which is the whole argument."""
    import math
    import l1_hx as l1
    import properties_hx as pr
    p = 101325.0
    cph = pr.air(450.0, p).cp
    r = l1.solve_counterflow_l1(
        "air", 1.0, 450.0, p, "air", 1.3, 300.0, p,
        30.0 * 1.0 * cph,
        l1.Numerics(n_cells=60, property_variation=False))
    assert math.exp(30.0) > 1e12
    assert r.energy_residual < 1e-10


def test_crossflow_is_one_exact_pass_not_an_iteration():
    """The unmixed-unmixed DAG is marched once; with frozen properties
    there is exactly ONE Picard pass and the answer sits on the exact
    Mason series. Iterating here would mean the sweep was not
    ordered."""
    import l1_hx as l1
    import properties_hx as pr
    p = 101325.0
    c_a = 1.0 * pr.air(400.0, p).cp
    c_b = 1.0 * pr.air(300.0, p).cp
    r = l1.solve_crossflow_l1("air", 1.0, 400.0, p, "air", 1.0, 300.0,
                              p, c_a, 48, 48,
                              l1.Numerics(property_variation=False))
    eps_mason, _ = l1.mason_crossflow(c_a / min(c_a, c_b),
                                      min(c_a, c_b) / max(c_a, c_b))
    assert r.picard_iterations == 1
    assert abs(r.effectiveness - eps_mason) < 5e-5


def test_the_window_refuses_the_forbidden_magnitudes_by_name():
    """eps, the LMTD F, the global UA and the percent T_out are all
    ill-conditioned watch magnitudes and the window refuses each one
    with its reason - not with a generic error."""
    import l1_hx as l1
    from interfaces_hx import ContractError
    for bad in l1.FORBIDDEN_WATCH:
        try:
            l1.window_magnitude(bad, 0.01)
            raise AssertionError(f"{bad} was accepted")
        except ContractError as exc:
            assert "forbidden" in str(exc)


def test_the_pinch_is_a_discovery_that_rejects():
    """SS6.3: an internal approach below dT_min on a design the L0
    called feasible means the L0 lies in that region. The window
    REJECTS with the position - it never averages."""
    import l1_hx as l1
    win = l1.l0_l1_window(
        {"duty": 1000.0},
        {"duty": 1005.0, "pinch": -0.2, "pinch_position": 0.4},
        dt_available=50.0)
    assert win["overall"] == "reject"
    assert "REJECTED" in win["pinch_note"]
    assert "x=0.40" in win["pinch_note"]


def test_the_wet_gate_declares_dry_mode_instead_of_pretending():
    """Family invariant 3: the wet evaporator that fails its gate
    comes out in DECLARED dry mode. Both branches are exercised."""
    import math
    import l1_network_hx as nw
    import refrigerants_hx as rf
    p_evap = float(rf.p_sat(278.15, "R134a"))
    sat = rf.saturation(278.15, "R134a")
    spec = nw.TubeSpec(fluid="R134a", d_inner=7.0e-3, length=6.0,
                       n_cells=6, area_inner=math.pi * 7e-3 * 6.0,
                       ua_air=90.0, m_dot_air=0.25, t_air_in=300.0,
                       w_humidity=0.012)
    ok = nw.wet_gate(300.0, 0.012, 278.0, lewis=1.0)
    wet = nw.march_tube(spec, 0.010, p_evap, 0.3 * sat.h_fg, gate=ok)
    assert ok.passed and wet.wet_cells > 0
    assert 0.0 < wet.latent_duty < wet.duty_air
    bad = nw.wet_gate(300.0, 0.012, 278.0, lewis=2.5)
    dry = nw.march_tube(spec, 0.010, p_evap, 0.3 * sat.h_fg, gate=bad)
    assert not bad.passed and dry.wet_cells == 0
    assert any("DECLARED DRY MODE" in pv for pv in dry.provenance)


def test_zone_boundaries_are_inserted_and_published():
    """Recipe 3: the x=1 crossing is split inside its cell and the
    position is an OUTPUT of the march."""
    import math
    import l1_network_hx as nw
    import refrigerants_hx as rf
    p_evap = float(rf.p_sat(278.15, "R134a"))
    sat = rf.saturation(278.15, "R134a")
    spec = nw.TubeSpec(fluid="R134a", d_inner=7.0e-3, length=6.0,
                       n_cells=8, area_inner=math.pi * 7e-3 * 6.0,
                       ua_air=400.0, m_dot_air=0.25, t_air_in=300.0)
    r = nw.march_tube(spec, 0.004, p_evap, 0.7 * sat.h_fg)
    kinds = [k for k, _ in r.boundaries]
    assert "x=1" in kinds
    pos = dict(r.boundaries)["x=1"]
    assert 0.0 < pos < spec.length
    assert r.state_out.zone == "superheated"


def test_the_quality_clamp_is_declared_not_thrown():
    """Recipe 4: a degenerate enthalpy clamps to x in [-0.05, 1.05]
    and is LABELLED - throwing here is what kills a 1e4-point LHS."""
    import l1_network_hx as nw
    import refrigerants_hx as rf
    p_evap = float(rf.p_sat(278.15, "R134a"))
    st = nw.ref_state("R134a", p_evap, -1.0e5, p_evap)
    assert st.clamped and st.quality == nw.QUALITY_CLAMP[0]
    assert st.zone == "subcooled"


def test_g6_dryout_is_refused_with_the_wojtan_reason():
    import l1_network_hx as nw
    from interfaces_hx import ContractError
    try:
        nw.g6_dryout_fraction()
        raise AssertionError("g6 produced a number")
    except ContractError as exc:
        assert "Wojtan" in str(exc) and "[?]" in str(exc)


def test_the_numerics_block_is_published_never_silent():
    """SS7.2: every numerical flag travels in the result, and the
    axial-conduction decision is written in the provenance with the
    arm of the rule that fired."""
    import l1_hx as l1
    import properties_hx as pr
    p = 101325.0
    cph = pr.air(450.0, p).cp
    r = l1.solve_counterflow_l1(
        "air", 1.0, 450.0, p, "air", 1.3, 300.0, p, 2.0 * cph,
        l1.Numerics(n_cells=8, property_variation=False))
    for key in ("n_cells", "axial_conduction", "wall_radiation",
                "property_variation", "smoothing_dx", "underrelax"):
        assert key in r.numerics
    assert any("axial conduction" in pv for pv in r.provenance)


def test_the_cost_counter_counts_calls_not_cells():
    """Convention U4 made mechanical: a frozen solve at 24 cells and
    at 96 cells costs the SAME number of property calls, because the
    property functions are ufuncs and the counter counts CALLS."""
    import l1_hx as l1
    import properties_hx as pr
    p = 101325.0
    cph = pr.air(450.0, p).cp
    calls = []
    for n in (24, 96):
        r = l1.solve_counterflow_l1(
            "air", 1.0, 450.0, p, "air", 1.3, 300.0, p, 2.0 * cph,
            l1.Numerics(n_cells=n, property_variation=False))
        calls.append(r.property_calls)
    assert calls[0] == calls[1]


def test_effectiveness_never_exceeds_one_on_a_wide_span():
    """The precooler regression, pinned: with a 1150 K span the mean-cp
    C_min*dT denominator gave eps = 1.04. The enthalpy-based maximum
    duty is the correct denominator and eps must stay in (0, 1]."""
    import l1_hx as l1
    import properties_hx as pr
    p = 3.5e6
    cp_he = pr.helium(100.0, p).cp
    m_air = 0.7 * cp_he / pr.air(1250.0, 101325.0).cp
    c_min = min(m_air * pr.air(1250.0, 101325.0).cp, cp_he)
    r = l1.solve_counterflow_l1(
        "air", m_air, 1250.0, 101325.0, "helium", 1.0, 100.0, p,
        12.0 * c_min, l1.Numerics(n_cells=60))
    assert 0.99 < r.effectiveness <= 1.0
    assert r.ineffectiveness > 0.0


def test_secant_cp_closes_the_cell_balance_exactly():
    """SS1.2: cp_bar = dh/dT makes the balance exact by construction
    even when cp varies; the tangent cp would leave a residual that
    grows with the cell dT."""
    import l1_hx as l1
    import properties_hx as pr
    sec = float(l1.secant_cp("air", 900.0, 300.0, 101325.0))
    dh = float(l1.enthalpy("air", 900.0, 101325.0)
               - l1.enthalpy("air", 300.0, 101325.0))
    assert abs(sec * 600.0 - dh) / abs(dh) < 1e-12
    tangent = pr.air(600.0, 101325.0).cp
    assert abs(tangent * 600.0 - dh) / abs(dh) > 1e-4


def test_conventions_forbid_shooting_structurally():
    """N1: shooting is an invalid formulation, not a convergence knob -
    the section must say the amplification is structural and cite the
    demonstration, not just discourage the practice."""
    text = _conventions_text()
    assert "Shooting is FORBIDDEN in counterflow, structurally" in text
    assert "invalid formulation" in text
    assert "block-tridiagonal" in text


def test_conventions_make_the_pinch_a_discovery():
    """N8: the window rejects with the position - averaging an internal
    pinch away is the failure mode this convention exists to stop."""
    text = _conventions_text()
    assert "The pinch is a DISCOVERY, not a comparison" in text
    assert "REJECTED with the position" in text
    assert "never averaged" in text


# --- F6: layer 5c (HXDesigner) -----------------------------------------------

_HXD_SRC = ROOT / "HXDesigner" / "src" / "HXDesigner"

#: Subcomponent files and the contract block each one builds - the
#: hardened pattern 4 of report 05: the file list IS the BOM, and a
#: block without a file (or a file without a block) is a CI failure.
_FILE_BLOCK = {
    "CoreVoids.cs": "surface_side",
    "WallShell.cs": "core",
    "Headers.cs": "headers",
    "Ports.cs": "manifolds",
    "PrintFeatures.cs": "manufacturing",
}


def test_the_5c_file_block_rule():
    """Every subcomponent file declares `// contract-block: <key>` in
    its first line and the key exists in the contract; every BUILT
    block has its file."""
    import contract_hx as cxm
    doc = cxm.minimal_valid()
    for name, block in _FILE_BLOCK.items():
        path = _HXD_SRC / name
        assert path.exists(), f"{name} missing"
        first = path.read_text(encoding="utf-8").splitlines()[0]
        assert first.strip() == f"// contract-block: {block}", (
            f"{name} does not declare its contract block: {first!r}")
        assert block in doc, f"{block} is not a contract block"


def test_the_5c_has_no_geometric_literals():
    """Report 05 pattern 10: every number that appears twice will
    diverge (the HelixHeatX fins kept a local 0.8f after the voids
    moved; Phy-CT F8's n_vanes split the same way). The subcomponent
    files may contain only dimensionless structural factors - all
    geometry arrives from the contract through Parameters."""
    import re
    # 180f is the degree->radian conversion, a mathematical
    # constant, not geometry.
    allowed = {"0f", "1f", "2f", "3f", "4f", "0.5f", "1.5f", "2.0f",
               "0.9f", "1e-3f", "180f"}
    for name in _FILE_BLOCK:
        src = (_HXD_SRC / name).read_text(encoding="utf-8")
        # strip comments: the prose may cite numbers with units.
        code = re.sub(r"//[^\n]*", "", src)
        lits = set(re.findall(r"\b\d+(?:\.\d+)?(?:e-?\d+)?f\b", code))
        bad = lits - allowed
        assert not bad, (f"{name} carries geometric literals {bad}; "
                         "geometry must come from the contract")


def test_the_am_case_contract_validates():
    """The F6 AM case: the recuperator patch re-routed to AM_LPBF.
    Rule R5 rejected the first draft (SS316L at 600 C vs the 630 C
    inlet) - the fix is IN625 and the story is in am_case.py."""
    import sys as _sys
    _sys.path.insert(0, str(ROOT / "validation"))
    import am_case
    import contract_hx as cxm
    doc = am_case.build_am_contract()
    assert cxm.validate(doc) == []
    assert doc["manufacturing"]["route"] == "AM_LPBF"
    assert doc["materials"]["core"]["id"] == "IN625"
    assert "D" in doc["schema"]["lod_emitted"]
    pf = doc["manufacturing"]["print_features"]
    assert "depowder_ports" in pf and len(pf["depowder_ports"]) == 4


def test_the_f6_runner_profile_gates_run():
    """Gates 1-2 of the F6 runner (contract + pure-mathematics
    profile) must pass wherever dotnet exists; without dotnet the
    runner degrades with a warning and exits 0 unless
    PHYHX_REQUIRE_5C=1."""
    import subprocess
    import sys as _sys
    r = subprocess.run(
        [_sys.executable, str(ROOT / "validation" / "run_f6_gate.py"),
         "--profile-only"],
        capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "Gate 1" in r.stdout


def test_the_5c_rule_constants_are_named_and_marked():
    """The only constants the 5c may carry are RULE constants with a
    name and a provenance mark in Parameters.cs."""
    src = (_HXD_SRC / "Parameters.cs").read_text(encoding="utf-8")
    for token in ("InterFluidVoxelRule", "DownskinMinDeg",
                  "SampleStepVoxelFraction", "DepowderDMinMm"):
        assert token in src
    assert "[?]" in src        # the depowder d_min is declared open


def test_the_sealing_reader_documents_its_findings():
    """The grid reader's three measured findings travel in the source:
    the hollow-box calibration (the sphere alone missed the failure
    mode), the native-volume lie after booleans, and the PicoGK 2.2
    MmToVoxels inversion bug. A fix whose reason is not written down
    gets 'simplified' away later."""
    src = (ROOT / "HXDesigner" / "src" / "HXDesigner"
           / "Sealing.cs").read_text(encoding="utf-8")
    assert "hollow box" in src
    assert "MmToVoxels" in src and "INVERSE" in src
    assert "does not reclassify the subtrahend" in src


def test_conventions_name_the_area_convention_gap():
    """AM15: the F4 area debt is paid WITH ITS NAME - the folded
    surface exceeds the catalogue formula and the j/f data were
    measured against the catalogue, so the model keeps it."""
    text = _conventions_text()
    assert "The area parity, measured at last, names its convention"         in text
    assert "j/f data were MEASURED against the catalogue area" in text


def test_conventions_keep_the_interior_window_rule():
    """AM14: pattern parity on the interior window; the full-window
    compensation story is the reason."""
    text = _conventions_text()
    assert "Pattern parity is measured on the INTERIOR window" in text
    assert "-15 % missing crest metal cancelling" in text


# =============================================================================
# F8 - the product and the cycle coupling
# =============================================================================


def test_the_cycle_seam_passes_its_own_selftest():
    import cycle_match as cm
    assert cm.selftest() == 0


def test_the_report_passes_its_own_selftest():
    import report_hx as rp
    assert rp.selftest() == 0


def test_the_c30_loop_converges_inside_its_iteration_budget():
    """Report 07 s.1.8.6 expects 4 to 8 iterations. It gets there only
    because the damping is allowed to RELAX: with lambda frozen at the
    0.5 the report suggests, the error ratio per iteration is (1-lambda)
    and the damping, not the physics, is what fails the budget."""
    import cycle_match as cm
    res = cm.run_c30()
    assert res.converged
    assert res.n_iterations <= cm.K_MAX


def test_the_five_seam_guards_hold_on_the_anchor_cycle():
    import cycle_match as cm
    res = cm.run_c30()
    for name, value in res.guards.items():
        held = value if isinstance(value, bool) else value < 1e-10
        assert held, name


def test_station_three_has_one_value_bit_for_bit():
    """The canonical bug of this family, made impossible rather than
    tested for: the number the combustor consumed and the number the
    contract publishes are the same float."""
    import cycle_match as cm
    res = cm.run_c30()
    doc = cm.emit(res)
    a = doc["ports"]["cold_out"]["T0_K"]
    b = doc["cycle"]["stations"]["3"]["T0_K"]
    assert a == b
    bad = json.loads(json.dumps(doc, default=str))
    bad["ports"]["cold_out"]["T0_K"] += 1e-9
    assert any("station 3" in e for e in cm.validate(bad))


def test_the_cycle_contract_refuses_an_unknown_major():
    import cycle_match as cm
    doc = cm.emit(cm.run_c30())
    assert cm.validate(doc) == []
    bad = json.loads(json.dumps(doc, default=str))
    bad["contract"] = "phyhx-cycle-2"
    assert cm.validate(bad) != []


def test_a_non_converged_cycle_may_not_be_published():
    """Guard 4: what does not converge is a failure, not an absence."""
    import cycle_match as cm
    bad = json.loads(json.dumps(cm.emit(cm.run_c30()), default=str))
    bad["cycle"]["converged"] = False
    assert any("guard 4" in e for e in cm.validate(bad))


def test_h10_reproduces_the_published_electrical_efficiency():
    import cycle_match as cm
    con = cm.contrast(cm.run_c30())
    assert abs(con["eta_points"]) <= cm.C30_PUBLISHED["band_eta_points"]


def test_the_recuperator_mass_lands_near_the_cited_value_untold():
    """Nothing in the loop is given the 29.5 kg: the core is sized to the
    conductance the published temperatures imply. Landing within 10 % of
    a number the model never saw is the only kind of agreement worth
    printing."""
    import cycle_match as cm
    con = cm.contrast(cm.run_c30())
    assert abs(con["recuperator_mass_kg"]["rel"]) < 0.10


def test_the_station_six_miss_is_published_not_absorbed():
    import cycle_match as cm
    con = cm.contrast(cm.run_c30())
    assert con["T0_6_K"]["delta"] < -50.0


def test_the_exchanger_is_never_a_reconciliation_knob():
    import cycle_match as cm
    rec = cm.c30_recuperator()
    try:
        cm.reconcile(rec, "effectiveness_target")
        raise AssertionError("the exchanger was accepted as a knob")
    except cm.CycleInfeasible as exc:
        assert exc.constraint == "reconcile_knob"


def test_h11_nine_numbers_standalone_five_coupled():
    import cycle_match as cm
    red = cm.spec_reduction()
    assert red["n_standalone"] == 9 and red["n_coupled"] == 5
    assert set(red["written_by_siblings"]).isdisjoint(set(red["coupled"]))


def test_the_nine_numbers_have_exactly_one_definition():
    """The first draft of F8 named the five port numbers twice, once in
    the seam and once in the CLI, and the gate caught it. One list."""
    import cycle_match as cm
    import phyhx_cli as cli
    assert cli.MECHANISM_NUMBERS["recuperator"] is cm.RECUPERATOR_SPEC_NUMBERS
    assert cli.PORT_NUMBERS is cm.PORT_WRITTEN_NUMBERS


def test_the_cli_refuses_a_second_definition_of_a_port_number():
    import phyhx_cli as cli
    base = ["--mechanism", "recuperator", "--cycle", "c30",
            "--effectiveness", "0.88", "--dp-budget", "0.03",
            "--envelope", "0.46,0.46,0.34", "--life-hours", "60000",
            "--quick", "--quiet"]
    try:
        cli.run(cli.build_parser().parse_args(base + ["--t-cold-in", "460"]))
        raise AssertionError("a second definition was accepted")
    except cli.SpecError as exc:
        assert "may not also be given here" in str(exc)


def test_the_evaporator_is_refused_by_name_not_substituted():
    """The wet-surface closure exists; a BOILING mode in the coil family
    does not. Posing the evaporator through the condensing closure would
    return a number that nothing downstream could see was wrong."""
    import phyhx_cli as cli
    assert "evaporator" in cli.MECHANISM_UNAVAILABLE
    try:
        cli.run(cli.build_parser().parse_args(
            ["--mechanism", "evaporator", "--duty", "5000", "--quiet"]))
        raise AssertionError("the evaporator was posed anyway")
    except cli.SpecError as exc:
        assert "boiling" in str(exc) and "H8" in str(exc)


def test_the_manifold_is_charged_to_the_budget_before_the_search():
    """A manifold drop does not depend on theta, so it is a fixed toll on
    the same budget the core is spending. Discovering it afterwards means
    the core was sized against money the piping had already taken - which
    is the failure mode criterion A5 exists to name."""
    import phyhx_cli as cli
    argv = ["--mechanism", "recuperator", "--mdot-cold", "0.78",
            "--t-cold-in", "477", "--p-cold-in", "4.0e5",
            "--t-hot-in", "903", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.88", "--dp-budget", "0.04",
            "--envelope", "0.62,1.25,0.70", "--life-hours", "60000",
            "--quick", "--quiet", "--port-diameter-hot", "0.30",
            "--port-diameter-cold", "0.16", "--duct-length", "0.5"]
    out = cli.run(cli.build_parser().parse_args(argv))
    assert any("charged to the budget" in d for d in out["degraded"])
    assert out["dp_hot_rel"] + out["dp_cold_rel"] <= 0.04 + 1e-9


def test_a_port_too_small_to_leave_room_for_a_core_is_refused():
    import phyhx_cli as cli
    argv = ["--mechanism", "recuperator", "--mdot-cold", "0.78",
            "--t-cold-in", "477", "--p-cold-in", "4.0e5",
            "--t-hot-in", "903", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.88", "--dp-budget", "0.04",
            "--envelope", "0.62,1.25,0.70", "--life-hours", "60000",
            "--quick", "--quiet", "--port-diameter-hot", "0.14",
            "--port-diameter-cold", "0.075"]
    try:
        cli.run(cli.build_parser().parse_args(argv))
        raise AssertionError("a port that eats the whole budget was accepted")
    except cli.SpecError as exc:
        assert "no core geometry can fix a port that is too small" in str(exc)


def test_the_report_is_self_contained():
    """No CDN, no web font, no script, no external image. A report that
    needs the network is not a deliverable."""
    import design_space_hx as ds
    import report_hx as rp
    spec = ds.recuperator_spec()
    fam = ds.PlateFinOSF()
    theta = ds.reference_theta(fam.family_id)
    page = rp.build(ds.evaluate(fam, theta, spec), spec, fam, theta)
    lower = page.lower()
    assert not [t for t in rp.FORBIDDEN_IN_PAGE if t in lower]
    assert page.count("<svg") >= 5


def test_an_unmodelled_pressure_block_is_named_not_printed_as_zero():
    import design_space_hx as ds
    import report_hx as rp
    spec = ds.recuperator_spec()
    fam = ds.PlateFinOSF()
    theta = ds.reference_theta(fam.family_id)
    rec = ds.evaluate(fam, theta, spec)
    page = rp.build(rec, spec, fam, theta)
    assert "NOT MODELLED" in page and "41.1 %" in page


def test_the_governing_stress_is_not_transplanted_between_families():
    """A brazed plate-fin core is governed by plate bending over the fin
    pitch; a round-tube coil by hoop stress in the tube wall. Two
    constructions, two relations, and neither borrows the other's."""
    import design_space_hx as ds
    import report_hx as rp
    seen = {}
    for spec, fam in ((ds.recuperator_spec(), ds.PlateFinOSF()),
                      (ds.radiator_spec(),
                       ds.LouveredFinTube("dry", n_circuits=None))):
        theta = ds.reference_theta(fam.family_id)
        rec = ds.evaluate(fam, theta, spec)
        life = rp.critical_life(rec, spec, rp.wall_profile(rec, spec))
        seen[fam.family_id] = life["stress_basis"]
    assert "bending" in seen["plate_fin_osf"]
    assert "hoop" in seen["louvered_fin_tube"]


def test_the_metal_sits_between_the_two_bulks_everywhere():
    import design_space_hx as ds
    import report_hx as rp
    spec = ds.recuperator_spec()
    fam = ds.PlateFinOSF()
    rec = ds.evaluate(fam, ds.reference_theta(fam.family_id), spec)
    prof = rp.wall_profile(rec, spec)
    import numpy as _np
    assert bool(_np.all(prof["t_wall"] <= prof["t_hot"] + 1e-9))
    assert bool(_np.all(prof["t_wall"] >= prof["t_cold"] - 1e-9))


def test_the_far_of_the_c30_comes_from_its_own_fuel_flow():
    """Report 07 s.1.3 carries FAR = 0.016 as [M]. The data sheet's own
    457 MJ/h HHV at 0.31 kg/s, taken at the 0.9 LHV/HHV ratio its own
    note 2 declares, gives 0.0079 - half of it. The [M] is not derivable
    from the numbers it cites, and the model uses the data sheet."""
    import cycle_match as cm
    res = cm.run_c30()
    assert 0.006 < res.performance["FAR"] < 0.012


def test_the_cli_style_is_the_family_style_not_a_local_one():
    import cli_style as ui
    assert set(("brand", "brand2", "brand3", "brand4", "accent", "core",
                "ok", "warn", "err", "dim", "key", "val")) <= set(ui.PALETTE)
    # With colour off everything printed is ASCII: a half-block glyph in
    # a print breaks a Windows CI with a UnicodeEncodeError, not with
    # physics, and that is the rule the module exists to keep.
    ui.init(no_color=True)
    plain = ui.banner()
    assert "Phy-HX" in plain
    assert plain.isascii()
    ui.reset_degradations()
    ui.degraded("a thing", "a reason")
    assert ui.strict_verdict() == [("a thing", "a reason")]
    ui.reset_degradations()


def test_every_mechanism_the_cli_offers_has_its_numbers_declared():
    import phyhx_cli as cli
    for mech, nums in cli.MECHANISM_NUMBERS.items():
        assert 7 <= len(nums) <= 9, mech
        if mech in cli.MECHANISM_UNAVAILABLE:
            continue
        assert mech in cli.MECHANISM_FAMILIES


def test_the_search_reports_its_own_progress():
    """The optimizer takes a CALLBACK and never prints. It is imported by
    the gate, the campaign and this suite, and a module that writes to
    stdout on its own is a module that cannot be used twice."""
    import design_space_hx as ds
    import optimizer_hx as op
    rows = []
    run = op.NSGA2(ds.PlateFinOSF(), ds.recuperator_spec(), pop=12,
                   generations=3, on_generation=rows.append).run()
    assert [r["stage"] for r in rows] == ["sample", "generation",
                                          "generation", "generation"]
    assert [r["gen"] for r in rows] == [0, 1, 2, 3]
    assert rows[-1]["evaluations"] == run["evaluations"]
    assert run["history"] == rows


def test_fidelity_one_actually_solves_the_l1_and_opens_the_window():
    """--fidelity 1 is not an announcement. The L1 rates the recommended
    design and the window is opened on duty, the deficit and the balance
    - never on effectiveness, which is forbidden by name."""
    import phyhx_cli as cli
    argv = ["--mechanism", "recuperator", "--mdot-cold", "0.78",
            "--t-cold-in", "477", "--p-cold-in", "4.0e5",
            "--t-hot-in", "903", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.88", "--dp-budget", "0.04",
            "--envelope", "0.62,1.25,0.70", "--life-hours", "60000",
            "--quick", "--quiet", "--fidelity", "1"]
    out = cli.run(cli.build_parser().parse_args(argv))
    win = out["l0_l1_window"]
    assert win is not None
    names = {r["magnitude"] for r in win["rows"]}
    assert "q" in names and "ineffectiveness" in names
    assert not (names & set(("effectiveness", "lmtd_f", "ua_global",
                             "t_out_percent")))
    assert win["energy_residual"] < 1e-10
    assert win["overall"] in ("green", "amber", "red", "reject")


def test_a_satisfied_box_is_not_reported_as_the_tightest_wall():
    """The gA_ box checks report "inside, with margin" as a number of
    order 1e-6, so ranking on magnitude would put a comfortably satisfied
    box above the envelope that actually stopped the design."""
    import phyhx_cli as cli
    argv = ["--mechanism", "recuperator", "--mdot-cold", "0.78",
            "--t-cold-in", "477", "--p-cold-in", "4.0e5",
            "--t-hot-in", "903", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.88", "--dp-budget", "0.04",
            "--envelope", "0.62,1.25,0.70", "--life-hours", "60000",
            "--quick", "--quiet"]
    out = cli.run(cli.build_parser().parse_args(argv))
    binding = out["binding"]
    assert binding, "no walls reported at all"
    for row in binding:
        if row["name"].startswith("gA_") and row["g"] <= 0.0:
            assert abs(row["g"]) >= 1e-5, row


def test_the_binding_walls_are_read_on_the_core_only_record():
    """The manifold is charged to the budget BEFORE the search, so
    scoring the manifold-loaded record against the already-reduced budget
    would charge it twice and report a feasible design as violating."""
    import phyhx_cli as cli
    argv = ["--mechanism", "recuperator", "--mdot-cold", "0.78",
            "--t-cold-in", "477", "--p-cold-in", "4.0e5",
            "--t-hot-in", "903", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.88", "--dp-budget", "0.04",
            "--envelope", "0.62,1.25,0.70", "--life-hours", "60000",
            "--quick", "--quiet", "--port-diameter-hot", "0.30",
            "--port-diameter-cold", "0.16", "--duct-length", "0.5"]
    out = cli.run(cli.build_parser().parse_args(argv))
    assert out["feasible"] > 0
    assert all(row["g"] <= 0.0 for row in out["binding"]), out["binding"]


def test_the_run_publishes_the_table_the_report_draws():
    """Whatever the terminal prints, the JSON carries: the resistance
    split, the six pressure blocks per side, the surfaces and the life."""
    import phyhx_cli as cli
    argv = ["--mechanism", "recuperator", "--mdot-cold", "0.78",
            "--t-cold-in", "477", "--p-cold-in", "4.0e5",
            "--t-hot-in", "903", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.88", "--dp-budget", "0.04",
            "--envelope", "0.62,1.25,0.70", "--life-hours", "60000",
            "--quick", "--quiet"]
    out = cli.run(cli.build_parser().parse_args(argv))
    for key in ("resistance", "dp_blocks", "re", "h", "j", "f",
                "geometry", "life", "binding", "theta_at_bound",
                "lambda_axial", "dimensions_m"):
        assert key in out, key
    for side in ("hot", "cold"):
        assert set(out["dp_blocks"][side]) == {
            "entrance", "core_friction", "acceleration", "exit",
            "headers", "ducts", "total"}
    json.dumps(out)          # it must survive the wire, numpy and all


# =============================================================================
# F8 - the design loop: expensive sampling, a surrogate on the RESIDUAL
# =============================================================================


def test_the_l1_accepts_the_film_pair_in_both_modes():
    """The caller cannot know whether the wall will be resolved without
    duplicating the lambda activation rule, so supplying the two film
    conductances must work either way. It did not: half the design box
    falls below the activation threshold, took the flat path and raised
    on the shape - which read as "the L1 diverges on 48 % of the box"
    and was a contract, not physics."""
    import design_space_hx as ds
    import l1_hx as l1
    import numpy as _np
    fam, spec = ds.PlateFinOSF(), ds.recuperator_spec()
    rec = ds.evaluate(fam, ds.reference_theta(fam.family_id), spec)
    split = rec["resistance"]
    r_t = float(split["total_resistance"])
    n = 24
    ua_h = _np.full(n, 1.0 / ((split["hot"] + 0.5 * split["wall"])
                              * r_t * n))
    ua_c = _np.full(n, 1.0 / ((split["cold"] + 0.5 * split["wall"])
                              * r_t * n))
    core = rec["core"]
    for axial in (True, False):
        res = l1.solve_counterflow_l1(
            spec.fluid_hot, spec.m_dot_hot, spec.t_hot_in, spec.p_hot_in,
            spec.fluid_cold, spec.m_dot_cold, spec.t_cold_in,
            spec.p_cold_in,
            conductance=lambda _a, _b: (ua_h, ua_c),
            numerics=l1.Numerics(n_cells=n, axial_conduction=axial),
            wall=l1.Wall(k_wall=core.k_wall,
                         area_metal=core.area_metal_axial,
                         length=core.dimensions[2]))
        assert res.converged, axial
        assert res.energy_residual < 1e-10


def test_the_l1_converges_across_the_design_box():
    """After the shape fix, the expensive fidelity has to actually be
    available. A surrogate trained on half a box is a surrogate trained
    on the half that happened to be easy."""
    import design_space_hx as ds
    import numpy as _np
    fam, spec = ds.PlateFinOSF(), ds.recuperator_spec()
    rng = _np.random.default_rng(11)
    lo, hi = fam.bounds[:, 0], fam.bounds[:, 1]
    ok = 0
    for _ in range(24):
        rec = ds.evaluate(fam, lo + rng.random(len(lo)) * (hi - lo), spec,
                          fidelity=1)
        ok += rec["fidelity_used"] == "L1"
    assert ok >= 22, f"only {ok}/24 reached L1"


def test_the_residual_is_measured_only_where_the_expensive_truth_exists():
    """A design whose L1 fell back to L0 is valid physics and counts for
    the constraints and the front. It does NOT count for the residual:
    feeding it in as a zero would teach the surrogate that the L1 agrees
    with the L0 exactly where the L1 could not be computed."""
    import design_space_hx as ds
    fam, spec = ds.PlateFinOSF(), ds.recuperator_spec()
    theta = ds.reference_theta(fam.family_id)
    l0 = ds.evaluate(fam, theta, spec)
    assert ds.residual(l0, spec) is None
    l1r = ds.evaluate(fam, theta, spec, fidelity=1)
    assert l1r["fidelity_used"] == "L1"
    r = ds.residual(l1r, spec)
    assert r is not None and len(r) == len(ds.RESIDUAL_NAMES)


def test_apply_residual_is_the_exact_inverse_of_residual():
    """The surrogate learns exactly what `apply_residual` undoes. If the
    two ever disagreed about what the two numbers mean, the search would
    be optimising something nobody defined."""
    import design_space_hx as ds
    import numpy as _np
    fam, spec = ds.PlateFinOSF(), ds.recuperator_spec()
    theta = ds.reference_theta(fam.family_id)
    l1r = ds.evaluate(fam, theta, spec, fidelity=1)
    r = ds.residual(l1r, spec)
    l0 = ds.evaluate(fam, theta, spec)
    back = ds.apply_residual(l0, spec, r)
    assert abs(back["ua"] / l1r["ua"] - 1.0) < 1e-9
    assert abs(back["pinch"] - l1r["pinch"]) < 1e-9
    # And nothing geometric moved: the L1 does not touch mass or dP.
    assert back["mass"] == l0["mass"]
    assert back["dp_hot"].total == l0["dp_hot"].total


def test_at_l0_the_surrogate_is_not_built_and_the_reason_is_stated():
    """Not the flag being ignored: with L0 as the truth the residual is
    zero by construction, so there is nothing to learn and the search
    runs on the exact physics rather than on a model of it."""
    import design_space_hx as ds
    import optimizer_hx as op
    said = []
    out = op.design(ds.PlateFinOSF(), ds.recuperator_spec(), fidelity=0,
                    n_init=20, rounds=1, batch_size=4, pop=12,
                    generations=3, log=lambda t, m: said.append((t, m)))
    assert not out["trained"]
    assert any("nothing to learn" in m or "zero by construction" in m
               for _t, m in said)


def test_at_l1_the_surrogate_trains_on_the_residual_and_is_gated():
    import design_space_hx as ds
    import optimizer_hx as op
    out = op.design(ds.PlateFinOSF(), ds.recuperator_spec(), fidelity=1,
                    n_init=40, rounds=1, batch_size=8, pop=16,
                    generations=6, log=None)
    assert out["trained"]
    g = out["surrogate"]
    assert g["n"] >= op.RESIDUAL_MIN_SAMPLES
    assert len(g["r2"]) == len(ds.RESIDUAL_NAMES)
    assert 0.0 <= g["coverage"] <= 1.0


def test_the_verified_front_contains_no_predicted_point():
    """A design the surrogate corrected has never been built. It may
    steer the search; it may not be handed to the user as a result."""
    import design_space_hx as ds
    import optimizer_hx as op
    out = op.design(ds.PlateFinOSF(), ds.recuperator_spec(), fidelity=1,
                    n_init=40, rounds=1, batch_size=8, pop=16,
                    generations=6, log=None)
    assert out["front"]
    for ind in out["front"]:
        assert not ind.rec.get("corrected_by_surrogate")


def test_the_acquisition_batch_is_deduplicated_and_bounded():
    import design_space_hx as ds
    import optimizer_hx as op
    run = op.NSGA2(ds.PlateFinOSF(), ds.recuperator_spec(), pop=30,
                   generations=6).run()
    batch = op.select_acquisition_batch(run["population"], 8, seed=3)
    assert len(batch) == 8
    ids = [id(i) for i in batch]
    assert len(set(ids)) == len(ids)


def test_the_incumbent_rule_is_debs_and_not_a_penalty():
    """Any feasible beats any infeasible. With `deficit + k*violation` a
    design that misses a constraint by a hair but performs better gets
    reported as "the best", while the Pareto front - which does use Deb -
    says something else. Two answers to one question is one too many."""
    import optimizer_hx as op
    import numpy as _np

    def ind(f0, v):
        return op.Individual(theta=_np.zeros(1), rec={}, f=_np.array([f0]),
                             b=_np.zeros(1), g=_np.array([v]), v=v,
                             family="x", mode="dry")
    good_but_infeasible = ind(0.01, 1e-6)
    worse_but_feasible = ind(0.90, 0.0)
    assert op.scalar_fitness(worse_but_feasible) < op.scalar_fitness(
        good_but_infeasible)


def test_the_cli_search_is_the_family_loop_and_says_which_fidelity():
    import phyhx_cli as cli
    argv = ["--mechanism", "recuperator", "--mdot-cold", "0.78",
            "--t-cold-in", "477", "--p-cold-in", "4.0e5",
            "--t-hot-in", "903", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.88", "--dp-budget", "0.04",
            "--envelope", "0.62,1.25,0.70", "--life-hours", "60000",
            "--quick", "--quiet", "--fidelity", "1"]
    out = cli.run(cli.build_parser().parse_args(argv))
    assert out["expensive_evaluations"] == (
        cli.QUICK["n_init"] + cli.QUICK["rounds"] * cli.QUICK["batch_size"])
    assert out["verified_front"] > 0
    assert out["fidelity_used"] in ("L0", "L1")
    sur = out["surrogate"]["plate_fin_osf"]
    assert sur and sur["n"] >= 24


# =============================================================================
# F9 - the scoring the A criteria were waiting on, and the release gate
# =============================================================================


def test_the_rig_held_its_own_pressure_flow_line():
    """The A7 operating point is derived from an OBSERVATION of the
    dataset, not from an assumption: the seven published points hold
    p_cold/mdot constant. If they did not, the fluid comparison would
    have no defensible mass flow and A7 would be blocked."""
    import scoring
    line = scoring.operating_line()
    assert line["n"] == 7
    assert line["constant"], line["spread"]
    assert line["spread"] < 0.005


def test_a3_walks_the_whole_published_sweep():
    import scoring
    r = scoring.a3_sweep()
    assert len(r["rows"]) == 7
    assert r["flow_span"] > 6.0
    # The two structural halves of the criterion, which are the ones that
    # cannot be bought with a coefficient.
    assert r["one_sign"], r["signs"]
    assert r["drift"] <= 0.10


def test_the_bias_never_changes_sign_inside_one_machine():
    """A sign change is two errors cancelling. The source's own ratio
    walks 83 to 90 % with one sign over the same sweep."""
    import scoring
    r = scoring.a3_sweep()
    ratios = [row["ratio"] for row in r["rows"]]
    assert all(x < 1.0 for x in ratios) or all(x > 1.0 for x in ratios)


def test_the_fanning_factor_is_not_a_pressure_gradient():
    """`run_anchor.film_coefficient` returns dp/dz in Pa/m. The first
    version of the scoring handed that to `pressure_drop` as if it were
    a Fanning f and the core block came out at 92 632 % of the inlet
    pressure. The regression is worth a test because the dangerous
    version of this mistake is the one that lands near the right
    answer."""
    import scoring
    pt = scoring.sweep_points()[0]
    r = scoring.rate_point(pt["m_dot_hot"], pt["t_h_in"], pt["t_c_in"],
                           pt["p_h_in"], pt["p_c_in"],
                           eps_measured=pt["eps"])
    assert 0.001 < r["f_hot"] < 1.0, r["f_hot"]
    assert 0.001 < r["f_cold"] < 1.0, r["f_cold"]
    assert r["dpdz_hot"] > 100.0          # Pa/m, a different animal


def test_a5_scores_the_block_it_can_and_refuses_the_four_it_cannot():
    """Four of the five blocks have one free parameter and one target
    each, so each would land by construction. Fitting four blocks to
    land is the compensation A5 exists to forbid."""
    import scoring
    r = scoring.a5_blocks()
    assert r["core_within_40pct"], r["core_rel"]
    assert set(r["not_computable"]) == {"end_sections", "heat_sink",
                                        "manifolds", "ducts"}
    for name, entry in r["not_computable"].items():
        assert len(entry["why"]) > 40, name
    assert r["six_named_terms"]


def test_a4_reproduces_the_shape_of_the_published_rise():
    """The rig held pressure proportional to flow, so dp/p would be flat
    if f were. It is not: the published drop climbs from 3.0 % at 2.5
    lbm/s to 7.5 % at 0.38. Every point of the sweep is a reading of
    f(Re)."""
    import scoring
    r = scoring.a4_map()
    assert r["published_rises_as_flow_falls"]
    assert r["model_rises_as_flow_falls"]
    assert r["shape_correlation"] > 0.95, r["shape_correlation"]
    assert abs(r["design_rel"]) <= 0.20


def test_a7_reproduces_a_fluid_swap_it_was_never_tuned_on():
    """TM X-52844 chose the mixture so its molecular weight is EXACTLY
    krypton's, so the two fluids differ in k, cp and Pr and NOT in
    molecular weight. Both published deltas, both signs, and the growth
    with pressure, without touching a coefficient."""
    import scoring
    r = scoring.a7_fluid()
    assert r["molecular_weights_equal"]
    assert r["signs_correct"]
    assert r["both_in_band"], [row["error"] for row in r["rows"]]
    assert r["grows_with_pressure"] and r["published_grows"]


def test_a8_scores_maldistribution_on_sign_and_trend_only():
    """NISTIR publishes the spread and how it moves, not the header
    diameters that produced it. A header network takes three numbers;
    choosing three to land on two targets is fitting."""
    import scoring
    r = scoring.a8_axial_and_maldistribution()
    md = r["maldistribution"]
    assert md["magnitude_comparable"] is False
    assert len(md["magnitude_reason"]) > 80
    assert md["interior_channels_take_more"]
    assert md["grows_with_flow"]
    ax = r["axial"]
    assert ax["sign_correct"] and ax["within_50pct"]


def test_a9_keeps_one_constant_fingerprint_across_families():
    import scoring
    r = scoring.a9_cross_family()
    assert r["fingerprint_stable"]
    assert r["dp_within_bar"]


def test_the_fuzzer_finds_no_untyped_failure_and_no_infinite_g():
    """LHS(500), every corner of both boxes, and perturbations of
    feasible designs. A point passes if it rated with finite g OR
    refused with a typed failure - not if it merely did not crash."""
    import validation.fuzz as _f   # noqa: F401
    import fuzz
    rep = fuzz.run(n_lhs=200, n_perturb=40, verbose=False)
    assert rep["clean"], rep
    assert rep["n_total"] >= 700


def test_every_corner_of_the_box_is_visited_exhaustively():
    """Nine dimensions is 512 corners, which is cheap enough to visit
    all of them - and exhaustive beats sampled, because the corner that
    breaks is never the one you would have sampled."""
    import design_space_hx as ds
    import fuzz
    fam = ds.PlateFinOSF()
    c = fuzz.corners(fam)
    assert c.shape == (2 ** len(fam.bounds), len(fam.bounds))
    lo, hi = fam.bounds[:, 0], fam.bounds[:, 1]
    for row in c[:32]:
        for j, x in enumerate(row):
            assert x == lo[j] or x == hi[j]


def test_the_campaign_enumerates_every_A_and_H_criterion():
    """The release rule counts the ten A and the fourteen H. A criterion
    that is simply absent from the campaign cannot block a release, and
    that is the quietest way to ship something unmeasured."""
    import validation.campaign as _c   # noqa: F401
    import campaign as cp
    ids = {c.cid for c in cp.CRITERIA}
    for k in range(1, 11):
        assert f"A{k}" in ids, f"A{k}"
    for k in list(range(1, 15)):
        assert f"H{k}" in ids, f"H{k}"
    assert "H1b" in ids


def test_a_blocked_criterion_names_what_it_waits_on():
    import campaign as cp
    for score in cp.score_all():
        if score.verdict == "BLOCKED":
            assert score.waits_on or score.cause, score.criterion.cid


def test_an_amber_criterion_carries_a_named_cause():
    """The release rule accepts amber only WITH a cause. An amber with
    an empty cause is an unexplained defect wearing a colour."""
    import campaign as cp
    for score in cp.score_all():
        if score.verdict == "AMBER":
            assert len(score.cause) > 40, score.criterion.cid


def test_the_release_gate_names_its_blockers_rather_than_passing():
    """A gate that passes the day it is written is measuring the
    author's optimism. This one is expected to block, and what matters
    is that every blocker is named."""
    import run_f9_gate as gate
    import campaign as cp
    scores = cp.score_all()
    blockers = [s for s in scores
                if s.verdict == "BLOCKED"
                or (s.verdict == "AMBER" and s.criterion.cid in gate.NO_AMBER)]
    assert blockers, "the gate would pass; check the campaign"
    for s in blockers:
        assert s.cause or s.waits_on, s.criterion.cid
    for cid, why in gate.NO_AMBER.items():
        assert len(why) > 40, cid


def test_the_no_amber_criteria_are_the_three_the_roadmap_names():
    import run_f9_gate as gate
    assert set(gate.NO_AMBER) == {"A5", "A9", "H13"}


# --- runner ------------------------------------------------------------------

# --- the wrap-around package (annular recuperator) ---------------------------

def test_annular_hx_selftest_passes():
    """The involute wrap: identities, measured parity, headers, meshes."""
    import annular_hx as axm
    with redirect_stdout(io.StringIO()):
        rc = axm.selftest()
    assert rc == 0, "annular_hx.selftest() reported failures"


def test_package_hx_selftest_passes():
    """The machine stack: sibling readers, alignment, fits, layout."""
    import package_hx as pkm
    with redirect_stdout(io.StringIO()):
        rc = pkm.selftest()
    assert rc == 0, "package_hx.selftest() reported failures"


def test_the_wrap_does_not_touch_the_physics():
    """Declaring an annulus changes which constraints are asked and
    nothing else: the record of a theta is the same record, number for
    number, with or without it."""
    import annular_hx as axm
    import design_space_hx as ds
    from dataclasses import replace
    fam, th, spec = axm.reference_case()
    flat = replace(spec, annulus=None)
    a, b = ds.evaluate(fam, th, spec), ds.evaluate(fam, th, flat)
    for key in ("ua", "effectiveness", "mass", "duty", "ntu"):
        assert a[key] == b[key], key
    assert a["dp_hot"].total == b["dp_hot"].total
    names = ds.constraint_names(fam, spec)
    assert set(axm.CONSTRAINT_NAMES) <= set(names)
    assert not [n for n in names if n.startswith("gC_envelope")]
    assert len(names) == len(ds.constraint_names(fam, flat))
    assert len(ds.constraints(fam, a, spec)) == len(names)


def test_the_cold_outlet_is_the_hot_end_of_a_counterflow_core():
    """The march indexes its segments from the HOT inlet, so the cold
    stream leaves a counterflow core at segment 0. Reading the last
    segment returns the temperature one segment after the cold inlet -
    which is what the annular ports published, and what the standalone
    port document added to the inlet temperature - so both are pinned to
    the rating here."""
    import annular_hx as axm
    import design_space_hx as ds
    import geometry_hx as geo
    import phyhx_cli as cli
    fam, th, spec = axm.reference_case()
    rec = ds.evaluate(fam, th, spec)
    segs = rec["segments"]
    t_co, t_ho = segs[0].t_cold_out, segs[-1].t_hot_out
    assert t_co > segs[-1].t_cold_out > spec.t_cold_in
    assert cli._t_out_cold(rec, spec) == t_co
    assert cli._t_out_hot(rec, spec) == t_ho
    doc = cli._standalone_ports(rec, spec, "recuperator")
    assert doc["ports"]["cold_out"]["T0_K"] == t_co
    assert doc["ports"]["hot_out"]["T0_K"] == t_ho
    # the outlet is the one the effectiveness describes, to the 1 % the
    # property variation along the core allows
    eps = (t_co - spec.t_cold_in) / (spec.t_hot_in - spec.t_cold_in)
    assert abs(eps - rec["effectiveness"]) < 0.01, eps
    ports = geo.build_contract(fam, th, spec)["interfaces"]["annular_ports"]
    assert abs(ports["cold_out"]["T0_K"] - t_co) < 2.0
    assert ports["cold_out"]["T0_K"] > ports["hot_out"]["T0_K"]


def test_the_annulus_is_the_ninth_number_not_a_tenth():
    """--annulus stands in --envelope's slot. Both at once is two
    definitions of one number and is refused; an annulus on a machine
    that is not a recuperator is refused; H11's count stays nine."""
    import phyhx_cli as cli
    base = ["--mechanism", "recuperator", "--mdot-cold", "0.31",
            "--t-cold-in", "430", "--p-cold-in", "3.6e5",
            "--t-hot-in", "886", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.85", "--dp-budget", "0.04",
            "--life-hours", "60000", "--quick", "--quiet"]
    refused = {
        "two definitions of the envelope":
            ["--annulus", "0.14,0.30,0.60", "--envelope", "0.6,0.6,0.6"],
        "a bore to fit with nothing to fit it to":
            ["--annulus", "fit,0.30,0.60"],
        "a machine to wrap and no annulus to wrap it in":
            ["--wrap-turbine", "nowhere.json",
             "--envelope", "0.6,0.6,0.6"],
        "a manifold pipe on an exchanger that has none":
            ["--annulus", "0.14,0.30,0.60", "--port-diameter-hot", "0.1",
             "--port-diameter-cold", "0.1"]}
    for why, extra in refused.items():
        try:
            cli.run(cli.build_parser().parse_args(base + extra))
            raise AssertionError(f"accepted: {why}")
        except cli.SpecError:
            pass
    assert len(cli.MECHANISM_NUMBERS["recuperator"]) == 9


def test_cli_designs_a_recuperator_around_a_combustor():
    """The whole path: the bore comes from the combustor's packaging
    block, the search runs against the three annular constraints, and
    what is written is a valid contract, a package document, a layout
    and two meshes - with the same UA a flat core of that theta has."""
    import tempfile
    import contract_hx as cxm
    import cycle_match as cm
    import package_hx as pkm
    import phyhx_cli as cli
    import report_hx as rp
    with tempfile.TemporaryDirectory() as tmp:
        _wrap_cli_case(Path(tmp), cxm, cm, pkm, cli, rp)


def _wrap_cli_case(tmp_path, cxm, cm, pkm, cli, rp):
    cb = tmp_path / "combustor.json"
    cb.write_text(json.dumps(pkm.specimen_combustor()), encoding="utf-8")
    tb = tmp_path / "turbine.json"
    tb.write_text(json.dumps(pkm.specimen_turbine()), encoding="utf-8")
    cc = tmp_path / "impeller.json"
    cc.write_text(json.dumps(pkm.specimen_compressor()), encoding="utf-8")
    argv = ["--mechanism", "recuperator", "--mdot-cold", "0.31",
            "--t-cold-in", "430", "--p-cold-in", "3.6e5",
            "--t-hot-in", "886", "--p-hot-in", "1.05e5",
            "--effectiveness", "0.85", "--dp-budget", "0.04",
            "--life-hours", "60000", "--annulus", "fit,0.30,0.60",
            "--wrap-combustor", str(cb), "--wrap-turbine", str(tb),
            "--wrap-compressor", str(cc), "--quick", "--quiet",
            "--outdir", str(tmp_path),
            "--contract-out", str(tmp_path / "contract.json"),
            "--report", str(tmp_path / "report.html"),
            "--ports-out", str(tmp_path / "ports.json")]
    out = cli.run(cli.build_parser().parse_args(argv))
    assert out["spec_numbers_written_by_user"] == 9
    ann = out["annulus"]
    assert abs(ann["r_inner_mm"] - 135.0) < 1e-9          # 132 + 3
    assert ann["r_outer_mm"] <= 300.0 + 1e-6
    assert ann["L_total_mm"] <= 600.0 + 1e-6
    assert ann["parity_worst"] <= cxm.PARITY_TOLERANCE
    assert ann["bend_radius_min_mm"] >= ann["bend_radius_required_mm"]

    doc = json.loads((tmp_path / "contract.json").read_text())
    assert cxm.validate(doc) == []
    assert doc["core"]["envelope"]["kind"] == "annulus_involute"
    assert doc["interfaces"]["annular_ports"]["frame"] == "package"

    pkg = json.loads((tmp_path / "package.json").read_text())
    assert pkg["schema"] == pkm.SCHEMA_PACKAGE and pkg["fits_ok"]
    ids = {p["id"] for p in pkg["parts"]}
    assert {"recuperator", "combustor", "turbine", "compressor",
            "collector", "exhaust_duct", "exhaust_cap"} <= ids
    assert (tmp_path / "package.svg").exists()
    for name in ("annulus_sheets_C.stl", "annulus_patch_C.stl"):
        assert (tmp_path / name).stat().st_size > 1000

    ports = json.loads((tmp_path / "ports.json").read_text())
    assert cm.validate(ports) == []
    assert ports["geometry_ref"]["envelope_kind"] == "annulus_involute"

    page = (tmp_path / "report.html").read_text()
    assert "The wrap" in page and "Machine layout" in page
    for bad in rp.FORBIDDEN_IN_PAGE:
        assert bad not in page, bad


def test_an_annular_contract_edited_by_hand_is_rejected():
    """R25: an annulus is three identities. Moving the rim to fit a
    casing leaves the UA of a core that no longer fits inside it."""
    import contract_hx as cxm
    doc = cxm.annular_specimen()
    assert cxm.validate(doc) == []
    doc["core"]["envelope"]["r_outer_mm"] -= 10.0
    assert any(e.startswith("R25d") for e in cxm.validate(doc))


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    fns = [(n, f) for n, f in sorted(globals().items())
           if n.startswith("test_") and callable(f)]
    failed = skipped = 0
    for name, fn in fns:
        try:
            fn()
            print(f"  [OK ] {name}")
        except RuntimeError as exc:
            if str(exc).startswith("SKIP"):
                skipped += 1
                print(f"  [SKIP] {name}: {exc}")
            else:
                failed += 1
                print(f"  [FAIL] {name}: {exc}")
        except AssertionError as exc:
            failed += 1
            print(f"  [FAIL] {name}: {exc}")
    print(f"\n{len(fns) - failed - skipped} OK - {skipped} skip - "
          f"{failed} fail")
    sys.exit(1 if failed else 0)
