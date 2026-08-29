"""QUASAR Phy-HX - VV&UQ suite for the structural module (phase F2).

The failure this module exists to prevent is silent, so the suite is
written against silence rather than against arithmetic. Four groups:

  * **the unit traps** - degR/K on Larson-Miller, log10/ln on
    Orr-Sherby-Dorn, and the three incompatible k_p conventions. Each is
    asserted by the FACTOR it produces, not by a tolerance, because the
    whole point is that a swapped unit still returns a plausible number;
  * **the rupture transplant**, with all four detectors of
    docs/f0/f0_1_creep_oxidation.md section 1.4 and an actual simulated
    transplant that must make the magnitude ratio exactly 1.0;
  * **the refusals** - the thinning law above its ceiling, the proof
    factor outside its band, a rupture-only material record;
  * **the invariants** - g finite for degenerate geometry, and the
    (s/t)^2 scaling of the plate that no other Phy project has.

Three checks in here started as failures and turned out to be real
properties of the data rather than bugs in the model; each says so in
its own docstring (`test_ordering_band_is_a_recuperator_band_property`,
`test_kp_default_is_derived_not_transcribed`,
`test_clamped_inverse_would_forge_a_transplant`).

Execution:  pytest test_structures_hx.py -q  (or)  python test_structures_hx.py
"""

from __future__ import annotations

import inspect
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import structures_hx as sx                          # noqa: E402
from interfaces_hx import ContractError, PhyHXError  # noqa: E402

MPA = 1.0e6
C2K = 273.15


def _k(temp_c: float) -> float:
    return temp_c + C2K


# =============================================================================
# 1. Pressure containment - the (s/t)^2 relation
# =============================================================================


def test_plate_bending_reproduces_report_05_worked_numbers():
    """The three printed cases of report 05 section 6.2, to the digit.

    dp = 3.8 bar, k = 0.5. These are the only published numbers for this
    relation anywhere in the family, so they are the regression anchor.
    """
    cases = ((1.9e-3, 3.0e-4, 7.6e6), (3.8e-3, 3.0e-4, 30.5e6),
             (3.8e-3, 1.5e-4, 122.0e6))
    for s, t, expect in cases:
        got = sx.plate_bending_stress(3.8e5, s, t, 0.50)
        assert abs(got / expect - 1.0) < 0.01, (s, t, got, expect)


def test_plate_bending_is_quadratic_in_the_fin_pitch():
    """Doubling the fin spacing to relieve dp QUADRUPLES the stress.

    This is the relation with no equivalent in Phy-AT / CT / AC, and the
    trap it sets is that the cheap way to fix a pressure drop is the fast
    way to overstress the plate.
    """
    base = sx.plate_bending_stress(3.0e5, 2.0e-3, 3.0e-4)
    twice = sx.plate_bending_stress(3.0e5, 4.0e-3, 3.0e-4)
    assert abs(twice / base - 4.0) < 1e-12
    # and quadratic the other way too: halving the plate quadruples it
    thin = sx.plate_bending_stress(3.0e5, 2.0e-3, 1.5e-4)
    assert abs(thin / base - 4.0) < 1e-12
    # linear in dp, so the exponent really is on the geometry
    dbl_p = sx.plate_bending_stress(6.0e5, 2.0e-3, 3.0e-4)
    assert abs(dbl_p / base - 2.0) < 1e-12


def test_plate_coefficient_bounds_are_the_declared_ones():
    assert sx.PLATE_COEFFICIENT["simply_supported"] == 0.50
    assert sx.PLATE_COEFFICIENT["clamped"] == 0.25
    ss = sx.plate_bending_stress(3.8e5, 1.9e-3, 3.0e-4,
                                 sx.PLATE_COEFFICIENT["simply_supported"])
    cl = sx.plate_bending_stress(3.8e5, 1.9e-3, 3.0e-4,
                                 sx.PLATE_COEFFICIENT["clamped"])
    assert ss == 2.0 * cl, "the two bounds must differ by exactly 2"


def test_fin_membrane_is_subcritical_against_the_plate():
    """Report 05: 3.6 MPa in the fin against 7.6 MPa in the plate.

    The ordering is the design message: the fin thickness is not the
    sizing variable, the plate span is.
    """
    s_fin = sx.fin_membrane_stress(3.8e5, 1.9e-3, 1.0e-4)
    s_plate = sx.plate_bending_stress(3.8e5, 1.9e-3, 3.0e-4)
    assert abs(s_fin / 3.6e6 - 1.0) < 0.02
    assert s_fin < s_plate


def test_ug27_and_thin_wall_agree_only_where_r_over_t_is_large():
    """The 0.6*t of UG-27 is what g11's d_o/t <= 20 is protecting."""
    p, r = 2.0e6, 5.0e-3
    thin = 5.0e-4          # d_o/t ~ 22
    thick = 2.0e-3         # d_o/t ~ 7
    a = sx.membrane_stress_ug27(p, r, thin)
    b = sx.hoop_stress_thin_wall(p, r, thin)
    assert abs(a / b - 1.0) < 0.07
    a2 = sx.membrane_stress_ug27(p, r, thick)
    b2 = sx.hoop_stress_thin_wall(p, r, thick)
    assert abs(a2 / b2 - 1.0) > 0.20, \
        "at a thick wall the two forms must visibly disagree"


def test_ug27_thickness_inverts_ug27_pressure():
    t = sx.ug27_thickness(2.0e6, 5.0e-3, 100.0e6)
    assert abs(sx.membrane_stress_ug27(2.0e6, 5.0e-3, t) / 100.0e6 - 1.0) \
        < 1e-9


def test_proof_pressure_band_is_enforced_not_assumed():
    """UG-99 is 1.3; specifications ask up to 1.5; anything else raises."""
    assert sx.proof_pressure(4.0e5, 1.3) == 4.0e5 * 1.3
    assert sx.proof_pressure(4.0e5, 1.5) == 4.0e5 * 1.5
    for bad in (1.0, 1.1, 2.0):
        try:
            sx.proof_pressure(4.0e5, bad)
        except ContractError:
            continue
        raise AssertionError(f"proof factor {bad} was accepted")


def test_proof_pressure_carries_the_stress_ratio():
    assert abs(sx.proof_pressure(4.0e5, 1.3, 0.9) - 4.0e5 * 1.3 * 0.9) < 1e-6


# =============================================================================
# 2. The unit traps
# =============================================================================


def test_larson_miller_kelvin_vs_rankine_differ_by_exactly_1p8():
    """The family's known bug, asserted as a factor and not a tolerance.

    Both calls return something that looks like a Larson-Miller
    parameter. Only the band guard tells them apart.
    """
    t_k, t_h = 973.15, 100.0
    plm_k = sx.larson_miller_kelvin_hours(t_k, t_h)
    plm_r = sx.larson_miller_rankine_hours(t_k * 1.8, t_h)
    assert abs(plm_k - t_k * 22.0) < 1e-9, "C=20, log10, hours"
    assert abs(plm_r / plm_k - 1.8) < 1e-12
    assert sx.LMP_BAND[0] < plm_k < sx.LMP_BAND[1]
    assert plm_r > sx.LMP_BAND[1], "the degR value must fall outside"


def test_plm_band_guard_catches_the_rankine_swap():
    sx.guard_plm_band(sx.larson_miller_kelvin_hours(973.15, 100.0))
    try:
        sx.guard_plm_band(sx.larson_miller_rankine_hours(1751.67, 100.0))
    except ContractError:
        return
    raise AssertionError("the degR parameter passed the band guard")


def test_life_in_rankine_differs_from_kelvin_by_over_a_million():
    """A life computed on the wrong absolute scale is not slightly wrong.

    Anchor a PLM in kelvin/hours, then evaluate the life at a temperature
    mistakenly expressed in degR. The answer moves by nine orders.
    """
    t_k, t_h = 973.15, 100.0
    plm = sx.larson_miller_kelvin_hours(t_k, t_h)
    life_k = sx.life_hours_from_plm_kelvin(plm, t_k)
    life_r = sx.life_hours_from_plm_kelvin(plm, t_k * 1.8)
    assert abs(life_k / t_h - 1.0) < 1e-9
    assert life_k / life_r > 1.0e6, life_k / life_r


def test_orr_sherby_dorn_is_log10_not_ln():
    """The second trap, and the arithmetic that settles it.

    Q/R = 16283 K implies Q = 135 kJ/mol read with `ln` and 312 kJ/mol
    read with `log10`. The source states 332 kJ/mol, so the parameter is
    log10-based; anyone assuming `ln` is out by a factor of 2.303.
    """
    q_log10 = sx.osd_activation_energy(log10_form=True) / 1000.0
    q_ln = sx.osd_activation_energy(log10_form=False) / 1000.0
    assert abs(q_log10 - 312.0) < 3.0, q_log10
    assert abs(q_ln - 135.0) < 2.0, q_ln
    assert abs(q_log10 / q_ln - math.log(10.0)) < 1e-12
    assert abs(q_log10 / 332.0 - 1.0) < 0.10, "log10 reading matches 332"
    assert abs(q_ln / 332.0 - 1.0) > 0.30, "ln reading does not"


def test_kp_mass_gain_conversions_are_exact():
    """1 mg^2 cm^-4 h^-1 = 2.78e-10 g^2 cm^-4 s^-1, both routes to SI."""
    via_mg = sx.kp_mg2_cm4_h_to_si(1.0)
    via_g = sx.kp_g2_cm4_s_to_si(2.7777777778e-10)
    assert abs(via_mg / via_g - 1.0) < 1e-9
    assert abs(via_mg - 1.0e-4 / 3600.0) < 1e-18


def test_one_mg_per_cm2_is_2p74_um_of_metal():
    """The stoichiometric identity behind the whole thinning model.

    (dm/A) * 2.167 / rho, with rho = 7.9 g/cm^3, and it is the arithmetic
    that reproduces the report's own 8.1 um for 253MA at 4 000 h.
    """
    dm = 1.0e-2                          # kg/m2 == 1 mg/cm2
    x = sx.massgain_to_metal_loss(dm)
    assert abs(x * 1e6 - 2.74) < 0.02, x * 1e6
    big = sx.massgain_to_metal_loss(2.95e-2)
    assert abs(big * 1e6 - 8.1) < 0.1, big * 1e6


def test_kp_default_is_derived_not_transcribed():
    """STARTED AS A FAILURE, TURNED OUT TO BE A REAL PROPERTY.

    f0_1_creep_oxidation.md section 5.4 recommends shipping
    `k_p ~ 6.0e-19 m2/s` from the TP347HFG steam fit at 700 C. Deriving
    it from that fit through the module's own conversions gives
    **6.0e-20**, a factor of TEN smaller. The chain is checked here end
    to end against an independent route - the published mass-gain curve
    evaluated at 1 000 h - and the two agree, so the report's constant is
    the one in error, not the conversion.
    """
    assert abs(sx.K_P_DEFAULT / 6.03e-20 - 1.0) < 0.02, sx.K_P_DEFAULT
    # independent route: dm/A = 0.00537*sqrt(t_h) mg/cm2 at 700 C
    dm_1000h = 0.00537 * math.sqrt(1000.0) * 1.0e-2       # kg/m2
    loss_direct = sx.massgain_to_metal_loss(dm_1000h)
    loss_model = math.sqrt(sx.K_P_DEFAULT * 1000.0 * sx.HOUR)
    assert abs(loss_direct / loss_model - 1.0) < 1e-9
    # and the report's value would be 3.16x too much thinning
    assert abs(math.sqrt(6.0e-19 / sx.K_P_DEFAULT) - 3.16) < 0.05
    assert "steam_tube_data_not_foil" in sx.K_P_SOURCE
    assert sx.K_P_BAND[0] < sx.K_P_DEFAULT < sx.K_P_BAND[1]


# =============================================================================
# 3. The oxidative thinning law
# =============================================================================


def test_thinning_law_has_the_root_in_the_right_place():
    """CONVENTIONS L3: t0 - 2*sqrt(k_p*tau), not t0 - 2*k_p*sqrt(tau).

    The two forms are not close, they are not even the same dimension.
    """
    t0, kp, tau = 1.0e-4, sx.K_P_DEFAULT, 45000.0 * sx.HOUR
    got = sx.oxidative_thinning(t0, tau, 923.15, "Cr2O3", kp)
    correct = t0 - 2.0 * math.sqrt(kp * tau)
    wrong = t0 - 2.0 * kp * math.sqrt(tau)
    assert abs(got - correct) < 1e-18
    assert abs(got - wrong) > 1e-9, "the wrong form must not coincide"


def test_thinning_is_monotone_and_starts_at_t0():
    t0 = 1.0e-4
    assert sx.oxidative_thinning(t0, 0.0, 923.15) == t0
    prev = t0
    for hours in (100.0, 1000.0, 10000.0, 45000.0):
        val = sx.oxidative_thinning(t0, hours * sx.HOUR, 923.15)
        assert val < prev
        prev = val


def test_unconverted_mass_gain_constant_produces_nonsense():
    """Feeding k_p in mg^2 cm^-4 h^-1 straight in must not look plausible.

    It gives a thickness many orders of magnitude negative, which the
    section-consumed floor catches immediately. The trap is only silent
    if nobody ever looks, which is what this assertion is for.
    """
    raw = 2.88e-5                      # mg^2 cm^-4 h^-1, unconverted
    bad = sx.oxidative_thinning(1.0e-4, 1000.0 * sx.HOUR, 923.15,
                                "Cr2O3", raw)
    assert bad < -1.0, bad
    good = sx.oxidative_thinning(
        1.0e-4, 1000.0 * sx.HOUR, 923.15, "Cr2O3",
        sx.kp_massgain_to_metal_loss(sx.kp_mg2_cm4_h_to_si(raw)))
    assert 0.0 < good < 1.0e-4


def test_thinning_refuses_above_the_ceiling_instead_of_extrapolating():
    """CONVENTIONS L4 / forbidden item F5.

    At 900 C a chromia-forming foil gains mass LINEARLY. A parabolic
    extrapolation through that transition is optimistic without bound, so
    the law raises a typed refusal rather than returning a number.
    """
    ok = sx.oxidative_thinning(1.0e-4, 100.0 * sx.HOUR, 1073.15, "Cr2O3")
    assert ok < 1.0e-4, "exactly at 800 C the law still evaluates"
    for temp_c in (801.0, 850.0, 900.0, 1000.0):
        try:
            sx.oxidative_thinning(1.0e-4, 100.0 * sx.HOUR, _k(temp_c),
                                  "Cr2O3")
        except sx.ProtectiveRegimeExceeded as exc:
            assert "LINEAR" in str(exc)
            continue
        raise AssertionError(f"parabolic law extrapolated to {temp_c} C")


def test_refusal_is_typed_and_inside_the_family_hierarchy():
    assert issubclass(sx.ProtectiveRegimeExceeded, PhyHXError)
    assert issubclass(sx.MissingStrainCriterion, ContractError)
    assert issubclass(sx.RuptureTransplant, ContractError)


def test_alumina_former_has_a_higher_ceiling():
    """The oxide axis is independent of the strength axis."""
    sx.oxidative_thinning(1.0e-4, 100.0 * sx.HOUR, _k(900.0), "Al2O3")
    assert sx.T_SCALE_CEILING_K["Al2O3"] > sx.T_SCALE_CEILING_K["Cr2O3"]


def test_unknown_scale_former_is_refused():
    try:
        sx.oxidative_thinning(1.0e-4, 1.0, 800.0, "SiO2")
    except ContractError:
        return
    raise AssertionError("an undeclared scale former was accepted")


# =============================================================================
# 4. The creep tables and their inverses
# =============================================================================


def test_producer_table_roundtrips():
    """Table points must come back out of the interpolator unchanged."""
    cases = (("HR120", "plate", 760.0, 1000.0, 85.0),
             ("HR120", "plate", 816.0, 10000.0, 43.0),
             ("HR120", "sheet", 927.0, 100.0, 41.0),
             ("625", "sheet", 816.0, 1000.0, 29.0),
             ("625", "sheet", 704.0, 10.0, 248.0))
    for alloy, form, temp_c, t_h, mpa in cases:
        got = sx.sigma_1pct(alloy, _k(temp_c), t_h, form) / MPA
        assert abs(got / mpa - 1.0) < 0.01, (alloy, temp_c, t_h, got, mpa)


def test_single_point_row_borrows_a_slope_and_says_so():
    """HR-120 plate at 649 C has only the 1 000 h entry.

    It must still evaluate (the design point may not sit on a table
    column) and it must be exact where the datum is.
    """
    exact = sx.sigma_1pct("HR120", _k(649.0), 1000.0, "plate") / MPA
    assert abs(exact - 183.0) < 0.5
    off = sx.sigma_1pct("HR120", _k(649.0), 3000.0, "plate")
    assert 0.0 < off < exact * MPA


def test_time_inverse_is_consistent_with_the_stress_curve():
    for alloy, form, temp_c, t_h in (("625", "sheet", 760.0, 1000.0),
                                     ("HR120", "plate", 816.0, 100.0)):
        sig = sx.sigma_1pct(alloy, _k(temp_c), t_h, form)
        back = sx.time_to_1pct_hours(alloy, _k(temp_c), sig, form)
        assert abs(back / t_h - 1.0) < 0.02, (alloy, temp_c, back, t_h)


def test_foil_request_on_a_sheet_dataset_is_derated_and_labelled():
    """f0 section 3.3: the derate is declared, weak, and visible.

    There is no published "N grains through thickness" rule, so none is
    invented; what is carried is the observable plus a named factor.
    """
    det = sx.sigma_1pct_detail("625", _k(760.0), 1000.0, "foil")
    sheet = sx.sigma_1pct("625", _k(760.0), 1000.0, "sheet")
    assert det.product_form_used == "sheet"
    assert any("foil_derate_declared" in n for n in det.provenance)
    assert abs(det.sigma / (sheet * sx.FOIL_DERATE) - 1.0) < 1e-12
    assert sx.FOIL_DERATE == 0.70


def test_extrapolation_in_time_is_flagged_not_hidden():
    det = sx.sigma_1pct_detail("625", _k(760.0), 45000.0, "sheet")
    assert not det.in_range
    assert any("extrapolated" in n for n in det.provenance)


def test_every_creep_point_carries_its_mark_and_source():
    det = sx.sigma_1pct_detail("HR120", _k(816.0), 1000.0, "plate")
    assert det.mark == "[V]" and "HAYNES" in det.source
    det347 = sx.sigma_1pct_detail("347", _k(732.0), 160.0, "foil")
    assert det347.mark.startswith("[M]"), "the 347 law is a model, not a read"
    assert "ORNL" in det347.source


# =============================================================================
# 5. THE HARD CHECK - four detectors
# =============================================================================


def test_detector_1_rupture_only_record_is_refused():
    """Forbidden item F1, the cheap exact detector."""
    sx.validate_creep_record({"strain_criterion": "1pct"})
    for bad in ({"strain_criterion": "rupture"},
                {"strain_criterion": "0.5pct"},
                {"dataset": "lmp_rupture"}):
        try:
            sx.validate_creep_record(bad)
        except sx.MissingStrainCriterion:
            continue
        raise AssertionError(f"record {bad} was accepted on the "
                             "recuperator path")


def test_detector_1b_lmp_without_its_units_is_refused():
    """A Larson-Miller constant whose scale is unstated IS the family bug."""
    base = {"strain_criterion": "1pct", "lmp_constant_C": 20.0}
    for bad in (dict(base),
                dict(base, lmp_time_unit="h"),
                dict(base, lmp_time_unit="h", lmp_temperature_unit="degR"),
                dict(base, lmp_time_unit="s", lmp_temperature_unit="K")):
        try:
            sx.validate_creep_record(bad)
        except ContractError:
            continue
        raise AssertionError(f"record {bad} was accepted without units")
    sx.validate_creep_record(dict(base, lmp_time_unit="h",
                                  lmp_temperature_unit="K"))


def test_detector_2_magnitude_reproduces_the_measured_time_factors():
    """The real detector, checked against the five f0 section 2.6 cases.

    These factors were derived by hand in F0 from the printed rupture
    columns; the interpolator reproduces them without being told them,
    which is what makes the 2-20 band a measurement rather than a guess.
    """
    expect = {("625", 760.0): 12.0, ("625", 704.0): 3.3,
              ("HR120", 760.0): 4.5, ("HR120", 871.0): 2.3}
    rep = sx.run_transplant_detectors({"strain_criterion": "1pct"})
    seen = {}
    for m in rep["magnitude"]:
        seen[(m["alloy"], round(m["T_K"] - C2K))] = m["ratio"]
        lo, hi = sx.TIME_FACTOR_BAND
        assert lo <= m["ratio"] <= hi, m
        assert not m["transplant_signature"]
    for (alloy, temp_c), want in expect.items():
        got = seen[(alloy, round(temp_c))]
        assert abs(got / want - 1.0) < 0.10, (alloy, temp_c, got, want)


def test_detector_2_returns_exactly_one_under_a_real_transplant():
    """Simulate the port: serve the rupture curve as the 1 % curve.

    This is the assertion the whole module is built around. A rupture
    transplant is not detectable by magnitude, by smoothness or by
    plausibility - the numbers all look like creep data. It is detectable
    because the two curves become the same curve and the ratio collapses
    to exactly 1.0.
    """
    rup = sx._DATASETS[("625", "sheet", "rupture")]
    fake_1pct = sx.CreepDataset("FAKE", "sheet", "1pct",
                               "TRANSPLANTED RUPTURE CURVE", "[M]",
                               rows=rup.rows)
    fake_rup = sx.CreepDataset("FAKE", "sheet", "rupture",
                               "rupture", "[V]", rows=rup.rows)
    sx._DATASETS[("FAKE", "sheet", "1pct")] = fake_1pct
    sx._DATASETS[("FAKE", "sheet", "rupture")] = fake_rup
    try:
        m = sx.detector_magnitude("FAKE", _k(760.0), 79.0 * MPA, "sheet")
        assert abs(m["ratio"] - 1.0) < 1e-9, m["ratio"]
        assert m["transplant_signature"] is True
        assert not m["ok"], "a ratio of 1.0 must fail the 2-20 band"
        ordering = sx.detector_ordering(recuperator_band_only=False)
        assert not ordering["ok"]
        assert any(v[0] == "FAKE" and v[-1] == "not_strict"
                   for v in ordering["violations"])
        try:
            sx.assert_no_rupture_transplant({"strain_criterion": "1pct"})
        except sx.RuptureTransplant:
            pass
        else:
            raise AssertionError("the raising wrapper did not fire")
    finally:
        del sx._DATASETS[("FAKE", "sheet", "1pct")]
        del sx._DATASETS[("FAKE", "sheet", "rupture")]


def test_detector_3_ordering_is_strict_over_every_tabulated_point():
    """Unit-free and untunable: sigma_1pct < sigma_rupture, always.

    Checked over the FULL producer tables, 593-982 C, not only the
    recuperator band. Equality anywhere means the rupture curve is being
    served under another name.
    """
    out = sx.detector_ordering(recuperator_band_only=True)
    assert out["ok"], out["violations"]
    assert out["checked"] >= 50, out["checked"]
    assert out["n_in_band"] >= 20
    lo, hi = sx.SIGMA_RATIO_BAND_RECUPERATOR
    assert lo <= out["ratio_min"] and out["ratio_max"] <= hi


def test_ordering_band_is_a_recuperator_band_property():
    """STARTED AS A FAILURE, TURNED OUT TO BE A REAL PROPERTY.

    f0 section 1.4 specifies the ordering detector as "the ratio lies in
    [0.35, 0.95]" without qualifying the temperature range. Run over the
    full producer tables it FAILS: 625 sheet at 982 C / 100 h gives
    **0.19** and HR-120 sheet at 927 C / 1000 h gives **0.97**. Neither
    is a bug - both sit far outside the recuperator band, and CONVENTIONS
    L1 quotes 0.43-0.87 precisely for 700-820 C. So the numeric band is a
    property of the recuperator band, while STRICT ORDERING is the
    property that holds everywhere. The detector was scoped accordingly
    and this test pins both halves of that finding.
    """
    lo, hi = sx.SIGMA_RATIO_BAND_RECUPERATOR
    r_hot = (sx.sigma_1pct("625", _k(982.0), 100.0, "sheet")
             / sx.sigma_rupture("625", _k(982.0), 100.0, "sheet"))
    r_top = (sx.sigma_1pct("HR120", _k(927.0), 1000.0, "sheet")
             / sx.sigma_rupture("HR120", _k(927.0), 1000.0, "sheet"))
    assert abs(r_hot - 0.189) < 0.005 and r_hot < lo
    assert abs(r_top - 0.967) < 0.005 and r_top > hi
    assert r_hot < 1.0 and r_top < 1.0, "ordering still strict"
    full = sx.detector_ordering(recuperator_band_only=False)
    assert not full["ok"], "the full-table band sweep is expected to fail"
    assert all(v[-1] == "outside_band" for v in full["violations"])
    band = sx.detector_ordering(recuperator_band_only=True)
    assert band["ok"], band["violations"]


def test_detector_3_matches_the_conventions_quoted_margin():
    """CONVENTIONS L1 quotes 0.43-0.87 at 700-820 C. Measure it, exactly.

    Swept over every tabulated point inside the band the extremes are
    0.426 (625 sheet, 816 C, 1 000 h) and 0.868 (HR-120 plate, 760 C,
    **10 000 h**). Worth noticing where the upper end comes from: only
    HR-120 plate has a 10 000 h column on the 1 % criterion, so the 0.87
    end of the frozen band rests on a single alloy and a single product
    form. Sampling only 10/100/1000 h tops out at 0.82 and would make the
    quoted band look wrong when it is not.
    """
    out = sx.detector_ordering(recuperator_band_only=True)
    assert abs(out["ratio_min"] - 0.43) < 0.01, out["ratio_min"]
    assert abs(out["ratio_max"] - 0.87) < 0.01, out["ratio_max"]
    short = max(sx.sigma_1pct("HR120", _k(760.0), t, "plate")
                / sx.sigma_rupture("HR120", _k(760.0), t, "plate")
                for t in (10.0, 100.0, 1000.0))
    assert short < 0.85 < out["ratio_max"], short


def test_detector_4_the_ornl_fig12_anchor():
    """347 foil, 732 C, 48.3 MPa -> 1 % in 150-250 h, not thousands."""
    out = sx.detector_anchor()
    assert out["ok"], out
    assert 150.0 <= out["t_1pct_h"] <= 250.0


def test_347_law_predicts_the_time_factor_where_it_was_not_calibrated():
    """The genuinely independent leg of the 347 model.

    The 1 % law is anchored at 732 C / 48.3 MPa and the rupture law at
    700 C / 100 MPa - two different points from two different sources.
    Evaluated together at 700 C / 100 MPa the ratio lands at 3.7, inside
    the measured 3-12x band, which nothing forced it to do.
    """
    m = sx.detector_magnitude("347", _k(700.0), 100.0 * MPA, "foil")
    assert 3.0 <= m["ratio"] <= 5.0, m["ratio"]
    assert abs(m["t_rupture_h"] - 184.0) / 184.0 < 0.02


def test_clamped_inverse_would_forge_a_transplant():
    """STARTED AS A FAILURE, TURNED OUT TO BE A REAL PROPERTY.

    f0 section 4 says extrapolation in time is "CLAMPED and tagged". If
    the rupture inverse is clamped at the end of its table, then the 625
    sheet case at 760 C - whose 1 % stress at 1 000 h corresponds to
    ~11 800 h of rupture life, past the last column - saturates at
    1 000 h, the magnitude ratio becomes exactly 1.0 and a perfectly
    healthy model is reported as a transplant. So the reference curve
    must EXTRAPOLATE (and flag), while the design path clamps. This test
    demonstrates the false positive rather than assuming it away.
    """
    t_r = sx.time_to_rupture_hours("625", _k(760.0), 79.0 * MPA, "sheet")
    assert t_r > 5000.0, t_r
    assert abs(t_r / 11800.0 - 1.0) < 0.15, t_r
    t_1 = sx.time_to_1pct_hours("625", _k(760.0), 79.0 * MPA, "sheet")
    assert abs(t_1 / 1000.0 - 1.0) < 0.02
    clamped = min(t_r, 1000.0)
    assert abs(clamped / t_1 - 1.0) < 0.02, \
        "a clamped rupture inverse forges the transplant signature"


def test_safety_factor_on_rupture_does_not_cover_the_criterion_change():
    """Forbidden item F2, quantified.

    sigma_rupture/1.5 is NOT a conservative stand-in for sigma_1pct: at
    816 C on 625 sheet the 1 % stress is 29 MPa while rupture/1.5 is
    45 MPa, so the "safe" route is 56 % over the real allowable.
    """
    s1 = sx.sigma_1pct("625", _k(816.0), 1000.0, "sheet")
    sr = sx.sigma_rupture("625", _k(816.0), 1000.0, "sheet")
    assert s1 < sr / 1.5
    assert (sr / 1.5) / s1 > 1.4


def test_life_number_always_carries_its_criterion():
    """Forbidden item F6: a life without its criterion hides a transplant."""
    life = sx.accumulated_strain("347", _k(650.0), 8.0e6, 1.0e-4, 45000.0)
    assert life.strain_criterion == "1pct"
    assert any("strain_criterion=1pct" in n for n in life.provenance)


# =============================================================================
# 6. Accumulated strain, the feedback, and the hot end
# =============================================================================


def test_thinning_feedback_increases_the_accumulated_strain():
    """Thinner section -> higher stress -> faster creep, integrated."""
    args = ("347", _k(730.0), 20.0e6, 1.0e-4, 45000.0)
    with_ox = sx.accumulated_strain(*args, k_p=sx.K_P_DEFAULT)
    without = sx.accumulated_strain(*args, k_p=0.0)
    assert with_ox.strain > without.strain
    assert with_ox.t_eff_final < without.t_eff_final
    assert without.t_eff_final == 1.0e-4


def test_feedback_is_amplified_by_the_stress_exponent():
    """A 6 % section loss is not a 6 % life loss.

    With n = 3.3 on the stress, the strain rate moves by (t0/t_eff)^3.3,
    so the model must show more than a linear penalty.
    """
    args = ("347", _k(730.0), 20.0e6, 1.0e-4, 45000.0)
    with_ox = sx.accumulated_strain(*args, k_p=sx.K_P_DEFAULT)
    without = sx.accumulated_strain(*args, k_p=0.0)
    thin_frac = 1.0 - with_ox.t_eff_final / 1.0e-4
    strain_gain = with_ox.strain / without.strain - 1.0
    assert strain_gain > thin_frac, (strain_gain, thin_frac)


def test_the_api_has_no_way_to_pass_a_mean_temperature():
    """Forbidden item F4: the criterion is set at the HOT END.

    Enforced structurally rather than by a comment: the parameter is
    named `T_hot_end_K` and no mean-temperature entry point exists.
    """
    params = list(inspect.signature(sx.accumulated_strain).parameters)
    assert "T_hot_end_K" in params
    assert not any("mean" in p.lower() for p in params)
    hot = sx.accumulated_strain("347", _k(750.0), 15.0e6, 1.0e-4, 45000.0)
    mean = sx.accumulated_strain("347", _k(700.0), 15.0e6, 1.0e-4, 45000.0)
    assert hot.strain > 3.0 * mean.strain, \
        "50 K of averaging must not be a rounding difference"


def test_section_consumed_raises_before_a_meaningless_life():
    """g18's floor is a hard stop inside the integration, not a report."""
    try:
        sx.accumulated_strain("347", _k(700.0), 10.0e6, 2.0e-6, 45000.0)
    except sx.SectionConsumed as exc:
        assert isinstance(exc, PhyHXError)
        return
    raise AssertionError("a fully oxidised section returned a life")


def test_strain_criterion_bites_at_the_expected_temperature():
    """A 347 foil PSR passes at 650 C and fails at 750 C on the same load.

    This is the discrimination the criterion has to have: the ORNL map
    puts 347 at 650 C and ORNL processing at 730 C, so a model that
    passed both would not be modelling anything.
    """
    ok = sx.accumulated_strain("347", _k(650.0), 7.6e6, 1.0e-4, 45000.0)
    bad = sx.accumulated_strain("347", _k(750.0), 7.6e6, 1.0e-4, 45000.0)
    assert ok.strain < sx.EPS_LIMIT < bad.strain
    assert ok.limiting == "none" and bad.limiting == "creep"


# =============================================================================
# 7. Thermal fatigue and compliance
# =============================================================================


def test_transient_delta_t_is_the_measured_150_degF():
    """150 degF = 83.3 K, converted through the unit door, not by hand."""
    assert abs(sx.DT_PLATE_TRANSIENT_K - 83.3333333) < 1e-6
    assert sx.YIELD_EXCEEDANCE_ANCHOR == (3.0, 4.0)
    assert sx.TEARING_HOURS_ANCHOR == (100.0, 400.0)


def test_compliance_strategy_changes_the_answer_by_a_factor():
    """The ordering is [V]; the numbers are declared [M].

    A primary-surface core gets its flexibility free - foils joined only
    at their ends, cells that move relative to each other. A brazed
    plate-fin core is continuously joined and has to have compliance
    designed in. So the test asserts the ORDERING and the sign of the
    verdict, which is what the sources support, and not the values.
    """
    brazed = sx.thermal_fatigue_screening(
        "347", _k(650.0), compliance_strategy="brazed_plate_fin")
    psr = sx.thermal_fatigue_screening(
        "347", _k(650.0), compliance_strategy="primary_surface")
    assert psr.yield_ratio < brazed.yield_ratio
    assert brazed.compliance_required and not psr.compliance_required
    assert not brazed.ok and psr.ok
    order = [sx.COMPLIANCE_RESTRAINT[k] for k in
             ("primary_surface", "floating_core",
              "plate_fin_with_expansion_joint", "brazed_plate_fin")]
    assert order == sorted(order)
    assert sx.COMPLIANCE_RESTRAINT["brazed_plate_fin"] == 1.0


def test_screening_declares_its_shortfall_against_the_measured_anchor():
    """The elastic restraint model lands near 2.2x yield; measured 3-4x.

    The gap is bending at the header ID that a pure restraint model does
    not carry. It is declared in the notes rather than absorbed into a
    fitted factor, because a constant fitted to one datum would violate
    the frozen-constant discipline and hide the shortfall.
    """
    scr = sx.thermal_fatigue_screening(
        "347", _k(650.0), compliance_strategy="brazed_plate_fin")
    assert 1.8 <= scr.yield_ratio <= 4.5, scr.yield_ratio
    assert scr.yield_ratio < sx.YIELD_EXCEEDANCE_ANCHOR[0]
    assert any("NON-CONSERVATIVE" in n for n in scr.notes)
    assert any("83.3 K" in n for n in scr.notes)


def test_fatigue_life_stays_blocked_without_a_curve():
    """g15 has no published n_cycles_design and no curve above 650 C.

    Returning a number here would be inventing one. The honest answer is
    None with the gap named.
    """
    scr = sx.thermal_fatigue_screening("347", _k(650.0))
    assert scr.n_allow is None
    assert any("BLOCKED" in n for n in scr.notes)
    with_curve = sx.thermal_fatigue_screening(
        "347", _k(650.0), fatigue_curve=(0.30, -0.55))
    assert with_curve.n_allow is not None and with_curve.n_allow > 0.0


def test_unknown_compliance_strategy_is_refused():
    try:
        sx.thermal_fatigue_screening("347", _k(650.0),
                                     compliance_strategy="hope")
    except ContractError:
        return
    raise AssertionError("an undeclared compliance strategy was accepted")


# =============================================================================
# 8. Material map
# =============================================================================


def test_material_map_matches_the_ornl_figure_11_text():
    """400-series <= 600 C; 300-series <= 700 C; advanced austenitics and
    Ni superalloys 800-850 C; Co superalloys 900 C; ceramics/ODS above."""
    expect = (("ferritic_400", 600.0), ("austenitic_300", 700.0),
              ("advanced_austenitic", 850.0), ("ni_superalloy", 850.0),
              ("co_superalloy", 900.0))
    for family, limit_c in expect:
        assert abs(sx.max_gas_inlet_temperature_K(family)
                   - _k(limit_c)) < 1e-9
    assert sx.max_gas_inlet_temperature_K("ceramic_or_ods") == math.inf
    assert "austenitic_300" in sx.admissible_families(_k(700.0))
    assert "austenitic_300" not in sx.admissible_families(_k(701.0))
    assert sx.admissible_families(_k(950.0)) == ("ceramic_or_ods",)


def test_oxide_axis_is_independent_of_the_strength_axis():
    """625 is a Ni superalloy good to 850 C on strength and a chromia
    former limited to ~800 C on oxidation. Two constraints, not one."""
    out = sx.check_material_selection("ni_superalloy", "625",
                                      _k(840.0), _k(840.0))
    assert out["strength_ok"] and not out["oxidation_ok"]
    assert out["scale_former"] == "Cr2O3"
    alu = sx.check_material_selection("ni_superalloy", "214",
                                      _k(840.0), _k(840.0))
    assert alu["oxidation_ok"] and alu["scale_former"] == "Al2O3"


def test_unknown_family_is_refused_not_defaulted():
    try:
        sx.max_gas_inlet_temperature_K("unobtainium")
    except ContractError:
        return
    raise AssertionError("an unknown material family was given a ceiling")


# =============================================================================
# 9. Flow-induced vibration screening
# =============================================================================


def test_fiv_declares_itself_a_screening():
    """Declaring a screening as a certification is the dishonest failure
    the family forbids; the disclaimer is part of the return value."""
    scr = sx.fiv_screening(5.0, 400.0, 1.0e-3, 0.02, 0.03, 1.2)
    assert "TEMA section V" in scr.disclaimer
    assert "not" in scr.disclaimer.lower()
    assert "SCREENING ONLY" in sx.FIV_DISCLAIMER


def test_connors_scales_as_the_root_of_the_mass_damping_group():
    v1 = sx.connors_critical_velocity(400.0, 1.0e-3, 0.02, 0.03, 1.2)
    v4 = sx.connors_critical_velocity(400.0, 1.0e-3, 0.08, 0.03, 1.2)
    assert abs(v4 / v1 - 2.0) < 1e-9
    v_f = sx.connors_critical_velocity(800.0, 1.0e-3, 0.02, 0.03, 1.2)
    assert abs(v_f / v1 - 2.0) < 1e-9


def test_phyhx_bar_is_tighter_than_the_literature_bar():
    """Literature says damage is possible above 0.8*V_c; the screening
    bar is 0.6 precisely because it is a screening."""
    assert sx.FIV_VELOCITY_BAR == 0.60 < sx.FIV_LITERATURE_BAR == 0.80
    v_c = sx.connors_critical_velocity(400.0, 1.0e-3, 0.02, 0.03, 1.2)
    ok = sx.fiv_screening(0.5 * v_c, 400.0, 1.0e-3, 0.02, 0.03, 1.2)
    marginal = sx.fiv_screening(0.7 * v_c, 400.0, 1.0e-3, 0.02, 0.03, 1.2)
    assert ok.ok and not marginal.ok
    assert abs(marginal.v_ratio - 0.7) < 1e-9


def test_vortex_shedding_lock_in_is_flagged():
    """St ~ 0.2: lock-in when f_s = St*V/D approaches f_n."""
    d_o, f_n = 1.0e-3, 400.0
    v_lock = f_n * d_o / sx.STROUHAL          # f_s == f_n exactly
    scr = sx.fiv_screening(v_lock, f_n, d_o, 5.0, 2.0, 1.2)
    assert abs(scr.lock_in_ratio - 1.0) < 1e-9
    assert scr.lock_in_risk and not scr.ok
    far = sx.fiv_screening(0.2 * v_lock, f_n, d_o, 5.0, 2.0, 1.2)
    assert not far.lock_in_risk


def test_natural_frequency_scales_with_the_span_squared():
    f1 = sx.tube_natural_frequency(0.20, 200e9, 1e-13, 0.02)
    f2 = sx.tube_natural_frequency(0.40, 200e9, 1e-13, 0.02)
    assert abs(f1 / f2 - 4.0) < 1e-9
    clamped = sx.tube_natural_frequency(0.20, 200e9, 1e-13, 0.02,
                                        "clamped_clamped")
    pinned = sx.tube_natural_frequency(0.20, 200e9, 1e-13, 0.02,
                                       "pinned_pinned")
    assert clamped > pinned


def test_unknown_bundle_pattern_is_refused():
    try:
        sx.connors_critical_velocity(400.0, 1e-3, 0.02, 0.03, 1.2, "spiral")
    except ContractError:
        return
    raise AssertionError("an unknown bundle pattern was given a C")


# =============================================================================
# 10. The g(theta) <= 0 constraints - family invariant 2
# =============================================================================


def test_a_sane_recuperator_satisfies_the_structural_constraints():
    d = sx.CoreDesign(T_metal_hot_K=_k(650.0), T_gas_in_K=_k(650.0),
                      compliance_strategy="primary_surface")
    g = sx.evaluate_constraints(d)
    for key, val in g.items():
        if key == "_notes":
            continue
        assert val <= 0.0, f"{key} = {val}"


def test_g_is_finite_for_degenerate_geometry():
    """Family invariant 2. A degenerate design returns a large positive
    g, never a NaN and never an exception: the optimiser has to be able
    to walk out of a bad region, and it cannot walk out of a traceback."""
    degenerate = (
        sx.CoreDesign(t_plate=0.0),
        sx.CoreDesign(fin_pitch_s=0.0),
        sx.CoreDesign(t_fin=0.0, w_braze=0.0),
        sx.CoreDesign(t0_wall=0.0),
        sx.CoreDesign(t_plate=-1.0e-4),
        sx.CoreDesign(dp_design=0.0, mawp=1.0),
        sx.CoreDesign(t0_wall=1.0e-9, tau_life_h=45000.0),
        sx.CoreDesign(T_metal_hot_K=_k(1200.0), T_gas_in_K=_k(1200.0)),
        sx.CoreDesign(tube_od=1.0e-3, tube_wall=0.0, rho_shell=0.0),
    )
    for i, d in enumerate(degenerate):
        g = sx.evaluate_constraints(d)          # must not raise
        for key, val in g.items():
            if key == "_notes":
                continue
            assert isinstance(val, float), (i, key, val)
            assert not math.isnan(val), (i, key)
            assert math.isfinite(val), (i, key, val)
            assert abs(val) <= sx.G_DEGENERATE, (i, key, val)


def test_degenerate_plate_gives_a_large_positive_g_not_a_small_one():
    """A zero-thickness plate must be strongly infeasible, not marginal."""
    g = sx.evaluate_constraints(sx.CoreDesign(t_plate=0.0))
    assert g["g8_plate_bending"] > 100.0


def test_g_is_continuous_approaching_the_degenerate_limit():
    """No jump between "nearly degenerate" and "degenerate": g grows
    monotonically as the plate thins toward zero."""
    prev = -math.inf
    for t in (3.0e-4, 1.0e-4, 3.0e-5, 1.0e-5, 3.0e-6):
        g = sx.evaluate_constraints(sx.CoreDesign(t_plate=t))
        assert g["g8_plate_bending"] > prev
        prev = g["g8_plate_bending"]
    assert prev < sx.evaluate_constraints(
        sx.CoreDesign(t_plate=0.0))["g8_plate_bending"]


def test_g13_tracks_the_creep_criterion_and_bites_with_temperature():
    cool = sx.evaluate_constraints(sx.CoreDesign(
        T_metal_hot_K=_k(650.0), T_gas_in_K=_k(650.0)))
    hot = sx.evaluate_constraints(sx.CoreDesign(
        T_metal_hot_K=_k(750.0), T_gas_in_K=_k(750.0)))
    assert cool["g13_creep_strain"] < 0.0 < hot["g13_creep_strain"]


def test_above_the_scale_ceiling_g17_fires_and_nothing_raises():
    """The refusal is real at the physics API and becomes a large finite
    g at the constraint layer, with g17 carrying the reason. Both
    behaviours are required and they do not contradict each other."""
    d = sx.CoreDesign(T_metal_hot_K=_k(900.0), T_gas_in_K=_k(900.0),
                      material_family="co_superalloy")
    g = sx.evaluate_constraints(d)
    assert g["g17_metal_vs_scale_ceiling"] > 0.0
    assert g["g18_section_consumed"] == sx.G_DEGENERATE
    assert any("protective-regime" in n for n in g["_notes"])
    try:
        sx.oxidative_thinning(1.0e-4, 1000.0 * sx.HOUR, _k(900.0), "Cr2O3")
    except sx.ProtectiveRegimeExceeded:
        return
    raise AssertionError("the physics API must still refuse")


def test_tube_constraints_appear_only_for_a_tube_bank():
    plain = sx.evaluate_constraints(sx.CoreDesign())
    assert "g11_tube_slenderness" not in plain
    assert "g12_fiv_velocity" not in plain
    bank = sx.evaluate_constraints(sx.CoreDesign(
        tube_od=1.0e-3, tube_wall=1.0e-4, bundle_velocity=3.0,
        tube_f_n=800.0, tube_mass_per_length=0.02, rho_shell=1.2))
    assert "g11_tube_slenderness" in bank and "g12_fiv_velocity" in bank
    assert abs(bank["g11_tube_slenderness"] - (10.0 / 20.0 - 1.0)) < 1e-9


def test_allowable_stress_uses_the_1pct_leg_not_a_rupture_leg():
    """The allowable must never be sigma_rupture/SF (forbidden item F2)."""
    d = sx.CoreDesign(alloy="625", product_form="sheet",
                      T_metal_hot_K=_k(816.0), tau_life_h=1000.0)
    allow = sx.allowable_stress(d)
    s1 = sx.sigma_1pct("625", _k(816.0), 1000.0, "sheet")
    sr = sx.sigma_rupture("625", _k(816.0), 1000.0, "sheet")
    assert abs(allow / s1 - 1.0) < 1e-9
    assert allow < sr / d.safety_factor


def test_braze_degradation_is_a_load_case_not_a_note():
    """The chained braze failure is what makes an old core burst below
    its design pressure, so the joint check runs degraded."""
    nominal = sx.pressure_check(sx.CoreDesign())
    aged = sx.pressure_check(sx.CoreDesign(braze_degradation=0.5))
    assert abs(aged.tau_braze / nominal.tau_braze - 2.0) < 1e-9
    assert any("degraded" in n for n in aged.notes)


def test_pressure_check_declares_the_core_out_of_code():
    pc = sx.pressure_check(sx.CoreDesign())
    assert any("OUT OF CODE" in n for n in pc.notes)
    assert pc.p_proof == sx.CoreDesign().mawp * 1.3


# =============================================================================
# 11. Conventions the module must not drift from
# =============================================================================


def _conventions_text() -> str:
    return (ROOT / "docs" / "CONVENTIONS.md").read_text(encoding="utf-8")


def test_conventions_still_forbid_the_rupture_transplant():
    text = _conventions_text()
    assert "rupture-based Larson-Miller for hot parts" in text
    assert "0.43-0.87" in text or "0.43–0.87" in text
    assert "exactly 1.0" in text


def test_module_constants_match_the_frozen_conventions():
    assert sx.EPS_LIMIT == 0.01
    assert sx.LMP_CONSTANT_C == 20.0
    assert sx.T_SCALE_CEILING_K["Cr2O3"] == 1073.15
    assert sx.T_EFF_FLOOR == 0.70
    assert sx.TIME_FACTOR_BAND == (2.0, 20.0)


def test_no_rupture_function_is_reachable_from_the_sizing_path():
    """`sigma_rupture` exists, and its docstring says what it is for.

    It cannot be removed - the magnitude detector needs it - so the
    guard is that nothing in the sizing path calls it. `allowable_stress`
    is the single door to a design allowable and it uses the 1 % leg.
    """
    src = inspect.getsource(sx.allowable_stress)
    assert "sigma_rupture" not in src.replace(
        "Using ``sigma_rupture/SF`` here is forbidden", "")
    assert "rupture" in sx.sigma_rupture.__doc__
    assert "Reference quantity ONLY" in sx.sigma_rupture.__doc__


# =============================================================================
# runner
# =============================================================================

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
        except Exception as exc:                      # noqa: BLE001
            failed += 1
            print(f"  [FAIL] {name}: {type(exc).__name__}: {exc}")
    print(f"\n{len(fns) - failed - skipped} OK - {skipped} skip - "
          f"{failed} fail  ({len(fns)} checks)")
    sys.exit(1 if failed else 0)
