"""QUASAR Phy-HX - structural, life and vibration checks (phase F2).

This module is the one place in the family where a hot part is sized by
**deformation** rather than by rupture, and most of what is written here
exists to make the difference impossible to lose by accident.

Four things are specific to a heat exchanger and have no equivalent in
Phy-AT / Phy-CT / Phy-AC:

  * **The separator plate spans the FIN PITCH.** A brazed plate-fin core
    is not sized on its plate thickness, it is sized on `s/t_plate`, and
    the relation is quadratic: doubling the fin spacing to relieve the
    pressure drop **quadruples** the bending stress (report 05 section
    6.2, reproduced to the printed digit in :func:`plate_bending_stress`).

  * **The life criterion is 1 % accumulated creep strain, never rupture**
    (CONVENTIONS section 11 / L1). A recuperator fails when the air cell
    closes, not when the foil breaks. The measured margin is
    `sigma(1 %)/sigma(rupture) = 0.43-0.87` at 700-820 C and the time to
    1 % strain is 3-12x shorter than the time to rupture, so a rupture
    transplant overstates life by up to an order of magnitude and does so
    silently. :func:`run_transplant_detectors` implements the four
    detectors specified in docs/f0/f0_1_creep_oxidation.md section 1.4,
    including the magnitude test that returns **exactly 1.0** under a
    transplant.

  * **The section shrinks under the load.** Oxidative thinning is
    `t_eff = t0 - 2*sqrt(k_p*tau)` (CONVENTIONS L3; report 05 printed
    `t0 - 2*k_p*sqrt(tau)`, which is dimensionally wrong because the
    parabolic constant carries m^2/s). Thinner section -> higher stress
    -> faster creep is a positive feedback and it is integrated, not
    bolted on. Above the protective-regime ceiling the law **refuses**
    (CONVENTIONS L4): chromia formers go LINEAR at 900 C and a parabolic
    extrapolation through that transition is optimistic without bound.

  * **Compliance is a design variable, not documentation.** The measured
    plate-to-plate transient is 150 F (83.3 K) near the header, with the
    compressive stress exceeding yield 3:1 to 4:1 and the blind plate
    tearing in under 100 h of cycling. A primary-surface core gets its
    flexibility free (foils joined only at their ends); a brazed
    plate-fin core has to have it designed in.

Everything public is SI and every absolute temperature says its scale in
the argument name (`T_K`), per CONVENTIONS U2 / L2. Source tables are
stored **in the units as published** (degC, MPa, hours) and converted on
read through `validation/units.py`, per U1.

Pure NumPy. No SciPy (CONVENTIONS U3).

Usage:
    python structures_hx.py         # worked example + provenance dump
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from interfaces_hx import ContractError, InfeasibleDesign, PhyHXError

# --- unit door (convention U1) -----------------------------------------------
# The producer tables below are transcribed as printed: degrees Celsius,
# MPa, hours. They come into SI through the dataset's own converter so
# that this module cannot invent a second conversion path.

_VALIDATION_DIR = Path(__file__).resolve().parent / "validation"
if str(_VALIDATION_DIR) not in sys.path:
    sys.path.insert(0, str(_VALIDATION_DIR))

try:                                     # pragma: no cover - trivial
    from units import to_si as _to_si
    _UNITS_SOURCE = "validation/units.py"
except ImportError:                      # pragma: no cover - fallback
    def _to_si(value: float, unit: str) -> float:
        if unit == "degC":
            return float(value) + 273.15
        if unit == "MPa":
            return float(value) * 1.0e6
        if unit == "hr":
            return float(value) * 3600.0
        raise ValueError(f"fallback converter cannot read {unit!r}")
    _UNITS_SOURCE = "internal fallback (units.py not importable)"

HOUR = 3600.0                            # s, exact
_MPA = 1.0e6


# =============================================================================
# 0. Constants, each with its provenance mark (CONVENTIONS section 7)
# =============================================================================

#: The criterion. 1 % accumulated creep strain at the target life.
EPS_LIMIT = 0.01                                                     # [V]

#: Plate bending coefficient of `sigma_b = k*dp*(s/t)^2` for a strip of
#: span `s`. Simply supported and fully fixed bound the real brazed
#: joint, which is neither. Report 05 section 6.2. [S]
PLATE_COEFFICIENT = {"simply_supported": 0.50, "clamped": 0.25}

#: Protective-regime ceilings of the thinning law, in kelvin.
#: Cr2O3 -> 800 C is measured (ORNL/TM-2000/304 p.16, Fig. 13). [V]
#: Al2O3 -> 1200 C is secondary and outside v0.1 scope. [S]
T_SCALE_CEILING_K = {"Cr2O3": 1073.15, "Al2O3": 1473.15}

#: Larson-Miller constant for these foils. C = 20, T in KELVIN, t in
#: HOURS, PLM in 20 000-24 000 (Osman et al. 2020, Fig. 7 axis). [V]
#: NOTE: this LMP is a *rupture* LMP. It lives here so that it can be
#: recognised and refused, and so the magnitude detector has a reference.
LMP_CONSTANT_C = 20.0
LMP_BAND = (19_000.0, 27_000.0)          # the degR/K guard [V]

#: Orr-Sherby-Dorn parameter of AISI 347 foil, log10 form. The trap: the
#: same 16283 K with `ln` implies Q = 135 kJ/mol, with `log10` it implies
#: 312 kJ/mol, and the paper states 332. So the parameterisation is
#: log10-based, and the name says so. [V]
OSD_Q_OVER_R_347 = 16283.0
R_GAS = 8.31446261815324                 # J/mol K [V] CODATA

#: Ratio fallback f1(T) = sigma_1pct / sigma_rupture, used only when a
#: 1 % table is absent and the call site explicitly enables it. Shape and
#: clamps from f0_1_creep_oxidation.md section 4. [M] on [V] ratios.
_F1_CLAMP = (0.35, 0.90)

#: Derate applied to sigma_1pct when foil is asked for and the dataset is
#: sheet or plate. Chosen as the low end (0.77) of the measured
#: sheet/plate ratio, rounded down. Declared, weak, and reported. [M]
FOIL_DERATE = 0.70

#: Measured margins, quoted for the detectors (CONVENTIONS L1). [V]
SIGMA_RATIO_BAND_RECUPERATOR = (0.35, 0.95)   # detector 3, 700-820 C
TIME_FACTOR_BAND = (2.0, 20.0)                # detector 2
RECUPERATOR_BAND_K = (973.15, 1093.15)        # 700-820 C, where L1 reads

#: Transient plate-to-plate temperature difference near the header.
#: 150 degF; stored as published and converted through the unit door. [V]
DT_PLATE_TRANSIENT_K = _to_si(150.0, "delta_degF")     # 83.333 K
#: Compressive stress / yield measured at the same location. [V]
YIELD_EXCEEDANCE_ANCHOR = (3.0, 4.0)
#: Time to tearing of the blind A-plate, production core / fixed core. [V]
TEARING_HOURS_ANCHOR = (100.0, 400.0)

#: How much of the free thermal strain the core actually has to absorb.
#: The ORDERING is [V] (the PSR's foils are joined only at their ends and
#: "move freely"; the brazed plate-fin is "much more constrained ... a
#: more rigid structure"); the NUMBERS are declared. [M]
COMPLIANCE_RESTRAINT = {
    "primary_surface": 0.15,
    "floating_core": 0.35,
    "plate_fin_with_expansion_joint": 0.55,
    "brazed_plate_fin": 1.00,
}

#: Strouhal number for vortex shedding off a tube. [S]
STROUHAL = 0.20
#: Connors constant by bundle pattern. The report marks this [?]; the
#: values below are the commonly published ones and are labelled as
#: secondary, never as verified. [S]/[?]
CONNORS_C = {
    "single_row": 9.9,
    "normal_triangular": 3.2,
    "rotated_triangular": 2.8,
    "normal_square": 3.0,
    "rotated_square": 2.6,
}
#: Phy-HX screening bar: 0.6 of the critical velocity. The citable
#: literature bar is 0.8; 0.6 is deliberately more conservative because
#: this is a screening and not a TEMA section V analysis. [V]/[M]
FIV_VELOCITY_BAR = 0.60
FIV_LITERATURE_BAR = 0.80
#: Beam eigenvalue lambda^2 for the first mode. [S]
BEAM_MODE_1 = {"pinned_pinned": math.pi ** 2,
               "clamped_pinned": 15.418,
               "clamped_clamped": 22.373}

#: Proof pressure. UG-99: P = 1.3*MAWP*(S_test/S_design). The factor is
#: exposed, not wired in: client specifications routinely ask 1.5. [V]
PROOF_FACTOR_BAND = (1.3, 1.5)
#: Proof-pressure acceptance: 90 % of yield at test temperature. [?]
PROOF_YIELD_FRACTION = 0.90

#: Material family vs hot-gas inlet temperature. ORNL/TM-2000/304 p.13,
#: quoted verbatim in f0_1_creep_oxidation.md section 6. [V]
MATERIAL_TEMPERATURE_MAP = (
    ("ferritic_400", 600.0),
    ("austenitic_300", 700.0),
    ("advanced_austenitic", 850.0),
    ("ni_superalloy", 850.0),
    ("co_superalloy", 900.0),
    ("ceramic_or_ods", math.inf),
)
#: The oxide axis is INDEPENDENT of the strength axis: Cr2O3 formers
#: serve to ~800 C, only Al2O3 formers above. [V]
SCALE_FORMER_OF = {
    "347": "Cr2O3", "310": "Cr2O3", "20-25Nb": "Cr2O3",
    "253MA": "Cr2O3", "230": "Cr2O3", "625": "Cr2O3", "HR120": "Cr2O3",
    "214": "Al2O3", "PM2000": "Al2O3", "MA956": "Al2O3",
}

#: Section-consumption floor, g18. [M]
T_EFF_FLOOR = 0.70
#: Value returned by a constraint whose inputs are degenerate. Finite and
#: large, never NaN and never an exception (family invariant 2).
G_DEGENERATE = 1.0e6


# =============================================================================
# 1. Typed failures (family invariant 3, honest failure)
# =============================================================================


class MissingStrainCriterion(ContractError):
    """Material record carries only rupture data.

    The recuperator criterion is 1 % accumulated creep strain at the
    target life (CONVENTIONS L1, report 05 section 6.5). A rupture
    dataset is refused rather than used with a safety factor, because a
    safety factor of 1.5 does not cover a factor of 12.

    Naming note: f0_1_creep_oxidation.md section 1.3 declares this class
    as deriving from ``PhyHXContractError``. No such class exists in
    ``interfaces_hx``; the contract base there is ``ContractError``, and
    that is what is used.
    """


class ProtectiveRegimeExceeded(PhyHXError):
    """The parabolic thinning law was asked for above its ceiling.

    Chromia formers stop obeying parabolic kinetics near 800 C: at 900 C
    the mass gain of a chromia-forming foil is LINEAR (ORNL/TM-2000/304
    Fig. 13, [V]), because the scale spalls and re-forms instead of
    thickening protectively. Extrapolating through that transition
    predicts a thinning rate that is optimistic without limit, so the
    model refuses instead of returning a number (CONVENTIONS L4).
    """


class SectionConsumed(InfeasibleDesign):
    """Oxidation ate the load-bearing section before the target life."""


class RuptureTransplant(ContractError):
    """A rupture curve is being served where a 1 % strain curve is due.

    This is the failure the whole module exists to make impossible. It
    is a contract error, not a numerical one: the model would keep
    running and would keep returning plausible lives 3-12x too long.
    """


# =============================================================================
# 2. Pressure containment
# =============================================================================


def plate_bending_stress(dp: float, s: float, t_plate: float,
                         k: float = 0.50) -> float:
    """Bending stress in the separator plate, span = FIN PITCH.

    ``sigma_b = k * dp * (s / t_plate) ** 2``

    This is the relation with no equivalent in the rest of the family and
    it is the one that governs a brazed plate-fin core. It is quadratic
    in the fin pitch, so the cheapest way to relieve a pressure drop -
    open the fins up - is also the fastest way to overstress the plate.
    ASME VIII div.1 has no rule for a compact core; this is declared
    out-of-code and validated by pressure test (report 05 section 6.1).

    Parameters
    ----------
    dp : Pa, differential pressure across the plate.
    s : m, clear span between fins, i.e. the fin pitch.
    t_plate : m, separator plate thickness.
    k : 0.50 simply supported (default, conservative) to 0.25 fixed.

    Degenerate inputs return ``inf`` rather than raising; the constraint
    layer turns that into a large finite positive g.
    """
    if t_plate <= 0.0 or not math.isfinite(t_plate):
        return math.inf
    if s < 0.0 or not math.isfinite(s) or not math.isfinite(dp):
        return math.inf
    return float(k) * float(dp) * (float(s) / float(t_plate)) ** 2


def fin_membrane_stress(dp: float, s: float, t_fin: float) -> float:
    """Tension in the fin, which carries a width `s` of plate load.

    ``sigma_fin = dp * s / (2 * t_fin)``.  Almost always subcritical
    against (a), which is exactly why the plate span is the sizing
    variable and the fin thickness is not.
    """
    if t_fin <= 0.0 or not math.isfinite(t_fin):
        return math.inf
    return float(dp) * float(s) / (2.0 * float(t_fin))


def braze_shear_stress(dp: float, s: float, w_braze: float) -> float:
    """Shear in the fin-to-plate braze fillet, ``dp*s/(2*w_braze)``.

    The literature names this the catastrophic mode: one fatigued joint
    raises the load on its neighbours and the fin matrix can unzip, with
    sudden rupture BELOW the design pressure. Report 05's design
    conclusion is therefore that the joint check is run with the
    DEGRADED joint, not the nominal one - see `braze_degradation` in
    :class:`CoreDesign`.
    """
    if w_braze <= 0.0 or not math.isfinite(w_braze):
        return math.inf
    return float(dp) * float(s) / (2.0 * float(w_braze))


def membrane_stress_ug27(p: float, r_inner: float, t_wall: float) -> float:
    """Circumferential membrane stress of a tube, UG-27(c)(1) form.

    ASME VIII-1 UG-27(c)(1) is ``P = S*E*t/(R + 0.6*t)``; inverted at
    joint efficiency 1 this is ``S = P*(R + 0.6*t)/t``. The 0.6 t is what
    separates it from the textbook thin-wall ``P*R/t``, and the two agree
    to under a percent only while ``R/t`` is large - which is why g11
    caps ``d_o/t_w`` at 20.
    """
    if t_wall <= 0.0 or not math.isfinite(t_wall):
        return math.inf
    return float(p) * (float(r_inner) + 0.6 * float(t_wall)) / float(t_wall)


def hoop_stress_thin_wall(p: float, r: float, t_wall: float) -> float:
    """Textbook thin-wall hoop stress ``p*r/t``, for comparison only."""
    if t_wall <= 0.0 or not math.isfinite(t_wall):
        return math.inf
    return float(p) * float(r) / float(t_wall)


def ug27_thickness(p: float, r_inner: float, s_allow: float,
                   joint_efficiency: float = 1.0) -> float:
    """UG-27(c)(1) required thickness ``t = P*R/(S*E - 0.6*P)``."""
    denom = s_allow * joint_efficiency - 0.6 * p
    if denom <= 0.0:
        raise InfeasibleDesign(
            "UG-27 has no solution: 0.6*P exceeds the allowable stress",
            where="ug27_thickness", value=float(p))
    return float(p) * float(r_inner) / denom


def proof_pressure(mawp: float, factor: float = 1.3,
                   s_test_over_design: float = 1.0) -> float:
    """UG-99 hydrostatic proof pressure, ``f * MAWP * (S_test/S_design)``.

    The stress ratio is taken as the LOWEST among the materials of the
    vessel. ``factor`` is exposed rather than wired in and is refused
    outside 1.3-1.5: below 1.3 it is not a code proof test, above 1.5 it
    is somebody's typo or a different code, and either way the model
    should say so rather than compute it.
    """
    lo, hi = PROOF_FACTOR_BAND
    if not (lo - 1e-12 <= factor <= hi + 1e-12):
        raise ContractError(
            f"proof factor {factor} outside the {lo}-{hi} band; UG-99 is "
            "1.3 and client specifications ask up to 1.5")
    if s_test_over_design <= 0.0:
        raise ContractError("S_test/S_design must be positive")
    return float(mawp) * float(factor) * float(s_test_over_design)


@dataclass(frozen=True)
class PressureCheck:
    """Both load cases of a plate-fin core, with the terms separated."""

    sigma_bending: float           # Pa, separator plate over the fin pitch
    sigma_fin: float               # Pa, fin membrane
    tau_braze: float               # Pa, braze fillet shear (degraded)
    sigma_allow: float             # Pa, design allowable at temperature
    sigma_bending_proof: float     # Pa, at the proof pressure
    sigma_allow_proof: float       # Pa, 0.9 * yield at test temperature
    p_proof: float                 # Pa
    notes: tuple[str, ...] = ()

    @property
    def utilisation(self) -> float:
        return _safe_ratio(self.sigma_bending, self.sigma_allow)

    @property
    def utilisation_proof(self) -> float:
        return _safe_ratio(self.sigma_bending_proof, self.sigma_allow_proof)


# =============================================================================
# 3. Creep by DEFORMATION - the tables, as published
# =============================================================================
# Stored in source units: temperature in degC, time in hours, stress in
# MPa (convention U1). Every row is "approximate initial stress to
# produce the specified creep in t hours" - the producer's own column
# definition, which is exactly the quantity the 1 % criterion needs.

#: HAYNES 625, cold-rolled + mill-annealed SHEET (2020 brochure). [V]
_T625_1PCT = {
    593.0: ((10.0, 524.0), (100.0, 490.0), (1000.0, 462.0)),
    649.0: ((10.0, 400.0), (100.0, 365.0), (1000.0, 352.0)),
    704.0: ((10.0, 248.0), (100.0, 214.0), (1000.0, 186.0)),
    760.0: ((10.0, 138.0), (100.0, 100.0), (1000.0, 79.0)),
    816.0: ((10.0, 78.0), (100.0, 48.0), (1000.0, 29.0)),
    871.0: ((10.0, 43.0), (100.0, 23.0), (1000.0, 11.0)),
    927.0: ((10.0, 23.0), (100.0, 12.0)),
    982.0: ((10.0, 12.0), (100.0, 3.4)),
}
_T625_RUPTURE = {
    593.0: ((100.0, 621.0), (1000.0, 552.0)),
    649.0: ((10.0, 579.0), (100.0, 510.0), (1000.0, 379.0)),
    704.0: ((10.0, 469.0), (100.0, 338.0), (1000.0, 228.0)),
    760.0: ((10.0, 283.0), (100.0, 186.0), (1000.0, 123.0)),
    816.0: ((10.0, 165.0), (100.0, 105.0), (1000.0, 68.0)),
    871.0: ((10.0, 97.0), (100.0, 55.0), (1000.0, 29.0)),
    927.0: ((10.0, 55.0), (100.0, 30.0), (1000.0, 19.0)),
    982.0: ((10.0, 28.0), (100.0, 18.0), (1000.0, 10.0)),
}

#: HAYNES HR-120, solution-annealed PLATE (2019 brochure). The only
#: alloy here with a 10 000 h column on the 1 % criterion. [V]
_THR120_PLATE_1PCT = {
    649.0: ((1000.0, 183.0),),
    704.0: ((100.0, 162.0), (1000.0, 110.0)),
    760.0: ((10.0, 153.0), (100.0, 109.0), (1000.0, 85.0),
            (10000.0, 66.0)),
    816.0: ((10.0, 105.0), (100.0, 79.0), (1000.0, 58.0), (10000.0, 43.0)),
    871.0: ((10.0, 79.0), (100.0, 63.0), (1000.0, 45.0), (10000.0, 30.0)),
    927.0: ((10.0, 59.0), (100.0, 46.0), (1000.0, 30.0), (10000.0, 19.0)),
    982.0: ((10.0, 43.0), (100.0, 30.0), (1000.0, 17.0), (10000.0, 9.0)),
}
_THR120_PLATE_RUPTURE = {
    649.0: ((10.0, 469.0), (100.0, 372.0), (1000.0, 241.0),
            (10000.0, 159.0)),
    704.0: ((10.0, 310.0), (100.0, 221.0), (1000.0, 150.0),
            (10000.0, 103.0)),
    760.0: ((10.0, 207.0), (100.0, 148.0), (1000.0, 105.0),
            (10000.0, 76.0)),
    816.0: ((10.0, 150.0), (100.0, 105.0), (1000.0, 76.0),
            (10000.0, 54.0)),
    871.0: ((10.0, 97.0), (100.0, 74.0), (1000.0, 53.0), (10000.0, 34.0)),
    927.0: ((10.0, 77.0), (100.0, 54.0), (1000.0, 35.0), (10000.0, 21.0)),
    982.0: ((10.0, 54.0), (100.0, 35.0), (1000.0, 21.0), (10000.0, 12.0)),
}

#: HR-120 SHEET, "Limited Data" in the brochure. The thin-section
#: comparison: sheet/plate is 0.77-1.05, mean 0.94, and NOT monotone -
#: so the thin-section penalty is not yet visible at sheet gauge. [V]
_THR120_SHEET_1PCT = {
    760.0: ((100.0, 101.0), (1000.0, 72.0)),
    816.0: ((100.0, 79.0), (1000.0, 61.0)),
    871.0: ((100.0, 57.0), (1000.0, 46.0)),
    927.0: ((100.0, 41.0), (1000.0, 29.0)),
    982.0: ((100.0, 23.0), (1000.0, 17.0)),
}
_THR120_SHEET_RUPTURE = {
    760.0: ((100.0, 149.0), (1000.0, 99.0)),
    816.0: ((100.0, 103.0), (1000.0, 72.0)),
    871.0: ((100.0, 71.0), (1000.0, 50.0)),
    927.0: ((100.0, 48.0), (1000.0, 30.0)),
    982.0: ((100.0, 30.0), (1000.0, 19.0)),
}


@dataclass(frozen=True)
class CreepDataset:
    """One (alloy, product form, criterion) creep dataset.

    Either a table of `sigma(T, t)` as published, or a power law of the
    Orr-Sherby-Dorn shape

        ``log10 t = log10 B - n*log10(sigma_MPa) + q_over_r / T_K``

    which is how 347 foil is carried: no producer table exists for it,
    only one anchor point read off ORNL Fig. 12 plus the published
    exponents. The law is therefore [M] built on [V] numbers, and it says
    so in ``mark``.
    """

    alloy: str
    product_form: str
    criterion: str                 # "1pct" | "rupture"
    source: str
    mark: str
    rows: dict = field(default_factory=dict)          # degC -> ((h, MPa),)
    powerlaw: tuple = ()                              # (log10B, n, q/R)

    @property
    def is_table(self) -> bool:
        return bool(self.rows)


def _calibrate_347(t_hours: float, sigma_mpa: float, temp_c: float,
                   n_exp: float = 3.3) -> float:
    """log10 B such that the law passes through one anchor point."""
    t_k = _to_si(temp_c, "degC")
    return (math.log10(t_hours) + n_exp * math.log10(sigma_mpa)
            - OSD_Q_OVER_R_347 / t_k)

#: 347 foil, 1 % strain. Anchor: commercial foil reaches 1 % in ~160 h at
#: 732 C / 48.3 MPa (ORNL Fig. 12, [V] source / [S] digitised value).
#: Stress exponent 3.3 and the OSD temperature term 16283/T are both [V]
#: (Osman 2020). The COMBINATION is [M].
_LOG10B_347_1PCT = _calibrate_347(160.0, 48.3, 732.0)
#: 347 foil, rupture. Anchor: 184 h at 700 C / 100 MPa [S], same
#: exponents. Present only so the magnitude detector has a reference.
_LOG10B_347_RUPTURE = _calibrate_347(184.0, 100.0, 700.0)

_DATASETS: dict[tuple[str, str, str], CreepDataset] = {}


def _register(ds: CreepDataset) -> None:
    _DATASETS[(ds.alloy, ds.product_form, ds.criterion)] = ds


_register(CreepDataset(
    "625", "sheet", "1pct", "HAYNES 625 brochure (c) 2020, creep table",
    "[V]", rows=_T625_1PCT))
_register(CreepDataset(
    "625", "sheet", "rupture", "HAYNES 625 brochure (c) 2020",
    "[V]", rows=_T625_RUPTURE))
_register(CreepDataset(
    "HR120", "plate", "1pct", "HAYNES HR-120 brochure (c) 2019, plate",
    "[V]", rows=_THR120_PLATE_1PCT))
_register(CreepDataset(
    "HR120", "plate", "rupture", "HAYNES HR-120 brochure (c) 2019, plate",
    "[V]", rows=_THR120_PLATE_RUPTURE))
_register(CreepDataset(
    "HR120", "sheet", "1pct",
    "HAYNES HR-120 brochure (c) 2019, sheet (Limited Data)",
    "[V]", rows=_THR120_SHEET_1PCT))
_register(CreepDataset(
    "HR120", "sheet", "rupture",
    "HAYNES HR-120 brochure (c) 2019, sheet (Limited Data)",
    "[V]", rows=_THR120_SHEET_RUPTURE))
_register(CreepDataset(
    "347", "foil", "1pct",
    "ORNL/TM-2000/304 Fig.12 anchor (732 C, 48.3 MPa, 1 %, ~160 h) with "
    "n=3.3 and Q/R=16283 K from Osman et al. 2020",
    "[M] on [V]", powerlaw=(_LOG10B_347_1PCT, 3.3, OSD_Q_OVER_R_347)))
_register(CreepDataset(
    "347", "foil", "rupture",
    "Osman et al. 2020: t_r = B sigma^-3.3, anchored at 700 C / 100 MPa "
    "/ 184 h",
    "[M] on [V]/[S]",
    powerlaw=(_LOG10B_347_RUPTURE, 3.3, OSD_Q_OVER_R_347)))


@dataclass(frozen=True)
class CreepPoint:
    """A creep stress with everything needed to audit it."""

    sigma: float                 # Pa
    alloy: str
    product_form_used: str
    criterion: str
    source: str
    mark: str
    in_range: bool = True
    provenance: tuple[str, ...] = ()


# --- interpolation -----------------------------------------------------------


def _row_slope(rows: dict, temp_c: float) -> float:
    """d log10(sigma) / d log10(t) for a row, borrowed if it is short.

    A single-point row (HR-120 plate at 649 C has only the 1 000 h entry)
    cannot define a slope. Borrowing the slope of the nearest row that
    has two or more points is a declared modelling choice [M], and it is
    tagged so the caller can see it happened.
    """
    pts = rows.get(temp_c, ())
    if len(pts) >= 2:
        t = np.log10([p[0] for p in pts])
        s = np.log10([p[1] for p in pts])
        return float(np.polyfit(t, s, 1)[0])
    best, best_gap = None, math.inf
    for other, opts in rows.items():
        if len(opts) >= 2 and abs(other - temp_c) < best_gap:
            best, best_gap = other, abs(other - temp_c)
    if best is None:
        return 0.0
    return _row_slope(rows, best)


def _sigma_row(rows: dict, temp_c: float, t_h: float) -> tuple[float, bool]:
    """sigma(t) inside one temperature row, log-log, with extrapolation.

    Extrapolation in time is ALLOWED here and flagged, not clamped. That
    is deliberate and it matters: clamping the rupture curve at the end
    of its table makes ``t_rupture`` saturate, the magnitude detector
    then reports a ratio of exactly 1.0, and a healthy model becomes
    indistinguishable from a rupture transplant.
    """
    pts = sorted(rows[temp_c])
    lt = math.log10(max(t_h, 1e-12))
    ts = np.log10([p[0] for p in pts])
    ss = np.log10([p[1] for p in pts])
    if len(pts) == 1:
        slope = _row_slope(rows, temp_c)
        return 10.0 ** (ss[0] + slope * (lt - ts[0])), False
    if lt < ts[0] or lt > ts[-1]:
        # linear extrapolation on the nearest segment, in log-log
        if lt < ts[0]:
            i0, i1 = 0, 1
        else:
            i0, i1 = -2, -1
        slope = (ss[i1] - ss[i0]) / (ts[i1] - ts[i0])
        return 10.0 ** (ss[i1] + slope * (lt - ts[i1])), False
    return 10.0 ** float(np.interp(lt, ts, ss)), True


def _sigma_table(ds: CreepDataset, t_k: float,
                 t_h: float) -> tuple[float, bool, tuple[str, ...]]:
    temps = sorted(ds.rows)
    t_c = t_k - 273.15
    notes: list[str] = []
    in_range = True
    if t_c <= temps[0]:
        lo = hi = temps[0]
        if t_c < temps[0] - 1e-9:
            in_range = False
            notes.append("extrapolated_T_low(clamped)")
    elif t_c >= temps[-1]:
        lo = hi = temps[-1]
        if t_c > temps[-1] + 1e-9:
            in_range = False
            notes.append("extrapolated_T_high(clamped)")
    else:
        lo = max(x for x in temps if x <= t_c)
        hi = min(x for x in temps if x >= t_c)
    s_lo, ok_lo = _sigma_row(ds.rows, lo, t_h)
    if hi == lo:
        s, ok_hi = s_lo, ok_lo
    else:
        s_hi, ok_hi = _sigma_row(ds.rows, hi, t_h)
        w = (t_c - lo) / (hi - lo)
        s = s_lo + w * (s_hi - s_lo)          # linear in T, per the spec
    if not (ok_lo and ok_hi):
        in_range = False
        notes.append("extrapolated_time")
    return s, in_range, tuple(notes)


def _sigma_powerlaw(ds: CreepDataset, t_k: float, t_h: float) -> float:
    log10b, n_exp, q_over_r = ds.powerlaw
    log10_sigma = (log10b + q_over_r / t_k - math.log10(t_h)) / n_exp
    return 10.0 ** log10_sigma


def _resolve_dataset(alloy: str, product_form: str,
                     criterion: str) -> tuple[CreepDataset, tuple[str, ...]]:
    key = (alloy, product_form, criterion)
    if key in _DATASETS:
        return _DATASETS[key], ()
    for form in ("foil", "sheet", "plate", "bar"):
        alt = (alloy, form, criterion)
        if alt in _DATASETS:
            note = f"form_substituted:{form}->{product_form}"
            if product_form == "foil" and form != "foil":
                note += f";foil_derate_declared={FOIL_DERATE}"
            return _DATASETS[alt], (note,)
    raise ContractError(
        f"no {criterion} dataset for alloy {alloy!r}; supported: "
        f"{sorted({a for a, _, c in _DATASETS if c == criterion})}")


def _creep_stress(alloy: str, T_K: float, t_h: float, product_form: str,
                  criterion: str) -> CreepPoint:
    if t_h <= 0.0 or not math.isfinite(t_h) or not math.isfinite(T_K):
        raise ContractError(f"non-physical (T_K={T_K}, t_h={t_h})")
    ds, notes = _resolve_dataset(alloy, product_form, criterion)
    if ds.is_table:
        sigma_mpa, in_range, more = _sigma_table(ds, T_K, t_h)
        notes = notes + more
    else:
        sigma_mpa, in_range = _sigma_powerlaw(ds, T_K, t_h), True
    if any("foil_derate_declared" in n for n in notes):
        sigma_mpa *= FOIL_DERATE
    return CreepPoint(_to_si(sigma_mpa, "MPa"), alloy, ds.product_form,
                      criterion, ds.source, ds.mark, in_range, notes)


def sigma_1pct_detail(alloy: str, T_K: float, t_h: float,
                      product_form: str = "foil") -> CreepPoint:
    """Stress giving 1 % accumulated creep strain in `t_h` hours, audited."""
    return _creep_stress(alloy, T_K, t_h, product_form, "1pct")


def sigma_1pct(alloy: str, T_K: float, t_h: float,
               product_form: str = "foil") -> float:
    """Stress [Pa] for 1 % creep strain at `T_K` kelvin in `t_h` hours."""
    return sigma_1pct_detail(alloy, T_K, t_h, product_form).sigma


def sigma_rupture(alloy: str, T_K: float, t_h: float,
                  product_form: str = "foil") -> float:
    """Stress [Pa] to rupture. Reference quantity ONLY.

    Never call this to size a recuperator: it exists so that the
    detectors of section 4 have something to compare against, and so
    that a rupture-only material record can be recognised.
    """
    return _creep_stress(alloy, T_K, t_h, product_form, "rupture").sigma


def _invert_time(fn, alloy: str, T_K: float, sigma: float,
                 product_form: str) -> float:
    """Bisect log10(t) on a monotone decreasing sigma(t)."""
    lo, hi = -2.0, 6.0
    f_lo = fn(alloy, T_K, 10.0 ** lo, product_form) - sigma
    f_hi = fn(alloy, T_K, 10.0 ** hi, product_form) - sigma
    if f_lo <= 0.0:
        return 10.0 ** lo
    if f_hi >= 0.0:
        return 10.0 ** hi
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if fn(alloy, T_K, 10.0 ** mid, product_form) - sigma > 0.0:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-10:
            break
    return 10.0 ** (0.5 * (lo + hi))


def time_to_1pct_hours(alloy: str, T_K: float, sigma: float,
                       product_form: str = "foil") -> float:
    """Hours to reach 1 % accumulated creep strain at (T_K, sigma[Pa])."""
    return _invert_time(sigma_1pct, alloy, T_K, sigma, product_form)


def time_to_rupture_hours(alloy: str, T_K: float, sigma: float,
                          product_form: str = "foil") -> float:
    """Hours to rupture. Reference ONLY - see :func:`sigma_rupture`."""
    return _invert_time(sigma_rupture, alloy, T_K, sigma, product_form)


# --- Larson-Miller and Orr-Sherby-Dorn, scales in the names ------------------


def larson_miller_kelvin_hours(T_K: float, t_hours: float,
                               C: float = LMP_CONSTANT_C) -> float:
    """``PLM = T_K * (C + log10 t_h)``. Kelvin. Hours. log10.

    The scale is in the function name because the degR/K swap is a known
    family bug: the same expression with T in degR returns 1.8x the
    number, which still looks like a Larson-Miller parameter. Use
    :func:`guard_plm_band` on any recuperator-band evaluation.

    This parameterisation is a RUPTURE parameterisation (Osman et al.
    2020). It is exported so it can be recognised and refused, never so
    that a recuperator can be sized with it.
    """
    if t_hours <= 0.0:
        raise ContractError("Larson-Miller needs a positive time in hours")
    return float(T_K) * (float(C) + math.log10(float(t_hours)))


def larson_miller_rankine_hours(T_degR: float, t_hours: float,
                                C: float = LMP_CONSTANT_C) -> float:
    """The same expression on the Rankine scale. Present ONLY so a test
    can assert that the two differ by exactly 1.8 and that the band guard
    catches the swap. Nothing in the model may call it."""
    if t_hours <= 0.0:
        raise ContractError("Larson-Miller needs a positive time in hours")
    return float(T_degR) * (float(C) + math.log10(float(t_hours)))


def life_hours_from_plm_kelvin(plm: float, T_K: float,
                               C: float = LMP_CONSTANT_C) -> float:
    """Invert the Kelvin/hours PLM: ``t = 10**(PLM/T_K - C)``."""
    return 10.0 ** (float(plm) / float(T_K) - float(C))


def guard_plm_band(plm: float) -> float:
    """Refuse a PLM outside 19 000-27 000, which is the degR/K trap.

    In kelvin over the tested range the parameter runs 20 000-24 000; in
    degrees Rankine the same points give 36 000-43 000. One assertion
    separates them.
    """
    lo, hi = LMP_BAND
    if not (lo < plm < hi):
        raise ContractError(
            f"Larson-Miller parameter {plm:.0f} is outside the "
            f"{lo:.0f}-{hi:.0f} kelvin/hours band; the usual cause is a "
            "temperature passed in degR (the swap multiplies PLM by 1.8)")
    return plm


def orr_sherby_dorn_log10(t_hours: float, T_K: float,
                          q_over_r: float = OSD_Q_OVER_R_347) -> float:
    """``P_OSD = log10(t_h) - (Q/R)/T_K``. The log10 form, said out loud.

    The second unit trap of this module. The published 16283 K implies
    Q = 135 kJ/mol if the parameter is read with `ln` and 312 kJ/mol if
    it is read with `log10`; the same paper states 332 kJ/mol, so the
    parameterisation is log10-based. Anyone re-implementing this must
    not assume the natural logarithm.
    """
    return math.log10(float(t_hours)) - float(q_over_r) / float(T_K)


def osd_activation_energy(q_over_r: float = OSD_Q_OVER_R_347,
                          log10_form: bool = True) -> float:
    """Q [J/mol] implied by a Q/R value, under either reading."""
    return (math.log(10.0) if log10_form else 1.0) * R_GAS * q_over_r


def f1_ratio_fallback(T_K: float) -> float:
    """Declared sigma_1pct / sigma_rupture ratio, for alloys with no table.

    Never silent: the caller has to opt in with ``allow_ratio_fallback``,
    the material record still has to declare its strain criterion, and
    the result carries ``source="ratio_from_rupture"``. Shape from the
    measured ratios of f0 section 2.6. [M] on [V].
    """
    if T_K <= 950.0:
        f1 = 0.80
    elif T_K >= 1075.0:
        f1 = 0.40
    else:
        f1 = 0.80 - 0.0035 * (T_K - 950.0)
    return min(max(f1, _F1_CLAMP[0]), _F1_CLAMP[1])


# =============================================================================
# 4. THE HARD CHECK - four detectors against a rupture transplant
# =============================================================================


def validate_creep_record(record: dict, *,
                          mechanism: str = "recuperator") -> dict:
    """Detector 1a: the contract guard. Cheap, exact, and unbypassable.

    A material record reaching the recuperator path must declare
    ``strain_criterion: "1pct"``. "rupture" raises; a missing field
    raises; and an LMP block without BOTH its unit fields raises, because
    a Larson-Miller constant whose temperature scale is unstated is the
    family's known bug in dataset form.
    """
    crit = record.get("strain_criterion")
    if crit is None:
        raise MissingStrainCriterion(
            "material record has no strain_criterion; the recuperator "
            "criterion is 1 % accumulated creep strain at t_life "
            "(CONVENTIONS L1)")
    if mechanism == "recuperator" and crit != "1pct":
        raise MissingStrainCriterion(
            f"strain_criterion={crit!r} is refused on the recuperator "
            "path: the component fails by the air cell CLOSING, not by "
            "the foil breaking. Measured penalty of the substitution: "
            "3-12x on life, silently.")
    if any(k.startswith("lmp_") for k in record):
        for needed in ("lmp_time_unit", "lmp_temperature_unit"):
            if needed not in record:
                raise ContractError(
                    f"record carries lmp_* fields but no {needed}; "
                    "an unstated temperature scale is the degR/K bug")
        if record["lmp_temperature_unit"] != "K":
            raise ContractError(
                "lmp_temperature_unit must be 'K' (CONVENTIONS L2); "
                f"got {record['lmp_temperature_unit']!r}")
        if record["lmp_time_unit"] != "h":
            raise ContractError(
                "lmp_time_unit must be 'h' (CONVENTIONS L2); got "
                f"{record['lmp_time_unit']!r}")
    return record


def detector_magnitude(alloy: str, T_K: float, sigma: float,
                       product_form: str = "foil") -> dict:
    """Detector 2: the real one. ``t_rupture / t_1pct`` must be 2-20.

    A rupture transplant makes this ratio **exactly 1.0**, because the
    two curves are then the same curve. That is the whole point: a
    correct-looking port passes every smoke test and fails only here.
    """
    t_r = time_to_rupture_hours(alloy, T_K, sigma, product_form)
    t_1 = time_to_1pct_hours(alloy, T_K, sigma, product_form)
    ratio = _safe_ratio(t_r, t_1)
    lo, hi = TIME_FACTOR_BAND
    ok = lo <= ratio <= hi
    return {"detector": "magnitude", "alloy": alloy, "T_K": T_K,
            "sigma_Pa": sigma, "t_rupture_h": t_r, "t_1pct_h": t_1,
            "ratio": ratio, "band": TIME_FACTOR_BAND, "ok": ok,
            "transplant_signature": abs(ratio - 1.0) < 1e-6}


def detector_ordering(recuperator_band_only: bool = True) -> dict:
    """Detector 3: unit-free, cannot be tuned away.

    For every tabulated (alloy, form, T, t): ``sigma_1pct < sigma_rupture``
    STRICTLY. Equality anywhere means the rupture curve is being served.

    The numeric band 0.35-0.95 that f0 section 1.4 specifies is checked
    only inside the recuperator temperature band, and the reason is
    itself a finding: over the FULL producer tables the ratio reaches
    0.19 (625 sheet, 982 C, 100 h) and 0.97 (HR-120 sheet, 927 C,
    1000 h), both outside the specified band. Strict ordering holds
    everywhere; the numeric band is a property of 700-820 C only, which
    is exactly the range CONVENTIONS L1 quotes it for.
    """
    lo_band, hi_band = SIGMA_RATIO_BAND_RECUPERATOR
    t_lo, t_hi = RECUPERATOR_BAND_K
    violations, ratios, checked = [], [], 0
    for (alloy, form, crit), ds in sorted(_DATASETS.items()):
        if crit != "1pct" or not ds.is_table:
            continue
        for temp_c, pts in sorted(ds.rows.items()):
            t_k = _to_si(temp_c, "degC")
            for t_h, _ in pts:
                s1 = sigma_1pct(alloy, t_k, t_h, form)
                sr = sigma_rupture(alloy, t_k, t_h, form)
                checked += 1
                if not s1 < sr:
                    violations.append(
                        (alloy, form, temp_c, t_h, s1, sr, "not_strict"))
                    continue
                ratio = s1 / sr
                inside = t_lo <= t_k <= t_hi
                if inside or not recuperator_band_only:
                    ratios.append(ratio)
                    if not (lo_band <= ratio <= hi_band):
                        violations.append(
                            (alloy, form, temp_c, t_h, ratio, None,
                             "outside_band"))
    return {"detector": "ordering", "checked": checked,
            "n_in_band": len(ratios),
            "ratio_min": min(ratios) if ratios else float("nan"),
            "ratio_max": max(ratios) if ratios else float("nan"),
            "violations": violations, "ok": not violations}


def detector_anchor() -> dict:
    """Detector 4: the frozen ORNL Fig. 12 regression anchor.

    Commercial 347 SS foil at 732 C / 48.3 MPa must reach 1 % strain in
    150-250 h - not in thousands of hours. This anchor also fixes the
    347 law's constant, so it is a regression guard rather than an
    independent test; the independent one is the magnitude detector at
    700 C / 100 MPa, where the law was NOT calibrated and still lands
    inside the 2-20 band.
    """
    t_k = _to_si(732.0, "degC")
    t_h = time_to_1pct_hours("347", t_k, _to_si(48.3, "MPa"), "foil")
    return {"detector": "anchor", "t_1pct_h": t_h, "band": (150.0, 250.0),
            "ok": 150.0 <= t_h <= 250.0,
            "source": "ORNL/TM-2000/304 Fig. 12"}


def run_transplant_detectors(record: dict | None = None,
                             cases: tuple = ()) -> dict:
    """All four detectors at once. Any single one is defeatable alone.

    Returns a report rather than raising, so that a caller can print it;
    :func:`assert_no_rupture_transplant` is the raising wrapper.
    """
    out: dict = {"contract": None, "magnitude": [], "ordering": None,
                 "anchor": None}
    if record is not None:
        try:
            validate_creep_record(record)
            out["contract"] = {"ok": True}
        except ContractError as exc:
            out["contract"] = {"ok": False, "error": str(exc)}
    if not cases:
        cases = (("625", "sheet", _to_si(760.0, "degC"), _to_si(79.0, "MPa")),
                 ("625", "sheet", _to_si(704.0, "degC"), _to_si(186.0, "MPa")),
                 ("HR120", "plate", _to_si(760.0, "degC"),
                  _to_si(85.0, "MPa")),
                 ("HR120", "plate", _to_si(871.0, "degC"),
                  _to_si(45.0, "MPa")),
                 ("347", "foil", _to_si(700.0, "degC"),
                  _to_si(100.0, "MPa")))
    for alloy, form, t_k, sig in cases:
        out["magnitude"].append(detector_magnitude(alloy, t_k, sig, form))
    out["ordering"] = detector_ordering()
    out["anchor"] = detector_anchor()
    out["ok"] = (
        (out["contract"] is None or out["contract"]["ok"])
        and all(m["ok"] for m in out["magnitude"])
        and out["ordering"]["ok"] and out["anchor"]["ok"])
    return out


def assert_no_rupture_transplant(record: dict | None = None) -> dict:
    """Raise :class:`RuptureTransplant` if any detector fires."""
    rep = run_transplant_detectors(record)
    if not rep["ok"]:
        bad = [m for m in rep["magnitude"] if not m["ok"]]
        sig = [m for m in rep["magnitude"] if m["transplant_signature"]]
        raise RuptureTransplant(
            "rupture-transplant detectors fired: "
            f"contract={rep['contract']}, failing_magnitude={len(bad)}, "
            f"exact-1.0 signatures={len(sig)}, "
            f"ordering_violations={len(rep['ordering']['violations'])}, "
            f"anchor_ok={rep['anchor']['ok']}")
    return rep


# =============================================================================
# 5. Oxidative thinning
# =============================================================================
# Three incompatible k_p conventions circulate and all three were met in
# the source work, so the conversions are functions with tests rather
# than a number someone copied.


def kp_mg2_cm4_h_to_si(kp: float) -> float:
    """mg^2 cm^-4 h^-1 -> kg^2 m^-4 s^-1 (mass-gain convention)."""
    return float(kp) * (1.0e-2 ** 2) / HOUR


def kp_g2_cm4_s_to_si(kp: float) -> float:
    """g^2 cm^-4 s^-1 -> kg^2 m^-4 s^-1 (mass-gain convention)."""
    return float(kp) * (1.0e1 ** 2)


def massgain_to_metal_loss(dm_per_area: float, rho_metal: float = 7900.0,
                           stoich: float = 2.1667) -> float:
    """Metal thickness lost per face [m] for a mass gain [kg/m^2].

    For an adherent Cr2O3 scale the metal consumed per unit area is
    ``(dm/A) * 2*M_Cr/(3*M_O) = 2.167*(dm/A)``, so 1 mg/cm^2 of mass gain
    is 2.74 um of metal at 7.9 g/cm^3. [M] on stoichiometry.
    """
    return stoich * float(dm_per_area) / float(rho_metal)


def kp_massgain_to_metal_loss(kp_si: float, rho_metal: float = 7900.0,
                              stoich: float = 2.1667) -> float:
    """Mass-gain k_p [kg^2 m^-4 s^-1] -> metal-loss k_p [m^2/s].

    ``k_p = (stoich/rho)^2 * k_p_massgain``, because the loss per face is
    ``sqrt(k_p*tau)`` and the mass gain is ``sqrt(k_p_massgain*tau)``.
    """
    return (stoich / float(rho_metal)) ** 2 * float(kp_si)


#: Interim metal-loss constant. Derived, not transcribed: the primary
#: datum is TP347HFG in steam at 700 C, dm/A = 0.00537 mg cm^-2 h^-0.5
#: [V], pushed through the conversions above. It ships [M] because it is
#: TUBE data in steam, not FOIL data in wet exhaust: OSTI was unreachable
#: during F0 and the foil-specific papers could not be opened.
#: Declared band: x/ divided by 3.
_KP_MASSGAIN_347HFG_700C = 0.00537 ** 2          # mg^2 cm^-4 h^-1 [V]
K_P_DEFAULT = kp_massgain_to_metal_loss(
    kp_mg2_cm4_h_to_si(_KP_MASSGAIN_347HFG_700C))         # m^2/s [M]
K_P_BAND = (K_P_DEFAULT / 3.0, K_P_DEFAULT * 3.0)         # [M]
K_P_SOURCE = ("steam_tube_data_not_foil: TP347HFG, steam, 700 C, "
              "Materials 2019 PMC6416569 [V]; converted to metal loss "
              "[M]; band x/3; OSTI unreachable during F0 (gap O1)")


def oxidative_thinning(t0: float, tau_s: float, T_metal_K: float,
                       scale_former: str = "Cr2O3",
                       k_p: float | None = None) -> float:
    """Load-bearing thickness after `tau_s` seconds of oxidation, both faces.

    ``t_eff(tau) = t0 - 2*sqrt(k_p*tau)``  with k_p in m^2/s.

    Report 05 section 6.5 prints ``t0 - 2*k_p*sqrt(tau)``, which is
    dimensionally wrong: the parabolic rate constant carries length^2 /
    time, so it belongs INSIDE the root. CONVENTIONS L3 froze the
    corrected form and it is what is implemented.

    Raises :class:`ProtectiveRegimeExceeded` above the ceiling of the
    declared scale former rather than extrapolating (CONVENTIONS L4).
    """
    if scale_former not in T_SCALE_CEILING_K:
        raise ContractError(
            f"unknown scale former {scale_former!r}; declare one of "
            f"{sorted(T_SCALE_CEILING_K)}")
    ceiling = T_SCALE_CEILING_K[scale_former]
    if T_metal_K > ceiling:
        raise ProtectiveRegimeExceeded(
            f"metal at {T_metal_K - 273.15:.0f} C is above the "
            f"{ceiling - 273.15:.0f} C protective-regime ceiling of "
            f"{scale_former}: kinetics there are LINEAR, not parabolic "
            "(ORNL/TM-2000/304 Fig. 13), and the sqrt law under-predicts "
            "metal loss without bound")
    kp = K_P_DEFAULT if k_p is None else float(k_p)
    if kp < 0.0 or tau_s < 0.0:
        raise ContractError("k_p and tau must be non-negative")
    return float(t0) - 2.0 * math.sqrt(kp * float(tau_s))


# =============================================================================
# 6. Accumulated creep strain, with the section shrinking under the load
# =============================================================================


@dataclass(frozen=True)
class CreepLife:
    """Result of the 1 %-strain evaluation. `strain_criterion` is always
    emitted beside the life number: omitting it is forbidden item F6 of
    the F0 specification, because it makes a transplant undetectable
    downstream."""

    strain: float                  # accumulated, dimensionless (0.01 = 1 %)
    strain_criterion: str          # always "1pct"
    t_eff_final: float             # m
    sigma_final: float             # Pa
    limiting: str                  # "creep" | "section" | "none"
    margin: float                  # EPS_LIMIT - strain
    provenance: tuple[str, ...]


def accumulated_strain(alloy: str, T_hot_end_K: float, sigma0: float,
                       t0: float, tau_life_h: float, *,
                       scale_former: str = "Cr2O3",
                       product_form: str = "foil",
                       k_p: float | None = None,
                       n_steps: int = 64) -> CreepLife:
    """Robinson time-fraction integration on the 1 %-STRAIN curve.

    ``d(eps)/EPS_LIMIT = dtau / t_1pct(T, sigma(tau))`` with
    ``sigma(tau) = sigma0 * t0 / t_eff(tau)``.

    Two things are deliberate:

    * the temperature argument is the HOT-END metal temperature and there
      is no way to pass a mean (forbidden item F4). A mean temperature
      would put the criterion where the metal is not.
    * time is carried in SECONDS for the thinning law and in HOURS for
      the creep tables, and the conversion is explicit. The pseudocode in
      f0 section 4 mixes them - it feeds `tau` in seconds to `t_eff` and
      the same `dtau` to `t_1pct`, which reads hours - a factor of 3600.
    """
    if tau_life_h <= 0.0:
        raise ContractError("tau_life must be positive")
    if t0 <= 0.0:
        raise ContractError("t0 must be positive")
    kp_src = "declared" if k_p is not None else "default"
    notes = ["strain_criterion=1pct", "T_basis=hot_end",
             f"alloy={alloy}", f"k_p_source={kp_src}"]
    tau_life_s = tau_life_h * HOUR
    dtau_s = tau_life_s / n_steps
    eps, tau_s = 0.0, 0.0
    te = float(t0)
    sig = float(sigma0)
    for _ in range(n_steps):
        te = oxidative_thinning(t0, tau_s + 0.5 * dtau_s, T_hot_end_K,
                                scale_former, k_p)
        if te <= T_EFF_FLOOR * t0:
            raise SectionConsumed(
                f"oxidation consumed the section below {T_EFF_FLOOR:.0%} "
                f"of t0 at tau={tau_s / HOUR:.0f} h (g18)",
                where="oxidative_thinning", value=te / t0)
        sig = sigma0 * t0 / te
        t_1 = time_to_1pct_hours(alloy, T_hot_end_K, sig, product_form)
        eps += EPS_LIMIT * (dtau_s / HOUR) / t_1
        tau_s += dtau_s
    return CreepLife(eps, "1pct", te, sig,
                     "creep" if eps > EPS_LIMIT else "none",
                     EPS_LIMIT - eps, tuple(notes))


# =============================================================================
# 7. Thermal fatigue of start-up cycles
# =============================================================================
# Mechanical properties. The alpha values are handbook [S]; the E and
# yield knockdowns with temperature are declared [M] linear fits over
# handbook end points, and they are used only for SCREENING.

_MECHANICAL = {
    "347": {"alpha": 18.5e-6, "E0": 200.0e9,
            "yield": ((293.0, 205e6), (673.0, 130e6), (873.0, 110e6),
                      (1073.0, 95e6))},
    "625": {"alpha": 14.0e-6, "E0": 208.0e9,
            "yield": ((293.0, 490e6), (873.0, 415e6), (1073.0, 300e6))},
    "HR120": {"alpha": 16.6e-6, "E0": 211.0e9,
              "yield": ((293.0, 320e6), (873.0, 210e6), (1073.0, 175e6))},
}
#: Declared linear modulus knockdown, 1/K, applied from 293 K. [M]
E_KNOCKDOWN = 3.5e-4


def youngs_modulus(alloy: str, T_K: float) -> float:
    """E(T) [Pa], declared linear knockdown from room temperature. [M]"""
    e0 = _MECHANICAL[alloy]["E0"]
    return max(0.15 * e0, e0 * (1.0 - E_KNOCKDOWN * (float(T_K) - 293.0)))


def yield_strength(alloy: str, T_K: float) -> float:
    """Yield strength [Pa] at temperature, linear between handbook points."""
    pts = _MECHANICAL[alloy]["yield"]
    ts = np.array([p[0] for p in pts], dtype=float)
    ys = np.array([p[1] for p in pts], dtype=float)
    return float(np.interp(float(T_K), ts, ys))


def thermal_expansion(alloy: str) -> float:
    """Mean linear expansion coefficient [1/K]. [S]"""
    return _MECHANICAL[alloy]["alpha"]


@dataclass(frozen=True)
class ThermalFatigueScreen:
    """Screening of the start-up transient. NOT a fatigue certification.

    ``n_allow`` is None whenever the material record carries no fatigue
    curve, and that is the honest answer: ASME VIII-2 Annex 3-F above
    650 C and the creep-fatigue bilinear rule are open gaps (f0 gap O7,
    report 05 section 6.3 item 3), and inventing a curve here would be
    the exact dishonest failure the family forbids.
    """

    dt_transient_K: float
    restraint: float
    compliance_strategy: str
    sigma_thermal: float           # Pa, fully elastic estimate
    sigma_yield: float             # Pa, at metal temperature
    yield_ratio: float             # sigma_thermal / sigma_yield
    strain_range: float            # dimensionless, mechanical
    n_allow: float | None
    n_cycles_design: float
    compliance_required: bool
    notes: tuple[str, ...]

    @property
    def ok(self) -> bool:
        return self.yield_ratio <= 1.0


def thermal_fatigue_screening(
        alloy: str, T_metal_K: float, *,
        compliance_strategy: str = "brazed_plate_fin",
        dt_transient_K: float = DT_PLATE_TRANSIENT_K,
        n_cycles_design: float = 3000.0,
        fatigue_curve: tuple | None = None) -> ThermalFatigueScreen:
    """Start-up transient screening for a core with a declared compliance.

    ``sigma = restraint * E(T) * alpha * dT`` and the mechanical strain
    range is ``restraint * alpha * dT``. The restraint factor is the
    input the optimiser actually gets to move: a primary-surface core
    gets its flexibility free (foils joined only at their ends, cells
    that "move freely"), a brazed plate-fin core is "much more
    constrained ... a more rigid structure" and has to have compliance
    designed in.

    Anchor and its shortfall, stated rather than tuned away: the
    fully-restrained elastic estimate at the measured 83.3 K transient
    lands near 2.2x yield, while the patent measures 3:1 to 4:1 at the
    inner diameter where the disks are forced flat against the rear
    header. The gap is bending that a pure restraint model does not
    carry, so this screen is NON-CONSERVATIVE at that location and says
    so in its notes instead of absorbing a fitted factor.
    """
    if compliance_strategy not in COMPLIANCE_RESTRAINT:
        raise ContractError(
            f"unknown compliance_strategy {compliance_strategy!r}; "
            f"declare one of {sorted(COMPLIANCE_RESTRAINT)}")
    restraint = COMPLIANCE_RESTRAINT[compliance_strategy]
    alpha = thermal_expansion(alloy)
    e_mod = youngs_modulus(alloy, T_metal_K)
    strain = restraint * alpha * float(dt_transient_K)
    sigma = e_mod * strain
    s_y = yield_strength(alloy, T_metal_K)
    ratio = _safe_ratio(sigma, s_y)
    notes = [f"compliance_strategy={compliance_strategy}",
             f"restraint={restraint} [M]",
             "dT_transient=150 degF = 83.3 K [V] US 5,368,095"]
    if compliance_strategy == "brazed_plate_fin":
        lo, hi = YIELD_EXCEEDANCE_ANCHOR
        notes.append(
            f"anchor: measured yield exceedance {lo}:1-{hi}:1 at the "
            f"header ID; elastic screen gives {ratio:.2f}:1, so the "
            "screen is NON-CONSERVATIVE there (bending not modelled)")
        notes.append(
            f"blind-plate tearing observed in <= {TEARING_HOURS_ANCHOR[0]:.0f}"
            f" h of cycling; supported core reached "
            f"{TEARING_HOURS_ANCHOR[1]:.0f} h [V]")
    n_allow = None
    if fatigue_curve is not None:
        eps_f, c_exp = fatigue_curve            # Coffin-Manson, declared
        n_allow = (0.5 * strain / eps_f) ** (1.0 / c_exp)
        notes.append("n_allow from a DECLARED Coffin-Manson pair")
    else:
        notes.append(
            "n_allow is None: no fatigue curve in the record. ASME VIII-2 "
            "Annex 3-F above 650 C and the creep-fatigue bilinear rule "
            "are open gaps (f0 O7); g15 stays BLOCKED rather than green")
    return ThermalFatigueScreen(
        float(dt_transient_K), restraint, compliance_strategy, sigma, s_y,
        ratio, strain, n_allow, float(n_cycles_design),
        compliance_required=(ratio > 1.0), notes=tuple(notes))


# =============================================================================
# 8. Material selection map
# =============================================================================


def max_gas_inlet_temperature_K(family: str) -> float:
    """Hot-gas inlet ceiling of a material family. [V] ORNL p.13."""
    for name, limit_c in MATERIAL_TEMPERATURE_MAP:
        if name == family:
            return math.inf if limit_c == math.inf else _to_si(limit_c,
                                                               "degC")
    raise ContractError(
        f"unknown material family {family!r}; the map has "
        f"{[n for n, _ in MATERIAL_TEMPERATURE_MAP]}")


def admissible_families(T_gas_in_K: float) -> tuple[str, ...]:
    """Every family whose ceiling covers this hot-gas inlet temperature."""
    return tuple(n for n, _ in MATERIAL_TEMPERATURE_MAP
                 if T_gas_in_K <= max_gas_inlet_temperature_K(n))


def scale_former_ceiling_K(alloy_or_former: str) -> float:
    """Ceiling of the OXIDE axis, which is independent of the strength axis.

    Cr2O3 formers serve to ~800 C; above that only Al2O3 formers survive.
    An alloy can be strong enough and still be out of scope here - that
    independence is the point, and it is why g16 and g17 are two
    constraints and not one.
    """
    former = SCALE_FORMER_OF.get(alloy_or_former, alloy_or_former)
    if former not in T_SCALE_CEILING_K:
        raise ContractError(f"unknown scale former {alloy_or_former!r}")
    return T_SCALE_CEILING_K[former]


def check_material_selection(family: str, alloy: str,
                             T_gas_in_K: float,
                             T_metal_K: float) -> dict:
    """Both axes at once, reported separately."""
    t_family = max_gas_inlet_temperature_K(family)
    t_oxide = scale_former_ceiling_K(alloy)
    return {"family": family, "alloy": alloy,
            "scale_former": SCALE_FORMER_OF.get(alloy, "unknown"),
            "T_gas_in_K": T_gas_in_K, "T_family_max_K": t_family,
            "T_metal_K": T_metal_K, "T_oxide_max_K": t_oxide,
            "strength_ok": T_gas_in_K <= t_family,
            "oxidation_ok": T_metal_K <= t_oxide,
            "mark": "[V]"}


# =============================================================================
# 9. Flow-induced vibration - SCREENING ONLY
# =============================================================================

FIV_DISCLAIMER = (
    "SCREENING ONLY. This is not a TEMA section V certification and does "
    "not substitute for one. The TEMA guidelines are themselves "
    "recognised as more conservative than detailed predictions; "
    "declaring a screening as a certification would be the dishonest "
    "failure the family forbids.")


def tube_natural_frequency(length: float, e_mod: float, inertia: float,
                           mass_per_length: float,
                           end_condition: str = "clamped_clamped") -> float:
    """First-mode natural frequency [Hz] of a tube span between supports.

    ``f_n = (lambda^2 / (2*pi*L^2)) * sqrt(E*I/m)`` with `m` the total
    mass per unit length: tube metal + contained fluid + added mass of
    the shell-side fluid. Leaving the fluid terms out is the usual way a
    screening comes out optimistic.
    """
    if length <= 0.0 or mass_per_length <= 0.0:
        return math.inf
    lam2 = BEAM_MODE_1[end_condition]
    return lam2 / (2.0 * math.pi * length ** 2) * math.sqrt(
        e_mod * inertia / mass_per_length)


def connors_critical_velocity(f_n: float, d_o: float, mass_per_length: float,
                              damping_log_dec: float, rho_shell: float,
                              pattern: str = "normal_triangular") -> float:
    """Connors fluidelastic instability threshold [m/s].

    ``V_c = C * f_n * D * sqrt(m*delta / (rho*D^2))``.

    The constant C depends on the bundle pattern and the F0/report-05
    material marks it [?]; the values shipped are the commonly published
    ones and are labelled secondary, never verified.
    """
    if pattern not in CONNORS_C:
        raise ContractError(
            f"unknown bundle pattern {pattern!r}; have {sorted(CONNORS_C)}")
    if d_o <= 0.0 or rho_shell <= 0.0:
        return math.inf
    group = mass_per_length * damping_log_dec / (rho_shell * d_o ** 2)
    if group < 0.0:
        return math.inf
    return CONNORS_C[pattern] * f_n * d_o * math.sqrt(group)


def vortex_shedding_frequency(velocity: float, d_o: float,
                              strouhal: float = STROUHAL) -> float:
    """``f_s = St * V / D``, St ~ 0.2 for a tube in cross flow."""
    if d_o <= 0.0:
        return math.inf
    return strouhal * float(velocity) / float(d_o)


@dataclass(frozen=True)
class FIVScreen:
    f_n: float
    v_critical: float
    v_ratio: float                 # V_bundle / V_c
    f_shedding: float
    lock_in_ratio: float           # f_s / f_n
    lock_in_risk: bool
    ok: bool
    disclaimer: str = FIV_DISCLAIMER


def fiv_screening(v_bundle: float, f_n: float, d_o: float,
                  mass_per_length: float, damping_log_dec: float,
                  rho_shell: float,
                  pattern: str = "normal_triangular") -> FIVScreen:
    """Connors + vortex shedding, for the precooler micro-tube bank.

    The literature acceptance bar is 0.8 of the critical velocity; the
    Phy-HX bar is 0.6, deliberately more conservative because this is a
    screening. Lock-in is flagged when the shedding frequency sits within
    20 % of the natural frequency.
    """
    v_c = connors_critical_velocity(f_n, d_o, mass_per_length,
                                    damping_log_dec, rho_shell, pattern)
    ratio = _safe_ratio(v_bundle, v_c)
    f_s = vortex_shedding_frequency(v_bundle, d_o)
    lock = _safe_ratio(f_s, f_n)
    lock_risk = 0.8 <= lock <= 1.2
    return FIVScreen(f_n, v_c, ratio, f_s, lock, lock_risk,
                     ok=(ratio <= FIV_VELOCITY_BAR and not lock_risk))


# =============================================================================
# 10. The g(theta) <= 0 constraints
# =============================================================================
# Family invariant 2: continuous and FINITE for degenerate inputs. A
# degenerate design returns a large positive g, never a NaN and never an
# exception - the optimiser has to be able to walk out of a bad region,
# and it cannot walk out of a traceback.


def _safe_ratio(num: float, den: float) -> float:
    """num/den, mapped to a large finite positive when it degenerates."""
    try:
        if den == 0.0 or not math.isfinite(den):
            return G_DEGENERATE
        val = float(num) / float(den)
    except (ZeroDivisionError, ValueError, TypeError):
        return G_DEGENERATE
    if math.isnan(val):
        return G_DEGENERATE
    if not math.isfinite(val):
        return G_DEGENERATE if val > 0 else -G_DEGENERATE
    return val


def _g(value: float, limit: float) -> float:
    """Normalised constraint ``value/limit - 1 <= 0``, clamped and finite."""
    g = _safe_ratio(value, limit) - 1.0
    if math.isnan(g):
        return G_DEGENERATE
    return float(min(max(g, -G_DEGENERATE), G_DEGENERATE))


@dataclass(frozen=True)
class CoreDesign:
    """Everything the structural checks read. All SI, all explicit.

    `compliance_strategy` is contract data and not documentation: it is
    the variable that decides whether the same core lasts 45 000 h or
    cracks after a couple of thousand starts.
    """

    # --- plate-fin core geometry
    fin_pitch_s: float = 1.9e-3        # m, the separator plate's SPAN
    t_plate: float = 3.0e-4            # m
    t_fin: float = 1.0e-4              # m
    w_braze: float = 1.0e-4            # m
    plate_coefficient: float = 0.50
    braze_degradation: float = 1.0     # 1.0 = nominal joint, <1 degraded
    # --- loads
    dp_design: float = 3.8e5           # Pa
    mawp: float = 3.8e5                # Pa
    proof_factor: float = 1.3
    s_test_over_design: float = 1.0
    T_test_K: float = 293.15
    # --- thermal state
    T_gas_in_K: float = 923.15
    T_metal_hot_K: float = 923.15
    dt_transient_K: float = DT_PLATE_TRANSIENT_K
    # --- material
    alloy: str = "347"
    product_form: str = "foil"
    material_family: str = "austenitic_300"
    scale_former: str = "Cr2O3"
    t0_wall: float = 1.0e-4            # m, load-bearing foil thickness
    k_p: float | None = None
    safety_factor: float = 1.5
    # --- life
    tau_life_h: float = 45000.0
    n_cycles_design: float = 3000.0
    compliance_strategy: str = "brazed_plate_fin"
    # --- precooler tube bank (optional; zero means "not applicable")
    tube_od: float = 0.0
    tube_wall: float = 0.0
    bundle_velocity: float = 0.0
    tube_f_n: float = 0.0
    tube_mass_per_length: float = 0.0
    damping_log_dec: float = 0.03
    rho_shell: float = 0.0
    bundle_pattern: str = "normal_triangular"


def allowable_stress(design: CoreDesign) -> float:
    """Design allowable at the metal temperature and the target life.

    ``min(yield/SF, sigma_1pct(T, tau_life))``. The creep leg is the
    1 %-strain stress, which is the recuperator's own criterion and is
    also the shape of the classical ASME rule (1 % in 100 000 h [S]).
    Using ``sigma_rupture/SF`` here is forbidden item F2: a safety factor
    of 1.5 does not cover a factor of 12.
    """
    s_y = yield_strength(design.alloy, design.T_metal_hot_K)
    try:
        s_creep = sigma_1pct(design.alloy, design.T_metal_hot_K,
                             design.tau_life_h, design.product_form)
    except (ContractError, ValueError):
        s_creep = math.inf
    return min(s_y / max(design.safety_factor, 1e-9), s_creep)


def pressure_check(design: CoreDesign) -> PressureCheck:
    """Design and proof load cases of the plate-fin core."""
    notes = ["compact core sized OUT OF CODE: ASME VIII div.1 has no rule "
             "for a compact matrix; headers and shell go by UG"]
    s_b = plate_bending_stress(design.dp_design, design.fin_pitch_s,
                               design.t_plate, design.plate_coefficient)
    s_f = fin_membrane_stress(design.dp_design, design.fin_pitch_s,
                              design.t_fin)
    w_eff = design.w_braze * max(design.braze_degradation, 1e-9)
    tau_b = braze_shear_stress(design.dp_design, design.fin_pitch_s, w_eff)
    if design.braze_degradation < 1.0:
        notes.append(f"braze joint degraded to "
                     f"{design.braze_degradation:.2f} of nominal width")
    p_proof = proof_pressure(design.mawp, design.proof_factor,
                             design.s_test_over_design)
    s_b_proof = plate_bending_stress(p_proof, design.fin_pitch_s,
                                     design.t_plate,
                                     design.plate_coefficient)
    s_allow_proof = PROOF_YIELD_FRACTION * yield_strength(design.alloy,
                                                          design.T_test_K)
    return PressureCheck(s_b, s_f, tau_b, allowable_stress(design),
                         s_b_proof, s_allow_proof, p_proof, tuple(notes))


def evaluate_constraints(design: CoreDesign) -> dict:
    """Every ``g <= 0`` this module produces, finite by construction.

    Naming note, and a real collision worth stating: report 05 section 8
    numbers the creep constraint ``g13`` while CONVENTIONS section 9 (Y4)
    numbers the pressure-split diagnostic ``g13``. Two different things
    with the same label. The keys here are therefore SPOKEN names with
    the report-05 number appended, so nothing downstream has to guess.
    """
    g: dict[str, float] = {}
    notes: list[str] = []

    pc = pressure_check(design)
    g["g8_plate_bending"] = _g(pc.sigma_bending, pc.sigma_allow)
    g["g8b_fin_membrane"] = _g(pc.sigma_fin, pc.sigma_allow)
    g["g8c_braze_shear"] = _g(pc.tau_braze, 0.6 * pc.sigma_allow)
    g["g10_proof"] = _g(pc.sigma_bending_proof, pc.sigma_allow_proof)

    # --- material map, both axes, independent
    try:
        t_fam = max_gas_inlet_temperature_K(design.material_family)
        g["g16_gas_inlet_vs_family"] = (
            -1.0 if t_fam == math.inf else _g(design.T_gas_in_K, t_fam))
    except ContractError:
        g["g16_gas_inlet_vs_family"] = G_DEGENERATE
        notes.append("g16: unknown material family")
    try:
        t_ox = scale_former_ceiling_K(design.scale_former)
        g["g17_metal_vs_scale_ceiling"] = _g(design.T_metal_hot_K, t_ox)
    except ContractError:
        g["g17_metal_vs_scale_ceiling"] = G_DEGENERATE
        t_ox = -math.inf
        notes.append("g17: unknown scale former")

    # --- oxidation and creep. Above the ceiling the thinning law refuses
    # (that refusal is the point). At the CONSTRAINT layer the refusal is
    # turned into a large positive g so the optimiser can walk out, while
    # g17 carries the reason. The direct API still raises.
    tau_s = design.tau_life_h * HOUR
    if design.T_metal_hot_K > t_ox:
        g["g18_section_consumed"] = G_DEGENERATE
        g["g13_creep_strain"] = G_DEGENERATE
        notes.append("g18/g13: above the protective-regime ceiling; the "
                     "parabolic law refuses and g17 carries the reason")
    else:
        try:
            t_eff = oxidative_thinning(design.t0_wall, tau_s,
                                       design.T_metal_hot_K,
                                       design.scale_former, design.k_p)
            g["g18_section_consumed"] = _g(T_EFF_FLOOR * design.t0_wall,
                                           t_eff)
        except (PhyHXError, ValueError):
            g["g18_section_consumed"] = G_DEGENERATE
            notes.append("g18: degenerate thinning inputs")
        sigma0 = max(pc.sigma_bending, pc.sigma_fin)
        try:
            life = accumulated_strain(
                design.alloy, design.T_metal_hot_K, sigma0, design.t0_wall,
                design.tau_life_h, scale_former=design.scale_former,
                product_form=design.product_form, k_p=design.k_p)
            g["g13_creep_strain"] = _g(life.strain, EPS_LIMIT)
        except (PhyHXError, ValueError, OverflowError):
            g["g13_creep_strain"] = G_DEGENERATE
            notes.append("g13: degenerate or consumed section")

    # --- thermal fatigue screening
    try:
        tf = thermal_fatigue_screening(
            design.alloy, design.T_metal_hot_K,
            compliance_strategy=design.compliance_strategy,
            dt_transient_K=design.dt_transient_K,
            n_cycles_design=design.n_cycles_design)
        g["g15_transient_yield"] = _g(tf.sigma_thermal, tf.sigma_yield)
    except (PhyHXError, KeyError, ValueError):
        g["g15_transient_yield"] = G_DEGENERATE
        notes.append("g15: degenerate fatigue inputs")

    # --- precooler tube bank, only when there is one
    if design.tube_od > 0.0:
        g["g11_tube_slenderness"] = _g(
            _safe_ratio(design.tube_od, design.tube_wall), 20.0)
        screen = fiv_screening(design.bundle_velocity, design.tube_f_n,
                               design.tube_od,
                               design.tube_mass_per_length,
                               design.damping_log_dec, design.rho_shell,
                               design.bundle_pattern)
        g["g12_fiv_velocity"] = _g(screen.v_ratio, FIV_VELOCITY_BAR)

    for key, val in g.items():
        if not math.isfinite(val):                # belt and braces
            g[key] = G_DEGENERATE
    g["_notes"] = tuple(notes)                    # type: ignore[assignment]
    return g


# =============================================================================
# 11. Worked example
# =============================================================================


def _demo() -> int:
    print("Phy-HX structures - F2")
    print(f"unit door: {_UNITS_SOURCE}")
    print()
    print("-- pressure, report 05 section 6.2 reproduced --")
    for s_mm, t_mm in ((1.9, 0.30), (3.8, 0.30), (3.8, 0.15)):
        sb = plate_bending_stress(3.8e5, s_mm * 1e-3, t_mm * 1e-3, 0.50)
        print(f"   s={s_mm:4.1f} mm  t_plate={t_mm:4.2f} mm  "
              f"sigma_b = {sb / _MPA:6.1f} MPa")
    print()
    print("-- the hard check --")
    rep = run_transplant_detectors({"strain_criterion": "1pct"})
    for m in rep["magnitude"]:
        print(f"   {m['alloy']:6s} {m['T_K'] - 273.15:5.0f} C  "
              f"t_rupture/t_1pct = {m['ratio']:6.2f}  "
              f"{'ok' if m['ok'] else 'FAIL'}")
    o = rep["ordering"]
    print(f"   ordering: {o['checked']} points, "
          f"{o['n_in_band']} in the recuperator band, ratio "
          f"{o['ratio_min']:.3f}-{o['ratio_max']:.3f}, "
          f"{len(o['violations'])} violations")
    print(f"   anchor:   347 foil 732 C / 48.3 MPa -> "
          f"{rep['anchor']['t_1pct_h']:.0f} h to 1 %")
    print()
    print("-- oxidation --")
    print(f"   k_p = {K_P_DEFAULT:.3e} m2/s  [M]  band "
          f"{K_P_BAND[0]:.2e}-{K_P_BAND[1]:.2e}")
    te = oxidative_thinning(1.0e-4, 45000 * HOUR, 923.15, "Cr2O3")
    print(f"   100 um foil after 45 000 h at 650 C: "
          f"t_eff = {te * 1e6:.1f} um ({te / 1.0e-4:.3f} of t0)")
    try:
        oxidative_thinning(1.0e-4, 4000 * HOUR, 1173.15, "Cr2O3")
    except ProtectiveRegimeExceeded as exc:
        print(f"   900 C refused: {str(exc)[:60]}...")
    print()
    print("-- a 347 foil PSR at two metal temperatures --")
    for t_c in (650.0, 750.0):
        d = CoreDesign(T_metal_hot_K=_to_si(t_c, "degC"),
                       T_gas_in_K=_to_si(t_c, "degC"))
        gs = evaluate_constraints(d)
        worst = max((k for k in gs if k != "_notes"),
                    key=lambda k: gs[k])
        print(f"   T_metal={t_c:5.0f} C  g13={gs['g13_creep_strain']:+9.3f}"
              f"  worst={worst} ({gs[worst]:+.3f})")
    print()
    print("-- thermal fatigue --")
    tf = thermal_fatigue_screening("347", 923.15,
                                   compliance_strategy="brazed_plate_fin")
    tp = thermal_fatigue_screening("347", 923.15,
                                   compliance_strategy="primary_surface")
    print(f"   brazed plate-fin : {tf.yield_ratio:.2f} x yield")
    print(f"   primary surface  : {tp.yield_ratio:.2f} x yield")
    return 0


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(_demo())
