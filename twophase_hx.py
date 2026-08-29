"""QUASAR Phy-HX - two-phase heat transfer and pressure drop.

The closures a condenser and an evaporator need, at the level L0 uses
them: local coefficients as functions of quality, which the three-zone
solver in `zones_hx.py` then integrates over the saturated zone by
quadrature.

**Why this is not asked for as j and f.** The interface in
`interfaces_hx.py` requests `(h, dp/dz)` at a local state, and that
decision exists precisely for this module: the Colburn factor and the
Fanning friction factor are not defined during boiling or condensation,
so freezing them into the contract would have forced a rewrite at the
first evaporator.

Three traps, all documented before a line was written, all handled:

**1. Shah takes REDUCED PRESSURE, not Prandtl.** Report 01 records that
at least one widely used implementation writes `Pr^0.38` where `p_r`
belongs. The argument here is named `p_reduced` and the self-test shows
what the substitution would cost, so the confusion cannot be made
silently.

**2. The single-phase base is LITERAL Dittus-Boelter.** Chen, Kandlikar,
Shah and the rest were fitted against `0.023 Re^0.8 Pr^0.4` exactly.
Substituting a "better" single-phase correlation - Gnielinski, say -
changes the base their constants were regressed against and silently
breaks them. Convention section 8 forbids it, and `_dittus_boelter` is
private so nothing can be swapped in from outside.

**3. Scale is not transferable.** A mini-channel correlation used at
conventional scale, or the reverse, is a different correlation. Each
closure declares the diameter range it belongs to.

**On accuracy.** Convention P2: the literature floor for two-phase
pressure drop tested against independent databases is AARE around 30 %,
so a green band tighter than +-25 % would be a fiction. Every
correlation carries its published band and the report prints it.

Usage:
    python twophase_hx.py       # self-test
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from interfaces_hx import ContractError

GRAVITY = 9.80665

#: Hooks, at exactly unity. Only the calibration flywheel moves them
#: (convention K2), and two-phase never enters that flywheel at all
#: (convention F4: `two_phase => hifi_source: experiment`).
HOOK_H_INIT = 1.0
HOOK_F_INIT = 1.0

# --- Dittus-Boelter, the literal base ----------------------------------------

DB_LEAD = 0.023          # [V] the constant every two-phase fit was regressed on
DB_RE_EXP = 0.8          # [V]
DB_PR_EXP_HEATING = 0.4  # [V] 0.3 for cooling, but the two-phase fits used 0.4


def _dittus_boelter(re: float, pr: float) -> float:
    """Nusselt of the literal Dittus-Boelter base. Private on purpose.

    Not exported, not configurable, and not replaceable by a more
    accurate single-phase correlation. Every constant downstream was
    regressed against THIS expression, so improving it here would make
    the two-phase constants wrong by exactly the improvement.
    """
    return DB_LEAD * re ** DB_RE_EXP * pr ** DB_PR_EXP_HEATING


def _blasius_fanning(re: float) -> float:
    """Fanning friction for the all-liquid / all-vapour reference flows."""
    re = max(float(re), 1e-6)
    return 16.0 / re if re < 2000.0 else 0.079 * re ** -0.25


# --- state carried into a two-phase closure ----------------------------------

@dataclass(frozen=True)
class TwoPhaseState:
    """Everything a two-phase correlation needs, supplied explicitly.

    Properties are passed rather than looked up: the property basis is
    case data (convention C6), and a refrigerant module must not become
    a hidden dependency of a correlation.
    """

    quality: float           # [-] vapour quality
    mass_flux: float         # [kg/m2 s] G
    diameter: float          # [m] hydraulic
    rho_l: float
    rho_v: float
    mu_l: float
    mu_v: float
    k_l: float
    cp_l: float
    pr_l: float
    h_fg: float              # [J/kg]
    sigma: float             # [N/m] surface tension
    p_reduced: float         # [-] p / p_crit  -- NOT a Prandtl number
    heat_flux: float = 0.0   # [W/m2] needed by the nucleate branches
    dt_superheat: float = 0.0   # [K] wall minus saturation
    dp_superheat: float = 0.0   # [Pa] p(T_wall) minus p(T_sat)

    def __post_init__(self):
        if not 0.0 <= self.quality <= 1.0:
            raise ContractError(f"quality must lie in [0, 1], "
                                f"got {self.quality!r}")
        if min(self.rho_l, self.rho_v, self.mu_l, self.mu_v,
               self.diameter, self.mass_flux) <= 0.0:
            raise ContractError("densities, viscosities, diameter and mass "
                                "flux must all be positive")
        if not 0.0 < self.p_reduced < 1.0:
            raise ContractError(
                f"p_reduced is a REDUCED PRESSURE in (0, 1), got "
                f"{self.p_reduced!r} - if a Prandtl number was passed here, "
                "that is the Shah trap (see the module docstring)")


@dataclass(frozen=True)
class TwoPhaseResult:
    h_conv: float
    source: str
    in_range: bool = True
    band: float = 0.30       # published accuracy, as a fraction
    hook_h: float = HOOK_H_INIT
    notes: tuple[str, ...] = ()


def _reynolds_liquid_only(st: TwoPhaseState) -> float:
    """All the flow as liquid: the reference every correlation uses."""
    return st.mass_flux * st.diameter / st.mu_l


def _h_liquid_only(st: TwoPhaseState) -> float:
    return _dittus_boelter(_reynolds_liquid_only(st), st.pr_l) \
        * st.k_l / st.diameter


def martinelli_xtt(st: TwoPhaseState) -> float:
    """Lockhart-Martinelli parameter, turbulent-turbulent."""
    x = min(max(st.quality, 1e-9), 1.0 - 1e-9)
    return (((1.0 - x) / x) ** 0.9 * (st.rho_v / st.rho_l) ** 0.5
            * (st.mu_l / st.mu_v) ** 0.1)


# --- condensation ------------------------------------------------------------

SHAH_LEAD = 3.8          # [V]
SHAH_X_EXP = 0.76        # [V]
SHAH_1MX_EXP = 0.04      # [V]
SHAH_PR_EXP = 0.38       # [V] acts on REDUCED PRESSURE
SHAH_BAND = 0.15         # [S] +-15 % against its own database
SHAH_PR_MIN, SHAH_PR_MAX = 0.002, 0.44      # [V] validity in p_reduced


def shah_condensation(st: TwoPhaseState) -> TwoPhaseResult:
    """Shah (1979) condensation inside tubes.

    THE TRAP LIVES HERE. The exponent 0.38 acts on the **reduced
    pressure**, not on a Prandtl number. Both are dimensionless and both
    are often called "Pr" in code, which is how the substitution happens
    silently; the self-test measures what it would cost.
    """
    x = min(max(st.quality, 0.0), 1.0)
    h_lo = _h_liquid_only(st)
    factor = ((1.0 - x) ** 0.8
              + SHAH_LEAD * x ** SHAH_X_EXP * (1.0 - x) ** SHAH_1MX_EXP
              / st.p_reduced ** SHAH_PR_EXP)
    ok = SHAH_PR_MIN <= st.p_reduced <= SHAH_PR_MAX
    notes = () if ok else (
        f"p_reduced={st.p_reduced:.4f} outside Shah's "
        f"{SHAH_PR_MIN}-{SHAH_PR_MAX}",)
    return TwoPhaseResult(h_lo * factor, "Shah 1979 condensation", ok,
                          SHAH_BAND, HOOK_H_INIT,
                          notes + (f"h_LO={h_lo:.1f}", f"factor={factor:.3f}",
                                   "the 0.38 exponent acts on REDUCED "
                                   "PRESSURE, never on Prandtl"))


CAVALLINI_LEAD = 0.05    # [V]
CAVALLINI_RE_EXP = 0.8   # [V]
CAVALLINI_PR_EXP = 1.0 / 3.0   # [V]
CAVALLINI_BAND = 0.20    # [S]


def cavallini_smith_zecchin(st: TwoPhaseState) -> TwoPhaseResult:
    """Cavallini-Smith-Zecchin, via an equivalent Reynolds number."""
    x = min(max(st.quality, 0.0), 1.0)
    re_eq = (st.mass_flux * st.diameter / st.mu_l) * (
        # VAPOUR over LIQUID here, and the opposite way up from
        # Akers' equivalent mass velocity below. This was inverted
        # on the first writing and inflated h about sevenfold -
        # invisible in isolation, caught at once by the
        # cross-correlation check T12. Two correlations of the same
        # lineage disagreeing by an order of magnitude is an
        # algebra error, not a modelling choice.
        (1.0 - x) + x * (st.mu_l / st.mu_v)
        * (st.rho_v / st.rho_l) ** 0.5)
    nu = CAVALLINI_LEAD * re_eq ** CAVALLINI_RE_EXP \
        * st.pr_l ** CAVALLINI_PR_EXP
    return TwoPhaseResult(nu * st.k_l / st.diameter,
                          "Cavallini-Smith-Zecchin", True, CAVALLINI_BAND,
                          HOOK_H_INIT, (f"Re_eq={re_eq:.0f}",))


AKERS_LEAD = 0.026       # [V]
AKERS_BAND = 0.25        # [S]


def akers(st: TwoPhaseState) -> TwoPhaseResult:
    """Akers equivalent-mass-velocity condensation."""
    x = min(max(st.quality, 0.0), 1.0)
    re_eq = (st.mass_flux * st.diameter / st.mu_l) * (
        (1.0 - x) + x * (st.rho_l / st.rho_v) ** 0.5)
    nu = AKERS_LEAD * st.pr_l ** (1.0 / 3.0) * re_eq ** 0.8
    return TwoPhaseResult(nu * st.k_l / st.diameter, "Akers", True,
                          AKERS_BAND, HOOK_H_INIT, (f"Re_eq={re_eq:.0f}",))


# --- flow boiling ------------------------------------------------------------

CHEN_FZ_LEAD = 0.00122       # [V] Forster-Zuber nucleate constant
COLLIER_F_LEAD = 2.35        # [V]
COLLIER_F_OFFSET = 0.213     # [V]
COLLIER_F_EXP = 0.736        # [V]
COLLIER_S_LEAD = 2.56e-6     # [V] Collier's suppression closure
COLLIER_S_RE_EXP = 1.17      # [V]
COLLIER_S_F_EXP = 1.25       # [V]
CHEN_BAND = 0.20             # [S]


def chen_factors(st: TwoPhaseState) -> tuple[float, float]:
    """Chen's enhancement F and suppression S, with Collier's closures."""
    x_tt = martinelli_xtt(st)
    inv = 1.0 / x_tt
    f = 1.0 if inv <= 0.1 else COLLIER_F_LEAD * (
        COLLIER_F_OFFSET + inv) ** COLLIER_F_EXP
    re_l = st.mass_flux * (1.0 - st.quality) * st.diameter / st.mu_l
    re_tp = re_l * f ** COLLIER_S_F_EXP
    s = 1.0 / (1.0 + COLLIER_S_LEAD * re_tp ** COLLIER_S_RE_EXP)
    return f, s


def chen_boiling(st: TwoPhaseState) -> TwoPhaseResult:
    """Chen (1966): a convective term plus a suppressed nucleate term."""
    x = min(max(st.quality, 0.0), 1.0 - 1e-9)
    f, s = chen_factors(st)
    re_l = st.mass_flux * (1.0 - x) * st.diameter / st.mu_l
    h_l = _dittus_boelter(max(re_l, 1e-6), st.pr_l) * st.k_l / st.diameter
    h_nb = (CHEN_FZ_LEAD
            * (st.k_l ** 0.79 * st.cp_l ** 0.45 * st.rho_l ** 0.49)
            / (st.sigma ** 0.5 * st.mu_l ** 0.29
               * st.h_fg ** 0.24 * st.rho_v ** 0.24)
            * max(st.dt_superheat, 0.0) ** 0.24
            * max(st.dp_superheat, 0.0) ** 0.75)
    return TwoPhaseResult(f * h_l + s * h_nb, "Chen 1966 + Collier closures",
                          True, CHEN_BAND, HOOK_H_INIT,
                          (f"F={f:.3f}", f"S={s:.4f}",
                           f"h_conv={f*h_l:.1f}", f"h_nb={s*h_nb:.1f}"))


#: Kandlikar's five constants, convective and nucleate branches. [V]
KANDLIKAR_CONV = (1.1360, -0.9, 667.2, 0.7, 0.3)
KANDLIKAR_NUCL = (0.6683, -0.2, 1058.0, 0.7, 0.3)
KANDLIKAR_BAND = 0.20        # [S]
#: The fluid-dependent multiplier. Report 01 marks the table `[?]`, so
#: it is REQUIRED rather than defaulted: a silent 1.0 would be a fluid
#: assumption wearing the appearance of a constant.
KANDLIKAR_FFL_NOTE = ("F_fl is fluid-dependent and its table is [?] in "
                      "report 01; it is a required argument here")


def kandlikar_boiling(st: TwoPhaseState, f_fl: float,
                      horizontal: bool = True) -> TwoPhaseResult:
    """Kandlikar: the larger of a convective and a nucleate branch."""
    if f_fl <= 0.0:
        raise ContractError(KANDLIKAR_FFL_NOTE)
    x = min(max(st.quality, 1e-9), 1.0 - 1e-9)
    co = ((1.0 - x) / x) ** 0.8 * (st.rho_v / st.rho_l) ** 0.5
    bo = st.heat_flux / (st.mass_flux * st.h_fg) if st.h_fg > 0 else 0.0
    fr_lo = st.mass_flux ** 2 / (st.rho_l ** 2 * GRAVITY * st.diameter)

    re_l = st.mass_flux * (1.0 - x) * st.diameter / st.mu_l
    h_l = _dittus_boelter(max(re_l, 1e-6), st.pr_l) * st.k_l / st.diameter

    branches = []
    for c1, c2, c3, c4, c5 in (KANDLIKAR_CONV, KANDLIKAR_NUCL):
        # C5 applies only to horizontal flow with Fr_LO below 0.04.
        froude = ((25.0 * fr_lo) ** c5
                  if (horizontal and fr_lo < 0.04) else 1.0)
        branches.append(c1 * co ** c2 * froude + c3 * bo ** c4 * f_fl)
    ratio = max(branches)
    return TwoPhaseResult(ratio * h_l, "Kandlikar", True, KANDLIKAR_BAND,
                          HOOK_H_INIT,
                          (f"Co={co:.4f}", f"Bo={bo:.3e}",
                           f"Fr_LO={fr_lo:.4f}", f"ratio={ratio:.3f}",
                           f"branch={'convective' if branches[0] > branches[1] else 'nucleate'}",
                           KANDLIKAR_FFL_NOTE))


# --- pressure drop -----------------------------------------------------------

#: Lockhart-Martinelli C, by the regime of each phase. [V]
LM_C = {("turbulent", "turbulent"): 20.0, ("viscous", "turbulent"): 12.0,
        ("turbulent", "viscous"): 10.0, ("viscous", "viscous"): 5.0}
LM_BAND = 0.35           # [S]

FRIEDEL_LEAD = 3.24      # [V]
FRIEDEL_FR_EXP = 0.0454  # [V]
FRIEDEL_WE_EXP = 0.035   # [V]
FRIEDEL_BAND = 0.40      # [V] report 01 records ~40 %

MSH_BAND = 0.30          # [S]


@dataclass(frozen=True)
class PressureDropResult:
    dpdz: float              # [Pa/m], two-phase frictional
    multiplier: float        # [-] relative to the all-liquid reference
    source: str
    band: float = 0.30
    hook_f: float = HOOK_F_INIT
    notes: tuple[str, ...] = field(default_factory=tuple)


def _dpdz_single(st: TwoPhaseState, phase: str) -> float:
    """All-liquid or all-vapour frictional gradient, the references."""
    rho, mu = ((st.rho_l, st.mu_l) if phase == "liquid"
               else (st.rho_v, st.mu_v))
    re = st.mass_flux * st.diameter / mu
    f = _blasius_fanning(re)
    return 2.0 * f * st.mass_flux ** 2 / (rho * st.diameter)


def lockhart_martinelli(st: TwoPhaseState,
                        regimes: tuple[str, str] = ("turbulent", "turbulent")
                        ) -> PressureDropResult:
    """Two-phase multiplier on the LIQUID-ALONE gradient."""
    if regimes not in LM_C:
        raise ContractError(f"unknown regime pair {regimes!r}")
    c = LM_C[regimes]
    x_tt = martinelli_xtt(st)
    phi_l2 = 1.0 + c / x_tt + 1.0 / x_tt ** 2
    x = min(max(st.quality, 1e-9), 1.0 - 1e-9)
    re_l = st.mass_flux * (1.0 - x) * st.diameter / st.mu_l
    dpdz_l = 2.0 * _blasius_fanning(re_l) * (st.mass_flux * (1 - x)) ** 2 \
        / (st.rho_l * st.diameter)
    return PressureDropResult(phi_l2 * dpdz_l, phi_l2,
                              f"Lockhart-Martinelli C={c:.0f}", LM_BAND,
                              HOOK_F_INIT, (f"X_tt={x_tt:.4f}",))


def friedel(st: TwoPhaseState) -> PressureDropResult:
    """Friedel: a multiplier on the ALL-LIQUID gradient.

    Exact at both ends by construction, which is what makes the
    degeneracy testable: at x = 0 the multiplier is 1, and at x = 1 it
    is exactly the all-vapour to all-liquid gradient ratio.
    """
    x = min(max(st.quality, 0.0), 1.0)
    f_lo = _blasius_fanning(st.mass_flux * st.diameter / st.mu_l)
    f_vo = _blasius_fanning(st.mass_flux * st.diameter / st.mu_v)
    e = (1.0 - x) ** 2 + x ** 2 * (st.rho_l * f_vo) / (st.rho_v * f_lo)
    f_term = x ** 0.78 * (1.0 - x) ** 0.224
    mu_ratio = st.mu_v / st.mu_l
    h_term = ((st.rho_l / st.rho_v) ** 0.91 * mu_ratio ** 0.19
              * max(1.0 - mu_ratio, 1e-12) ** 0.7)
    rho_h = 1.0 / (x / st.rho_v + (1.0 - x) / st.rho_l)
    fr_h = st.mass_flux ** 2 / (GRAVITY * st.diameter * rho_h ** 2)
    we_l = st.mass_flux ** 2 * st.diameter / (st.sigma * rho_h)
    phi_lo2 = e + FRIEDEL_LEAD * f_term * h_term / (
        fr_h ** FRIEDEL_FR_EXP * we_l ** FRIEDEL_WE_EXP)
    return PressureDropResult(phi_lo2 * _dpdz_single(st, "liquid"), phi_lo2,
                              "Friedel", FRIEDEL_BAND, HOOK_F_INIT,
                              (f"E={e:.4f}", f"Fr_H={fr_h:.3e}",
                               f"We_L={we_l:.3e}"))


def muller_steinhagen_heck(st: TwoPhaseState) -> PressureDropResult:
    """Muller-Steinhagen & Heck: an interpolation, exact at both ends.

    `dpdz = [A + 2(B-A)x](1-x)^(1/3) + B x^3`, which returns the
    all-liquid gradient at x = 0 and the all-vapour one at x = 1
    identically. That exactness is the cheapest correctness check
    available for any two-phase pressure-drop implementation.
    """
    x = min(max(st.quality, 0.0), 1.0)
    a = _dpdz_single(st, "liquid")
    b = _dpdz_single(st, "vapour")
    g_msh = a + 2.0 * (b - a) * x
    dpdz = g_msh * (1.0 - x) ** (1.0 / 3.0) + b * x ** 3
    return PressureDropResult(dpdz, dpdz / a if a > 0 else float("nan"),
                              "Muller-Steinhagen-Heck", MSH_BAND,
                              HOOK_F_INIT, (f"A={a:.1f}", f"B={b:.1f}"))


# --- self-test ---------------------------------------------------------------

def _r134a_like(x: float, **kw) -> TwoPhaseState:
    """A representative R134a state at about 40 degC condensing."""
    base = dict(quality=x, mass_flux=300.0, diameter=7.0e-3,
                rho_l=1146.0, rho_v=50.1, mu_l=1.61e-4, mu_v=1.22e-5,
                k_l=0.0755, cp_l=1498.0, pr_l=3.19, h_fg=163e3,
                sigma=6.1e-3, p_reduced=1016.6 / 4059.3)
    base.update(kw)
    return TwoPhaseState(**base)


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    xs = [0.05, 0.2, 0.4, 0.6, 0.8, 0.95]

    # T1 - THE FACT THAT JUSTIFIES CONVENTION P1. The coefficient varies
    # by several fold across the quality, which is exactly why a single
    # zone at a mean quality is indefensible and the three-zone solver
    # integrates instead.
    hs = [shah_condensation(_r134a_like(x)).h_conv for x in xs]
    span = max(hs) / min(hs)
    chk(f"T1 Shah's h varies {span:.1f}x across quality "
        f"({min(hs):.0f} to {max(hs):.0f} W/m2K) [why P1 forbids a mean "
        f"quality]", 3.0 <= span <= 8.0)

    # T1b - and it rises with quality, monotonically, for condensation.
    chk("T1b h rises monotonically with quality",
        all(a < b for a, b in zip(hs, hs[1:])))

    # T2 - THE SHAH TRAP, measured. Passing a Prandtl number where the
    # reduced pressure belongs is dimensionally legal and numerically
    # ruinous; here it is worth a factor of two and a half.
    st = _r134a_like(0.5)
    good = shah_condensation(st).h_conv
    # The exponent is -0.38, so the answer moves as p_reduced^-0.38: a
    # tenfold error in that argument is worth 10^0.38 on the whole
    # enhancement term. The first version of this check happened to pick
    # a substitute within 27 % of the true reduced pressure and measured
    # only -8 %, which made the trap look harmless. It is not - the
    # substitution simply has to be a realistic one to show it.
    wrong = shah_condensation(_r134a_like(0.5, p_reduced=st.p_reduced / 10.0))
    ratio = wrong.h_conv / good
    chk(f"T2 a tenfold error in p_reduced moves h by {100*(ratio-1):+.0f} % "
        f"(exponent -0.38, so 10^0.38 = {10**0.38:.2f} on the enhancement "
        f"term) [the trap report 01 names]", ratio > 1.5)

    # T2b - and a Prandtl number of 3.19 cannot even be passed: a
    # reduced pressure lives in (0, 1), so the type refuses it.
    try:
        _r134a_like(0.5, p_reduced=3.19)
        chk("T2b a p_reduced above 1 is refused as the Shah trap", False)
    except ContractError as exc:
        chk("T2b a p_reduced above 1 is refused as the Shah trap",
            "Shah trap" in str(exc))

    # T3 - x -> 0 recovers the all-liquid coefficient exactly. The
    # degeneracy that proves the enhancement factor is an enhancement.
    st0 = _r134a_like(0.0)
    chk(f"T3 at x = 0 Shah returns the all-liquid coefficient exactly "
        f"({shah_condensation(st0).h_conv:.2f} vs "
        f"{_h_liquid_only(st0):.2f} W/m2K)",
        abs(shah_condensation(st0).h_conv / _h_liquid_only(st0) - 1.0)
        < 1e-12)

    # T4 - MSH is EXACT at both ends: all-liquid at x = 0 and all-vapour
    # at x = 1. The cheapest correctness check any two-phase pressure
    # drop implementation has, and it catches an algebra slip instantly.
    a = _dpdz_single(_r134a_like(0.0), "liquid")
    b = _dpdz_single(_r134a_like(1.0), "vapour")
    d0 = muller_steinhagen_heck(_r134a_like(0.0)).dpdz
    d1 = muller_steinhagen_heck(_r134a_like(1.0)).dpdz
    chk(f"T4 MSH is exact at both ends (x=0: {d0:.2f} vs {a:.2f}; "
        f"x=1: {d1:.2f} vs {b:.2f} Pa/m)",
        abs(d0 / a - 1.0) < 1e-12 and abs(d1 / b - 1.0) < 1e-12)

    # T4b - Friedel too: its multiplier is 1 at x = 0 and the all-vapour
    # to all-liquid gradient ratio at x = 1.
    phi0 = friedel(_r134a_like(0.0)).multiplier
    phi1 = friedel(_r134a_like(1.0)).multiplier
    chk(f"T4b Friedel's multiplier is 1.0 at x=0 and {phi1:.1f} at x=1, "
        f"matching the vapour/liquid gradient ratio {b/a:.1f}",
        abs(phi0 - 1.0) < 1e-12 and abs(phi1 / (b / a) - 1.0) < 1e-9)

    # T5 - the multiplier exceeds one and rises with quality, for every
    # pressure-drop correlation. A multiplier below one would mean two
    # phases rub less than one, which is not a thing.
    ok_mult = True
    for fn in (friedel, muller_steinhagen_heck, lockhart_martinelli):
        vals = [fn(_r134a_like(x)).multiplier for x in xs]
        ok_mult &= all(v >= 1.0 for v in vals)
        ok_mult &= all(p < q for p, q in zip(vals, vals[1:]))
    chk("T5 every two-phase multiplier is >= 1 and rises with quality",
        ok_mult)

    # T6 - the Lockhart-Martinelli C table, all four regimes, and the
    # ordering that gives them meaning: more turbulence, more coupling.
    cs = [lockhart_martinelli(_r134a_like(0.4), r).multiplier
          for r in (("viscous", "viscous"), ("turbulent", "viscous"),
                    ("viscous", "turbulent"), ("turbulent", "turbulent"))]
    chk(f"T6 the LM C table orders 5 < 10 < 12 < 20 in the multiplier "
        f"({cs[0]:.1f} < {cs[1]:.1f} < {cs[2]:.1f} < {cs[3]:.1f})",
        all(p < q for p, q in zip(cs, cs[1:])))

    # T7 - Chen splits into a convective and a nucleate term, and the
    # suppression factor does suppress: S falls as the flow speeds up.
    ss = [chen_factors(_r134a_like(0.3, mass_flux=g))[1]
          for g in (100.0, 300.0, 900.0)]
    fs = [chen_factors(_r134a_like(x))[0] for x in (0.1, 0.5, 0.9)]
    chk(f"T7 Chen's S falls with mass flux ({ss[0]:.3f} -> {ss[-1]:.3f}) "
        f"and F rises with quality ({fs[0]:.2f} -> {fs[-1]:.2f})",
        all(p > q for p, q in zip(ss, ss[1:]))
        and all(p < q for p, q in zip(fs, fs[1:])))

    # T8 - Kandlikar REQUIRES its fluid multiplier. Report 01 marks the
    # F_fl table [?], and a silent default of 1.0 would be a fluid
    # assumption disguised as a constant.
    try:
        kandlikar_boiling(_r134a_like(0.3, heat_flux=5e3), f_fl=0.0)
        chk("T8 Kandlikar refuses to run without F_fl (report 01 marks "
            "its table [?])", False)
    except ContractError:
        chk("T8 Kandlikar refuses to run without F_fl (report 01 marks "
            "its table [?])", True)

    kb = kandlikar_boiling(_r134a_like(0.3, heat_flux=5e3), f_fl=1.63)
    chk(f"T8b Kandlikar returns the larger branch "
        f"(h={kb.h_conv:.0f} W/m2K, {[n for n in kb.notes if 'branch' in n]})",
        kb.h_conv > 0 and any("branch=" in n for n in kb.notes))

    # T9 - every published band is at least as wide as the literature
    # floor allows. Convention P2: a green band tighter than 25 % on
    # two-phase pressure drop would be a fiction.
    dp_bands = [friedel(_r134a_like(0.5)).band,
                muller_steinhagen_heck(_r134a_like(0.5)).band,
                lockhart_martinelli(_r134a_like(0.5)).band]
    chk(f"T9 no pressure-drop band is narrower than 25 % "
        f"({', '.join(f'{100*b:.0f} %' for b in dp_bands)})",
        all(b >= 0.25 for b in dp_bands))

    # T10 - out of Shah's reduced-pressure box, the result is LABELLED
    # and returned, never raised (convention C11).
    far = shah_condensation(_r134a_like(0.5, p_reduced=0.75))
    chk(f"T10 outside Shah's p_reduced box the result is labelled, not "
        f"raised (in_range={far.in_range}, h={far.h_conv:.0f})",
        far.in_range is False and far.h_conv > 0.0
        and any("outside" in n for n in far.notes))

    # T11 - every hook ships at exactly one. Two-phase never enters the
    # calibration flywheel at all (convention F4), so these can only
    # ever be one.
    hooks = [shah_condensation(_r134a_like(0.5)).hook_h,
             chen_boiling(_r134a_like(0.5)).hook_h,
             friedel(_r134a_like(0.5)).hook_f,
             muller_steinhagen_heck(_r134a_like(0.5)).hook_f]
    chk("T11 every hook is exactly 1.0", all(h == 1.0 for h in hooks))

    # T12 - the three condensation correlations agree to within their
    # own bands at mid-quality. Not a validation - they share a lineage
    # - but a disagreement of several fold would mean an algebra error
    # in one of them.
    trio = [shah_condensation(_r134a_like(0.5)).h_conv,
            cavallini_smith_zecchin(_r134a_like(0.5)).h_conv,
            akers(_r134a_like(0.5)).h_conv]
    spread = max(trio) / min(trio)
    chk(f"T12 the three condensation correlations agree within "
        f"{100*(spread-1):.0f} % at x = 0.5 "
        f"({', '.join(f'{v:.0f}' for v in trio)} W/m2K)", spread < 2.0)

    # T13 - a quality outside [0, 1] is a typed contract failure.
    n = 0
    for bad in (-0.01, 1.01):
        try:
            _r134a_like(bad)
        except ContractError:
            n += 1
    chk(f"T13 a quality outside [0, 1] is refused ({n}/2)", n == 2)

    failed = [nm for nm, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\ntwophase_hx.py: {len(checks) - len(failed)} OK / "
          f"{len(checks)} checks")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(selftest())
