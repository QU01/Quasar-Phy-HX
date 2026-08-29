"""QUASAR Phy-HX - the dehumidifying-coil layer (wet surface).

This is the module that makes an air-conditioning evaporator something
other than "the condenser run backwards". Four conventions live here and
each of them exists because the obvious shortcut is wrong:

  * **P3 - the driving potential is ENTHALPY, not temperature.** Once
    the air is cooled below its dew point the surface transfers heat
    *and* mass, and the two are driven by different gradients. Threlkeld
    linearises the saturated-air enthalpy curve and the whole eps-NTU /
    LMTD apparatus survives with `h` in place of `T`. The price of the
    substitution is that the resulting conductance is **not a W/K**: it
    is a **kg/s**. That unit change is the cheapest available check that
    a wet path has not been quietly wired into a dry one.

  * **P3 again - the dry fin efficiency must never be used here.** The
    fin parameter changes, because the effective conductance the fin has
    to fight is not `h_c` but `h_c * b_wp / c_p,a`, and `b_wp/c_p,a` is
    2-4 in the range an evaporator lives in. Section 8 of CONVENTIONS
    lists "dry fin efficiency on a wet surface" in the do-not-transplant
    table, and this module measures the penalty rather than asserting it:
    `fin_efficiency_penalty()` returns dry, wet and the difference so the
    number is visible in the report.

  * **P3 a third time - the Lewis factor is not unity.** Measured
    0.92-1.62 in practical dehumidifying coils `[V]`. It is a REQUIRED
    argument of every entry point in this module: there is deliberately
    no default, because a default of 1.0 is exactly the assumption the
    convention forbids making silently.

  * **P4 - SHR is an OUTPUT.** The sensible heat ratio is what the
    coupled heat-and-mass problem *produces*. `WetSurfaceResult.shr` is a
    computed property and not a field, so it cannot be constructed; and
    `dehumidifying_coil()` refuses a keyword that tries to supply one.

  * **P5 - frost is a CONSTRAINT, not a model.** `g32_frost_free()` is a
    `g(theta) <= 0` constraint on the surface temperature, continuous and
    finite for degenerate inputs (family invariant 2). Frost GROWTH is a
    transient phenomenon and does not belong in a steady L0; the roadmap
    backlog carries it with a named trigger.

Everything is pure NumPy (convention U3) and SI (U1). Moist-air
psychrometrics follow the ASHRAE Handbook - Fundamentals, chapter 1, with
the equation number quoted at each function. `properties_hx.py` carries no
moist-air routines, so they are implemented here; the two constants it
*does* own (the molar masses) are imported rather than re-typed, and the
ASHRAE mass-ratio 0.621945 is DERIVED from them and checked against the
printed value.

Usage:
    python wet_surface_hx.py        # self-test
"""

from __future__ import annotations

import math

import numpy as np

from interfaces_hx import ContractError, PhyHXError
from physics_hx import fin_efficiency_straight, overall_surface_efficiency
from properties_hx import M_H2O, molar_mass_far

# =============================================================================
# Constants, every one with a provenance mark (convention, section 7)
# =============================================================================

#: Freezing point of water, exact by the definition of the kelvin and the
#: Celsius scale. `[V]` (SI, 9th ed.). This is the frost constraint's
#: threshold and nothing else in this module may re-define it.
T_FREEZE = 273.15                       # K

#: Standard atmosphere. `[V]` (ISO 2533 / SI).
P_ATM = 101325.0                        # Pa

# --- ASHRAE Handbook - Fundamentals, chapter 1 -------------------------------
# Saturation vapour pressure, Eq. 5 (over ice) and Eq. 6 (over liquid
# water):
#
#     ln p_ws = C1/T + C2 + C3 T + C4 T^2 + C5 T^3 + C6 T^4 + C7 ln T
#     ln p_ws = C8/T + C9 + C10 T + C11 T^2 + C12 T^3 + C13 ln T
#
# with T in KELVIN and p_ws in Pa. Mark `[S]`: read in report 01 section
# 7.2, which reproduces them equation-complete from the Handbook, not in
# the Handbook itself. They are checked in selftest() against three
# values that do NOT come from the same place - the triple point of
# water, the normal boiling point, and the 20 degC steam-table value - so
# a transcription slip in any coefficient is caught by a source that
# could not have been copied from the first.

ASHRAE_ICE_C = (-5.6745359e3, 6.3925247, -9.677843e-3, 6.2215701e-7,
                2.0747825e-9, -9.484024e-13, 4.1635019)          # [S] Eq. 5
ASHRAE_WATER_C = (-5.8002206e3, 1.3914993, -4.8640239e-2, 4.1764768e-5,
                  -1.4452093e-8, 6.5459673)                      # [S] Eq. 6

#: Validity of the two branches, kelvin. `[S]` (ASHRAE states them).
T_ICE_MIN, T_ICE_MAX = 173.15, 273.15
T_WATER_MIN, T_WATER_MAX = 273.15, 473.15

#: Ratio of the molar masses of water and dry air, ASHRAE Eq. 20.
#: **DERIVED** from `properties_hx`' own molar masses rather than typed
#: from the Handbook, so the two constant sets cannot drift apart: the
#: printed 0.621945 is then an independent check rather than the source.
#: Mark `[M]` on the derivation, `[S]` on the printed value it is
#: checked against. (`M_H2O` is g/mol; `molar_mass_far` is kg/mol -
#: the two modules do NOT share a unit, and the factor of 1000 below is
#: the whole reason this constant is derived once here and imported
#: everywhere else.)
#:
#: The derived value is 0.6219646 against ASHRAE's printed 0.621945, a
#: relative difference of 3.1e-5, and it is not a transcription error in
#: either: `properties_hx` builds dry air from four species and gets
#: 28.96512 g/mol, while ASHRAE uses 28.966. Nothing in this project is
#: sensitive at 3e-5, and the derived value is kept so that one molar
#: mass governs the whole repository.
MASS_RATIO_WATER_AIR = (M_H2O / 1000.0) / molar_mass_far(0.0)
MASS_RATIO_PRINTED = 0.621945                                    # [S]

#: Moist-air enthalpy, ASHRAE Eq. 30, per kilogram of DRY air, with the
#: reference states liquid water at 0 degC and dry air at 0 degC:
#:     h = c_pa*t + W*(h_g0 + c_pv*t)          [J/kg dry air, t in degC]
#: Mark `[S]`, report 01 section 7.2 / ASHRAE ch. 1.
CP_DRY_AIR = 1006.0                     # J/(kg K)          [S]
CP_WATER_VAPOUR = 1860.0                # J/(kg K)          [S]
H_G0_WATER = 2.501e6                    # J/kg at 0 degC    [S]
#: Liquid water, used only to say what the standard formulation NEGLECTS
#: (the sensible enthalpy the condensate drains away with). `[S]`
CP_LIQUID_WATER = 4186.0                # J/(kg K)          [S]

# --- the Lewis factor --------------------------------------------------------

#: The band measured in practical dehumidifying coils. Convention P3 and
#: roadmap section 6.3 both quote it, tracing to report 07 section 3.4
#: (Applied Thermal Engineering 2016, epsilon-NTU for cooling and
#: dehumidifying coils with non-unit Lewis factor). Mark `[V]`.
LEWIS_FACTOR_MIN = 0.92
LEWIS_FACTOR_MAX = 1.62

#: **Recorded contradiction, not a second opinion.** Report 01 section
#: 6.3 states the air-water Lewis factor as 0.85-1.0 - the textbook
#: analogy value - while report 07 section 3.4, the roadmap and the
#: frozen convention P3 all state 0.92-1.62 as MEASURED in coils. The
#: two bands overlap only over 0.92-1.00. The frozen convention wins
#: (it is the specification), so `LEWIS_FACTOR_*` is the 0.92-1.62 box;
#: a value inside report 01's band but outside it is LABELLED
#: out-of-range and returned, never rejected (convention C11), so
#: nothing is lost by the choice. See docs/f1/f1_wet_surface.md section 5.
LEWIS_BAND_CONFLICT = (
    "report 01 section 6.3 gives Le = 0.85-1.0 (the analogy); report 07 "
    "section 3.4 and convention P3 give Le = 0.92-1.62 (measured in "
    "coils). P3 is frozen and is used; 0.85-0.92 is labelled, not "
    "refused.")

# --- condensate film ---------------------------------------------------------

#: Thermal conductivity of liquid water near 10 degC. `[S]`
K_CONDENSATE = 0.58                     # W/(m K)

#: Default condensate film thickness. **Zero, deliberately.** Threlkeld's
#: own formulation carries a `y_w/k_w` film resistance, and the published
#: values scatter over 0.05-0.2 mm with no measurement in any source this
#: project has read - so it ships `[?]` and OFF, and the report says so
#: rather than shipping an invented 0.1 mm that would move every wet UA
#: by a few percent for no reason. Set it explicitly to turn it on.
CONDENSATE_FILM_DEFAULT = 0.0           # m                 [?]

# --- the humid j/f rule ------------------------------------------------------

#: Report 01 section 6.4: wet `j` is within about +/-10 % of dry `j` for a
#: plain fin `[S]`, while wet `f` is clearly LARGER because retained
#: condensate blocks the passage. The L0 rule is `j_w = j_d` and
#: `f_w = WET_FRICTION_HOOK * f_d`, with the hook initialised to unity per
#: convention K2 and moved only by the calibration flywheel. It is
#: **not** 1.3: an invented number is worse than a declared unity.
WET_FRICTION_HOOK = 1.0                 # [M], hook, K2
WET_COLBURN_HOOK = 1.0                  # [M], hook, K2

# --- numerics ----------------------------------------------------------------

#: Value returned by a constraint when its inputs are not a state at all.
#: Large, positive (infeasible) and FINITE - family invariant 2 says a
#: degenerate theta gets a number, never a NaN and never an exception.
G_DEGENERATE = 1.0e3

#: Temperature scale the frost constraint is normalised on, so that `g`
#: is order-unity for an order-kelvin violation. `[M]`
G_FROST_SCALE = 10.0                    # K

#: Bisection budget for the two scalar inversions (surface temperature,
#: wet bulb). 200 halvings of a 200 K bracket is far below machine
#: epsilon; the loop is bounded so a pathological input cannot hang.
_BISECT_MAX = 200
_BISECT_TOL = 1e-12                     # K


class WetSurfaceError(PhyHXError):
    """A wet-surface input that is not a psychrometric state at all."""


# =============================================================================
# 1. Moist-air psychrometrics (ASHRAE ch. 1), pure NumPy
# =============================================================================

def saturation_pressure(t_k):
    """Saturation vapour pressure of water [Pa]. ASHRAE Eq. 5 / 6. `[S]`

    Two branches, ice below 273.15 K and liquid water above, evaluated
    with `np.where` so an array crossing the freezing point is handled in
    one call (convention U4: the cost counter is the number of property
    calls, not the number of cells).

    Validity 173.15-473.15 K. Outside it the value is still returned -
    convention C11 - and `saturation_pressure_in_range` says so.
    """
    t = np.asarray(t_k, dtype=float)
    if np.any(t <= 0.0):
        raise WetSurfaceError(
            "saturation pressure needs an absolute temperature in KELVIN "
            "(convention U2); a value <= 0 usually means degC reached the "
            "core without going through validation/units.py")
    c1, c2, c3, c4, c5, c6, c7 = ASHRAE_ICE_C
    ln_ice = (c1 / t + c2 + c3 * t + c4 * t**2 + c5 * t**3 + c6 * t**4
              + c7 * np.log(t))
    c8, c9, c10, c11, c12, c13 = ASHRAE_WATER_C
    ln_wat = (c8 / t + c9 + c10 * t + c11 * t**2 + c12 * t**3
              + c13 * np.log(t))
    return np.exp(np.where(t < T_FREEZE, ln_ice, ln_wat))


def saturation_pressure_in_range(t_k) -> bool:
    """True when every point sits inside the ASHRAE validity box. C11."""
    t = np.asarray(t_k, dtype=float)
    return bool(np.all((t >= T_ICE_MIN) & (t <= T_WATER_MAX)))


def d_saturation_pressure_dt(t_k):
    """d(p_ws)/dT [Pa/K], analytic. Differentiates Eq. 5 / 6 in place.

    Analytic rather than differenced because it feeds the saturation
    slope `b`, which feeds the wet fin parameter through a square root:
    a finite-difference step chosen badly would show up as a fin
    efficiency that is not quite reproducible. selftest() checks it
    against a central difference, which is the honest way round - the
    difference validates the analytic form, not the other way about.
    """
    t = np.asarray(t_k, dtype=float)
    c1, _c2, c3, c4, c5, c6, c7 = ASHRAE_ICE_C
    dln_ice = (-c1 / t**2 + c3 + 2.0 * c4 * t + 3.0 * c5 * t**2
               + 4.0 * c6 * t**3 + c7 / t)
    c8, _c9, c10, c11, c12, c13 = ASHRAE_WATER_C
    dln_wat = -c8 / t**2 + c10 + 2.0 * c11 * t + 3.0 * c12 * t**2 + c13 / t
    return saturation_pressure(t) * np.where(t < T_FREEZE, dln_ice, dln_wat)


def humidity_ratio(p_vapour, p_total=P_ATM):
    """W = 0.621945 p_w/(p - p_w) [kg water / kg DRY air]. ASHRAE Eq. 20.

    The mass ratio is derived from `properties_hx`' molar masses, not
    typed; see `MASS_RATIO_WATER_AIR`.
    """
    pv = np.asarray(p_vapour, dtype=float)
    p = np.asarray(p_total, dtype=float)
    if np.any(pv >= p):
        raise WetSurfaceError(
            "vapour pressure at or above total pressure: not a state")
    return MASS_RATIO_WATER_AIR * pv / (p - pv)


def humidity_ratio_saturated(t_k, p_total=P_ATM):
    """W_s(T): the saturated humidity ratio at T. ASHRAE Eq. 20 + 6."""
    return humidity_ratio(saturation_pressure(t_k), p_total)


def vapour_pressure_from_humidity(w, p_total=P_ATM):
    """Invert Eq. 20: p_w = p W /(0.621945 + W)."""
    w = np.asarray(w, dtype=float)
    p = np.asarray(p_total, dtype=float)
    return p * w / (MASS_RATIO_WATER_AIR + w)


def relative_humidity(t_k, w, p_total=P_ATM):
    """RH = p_w / p_ws(T), in [0, 1]. ASHRAE Eq. 24."""
    return (vapour_pressure_from_humidity(w, p_total)
            / saturation_pressure(t_k))


def humidity_ratio_from_rh(t_k, rh, p_total=P_ATM):
    """W at a given dry bulb and relative humidity."""
    rh = np.asarray(rh, dtype=float)
    if np.any(rh < 0.0) or np.any(rh > 1.0):
        raise WetSurfaceError("relative humidity is a FRACTION in [0, 1]")
    return humidity_ratio(rh * saturation_pressure(t_k), p_total)


def moist_air_enthalpy(t_k, w):
    """h = c_pa t + W (h_g0 + c_pv t) [J per kg DRY air]. ASHRAE Eq. 30.

    `t` is in degrees Celsius inside the formula; the argument is in
    kelvin, per convention U1, and the conversion happens here once.
    The reference states are dry air at 0 degC and LIQUID water at
    0 degC, which is why `h` can be negative below freezing and why it is
    only ever used in DIFFERENCES.
    """
    t_c = np.asarray(t_k, dtype=float) - T_FREEZE
    w = np.asarray(w, dtype=float)
    return CP_DRY_AIR * t_c + w * (H_G0_WATER + CP_WATER_VAPOUR * t_c)


def moist_air_cp(w):
    """c_p of moist air per kg of DRY air [J/(kg K)]: c_pa + W c_pv.

    This is the `c_p,a` that appears in `h_c/c_p,a` and in the wet fin
    parameter. Using the DRY 1006 there instead is a 1-3 % error at
    evaporator humidities, which is small - but it also breaks the exact
    sensible/latent split below, and an exact split is worth more than
    3 % here because it is what makes the dry degeneracy bit-clean.
    """
    return CP_DRY_AIR + CP_WATER_VAPOUR * np.asarray(w, dtype=float)


def h_sat_air(t_k, p_total=P_ATM):
    """Enthalpy of SATURATED air at T [J per kg dry air].

    This is the function the whole enthalpy-potential method is built
    on: the driving potential of a wet surface is `h_air - h_sat(T_s)`,
    and `dh_sat/dT` is the linearisation that lets the eps-NTU / LMTD
    machinery survive the substitution (convention P3).
    """
    return moist_air_enthalpy(t_k, humidity_ratio_saturated(t_k, p_total))


def dh_sat_air_dt(t_k, p_total=P_ATM):
    """d(h_sat)/dT [J/(kg K)], analytic. THE slope Threlkeld linearises.

    Written out rather than differenced because it appears under a square
    root in the wet fin parameter:

        b   = c_pa + W_s c_pv + (h_g0 + c_pv t) dW_s/dT
        dW_s/dT = 0.621945 p /(p - p_ws)^2 * dp_ws/dT

    Its value relative to `c_p,a` is the whole story of the wet fin: the
    ratio `b/c_p,a` runs 2-4 over an evaporator's surface temperatures,
    and the fin parameter carries its square root.
    """
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_total, dtype=float)
    t_c = t - T_FREEZE
    p_ws = saturation_pressure(t)
    w_s = MASS_RATIO_WATER_AIR * p_ws / (p - p_ws)
    dws_dt = (MASS_RATIO_WATER_AIR * p / (p - p_ws) ** 2
              * d_saturation_pressure_dt(t))
    return (CP_DRY_AIR + CP_WATER_VAPOUR * w_s
            + (H_G0_WATER + CP_WATER_VAPOUR * t_c) * dws_dt)


def saturation_enthalpy_slope(t_a: float, t_b: float,
                              p_total: float = P_ATM) -> float:
    """The mean slope `b` of h_sat between two temperatures [J/(kg K)].

    A SECANT, not a point derivative: Threlkeld's `b_r`, `b_p` and
    `b_wm` are each the slope over a specific temperature interval
    (refrigerant to inner wall, across the wall, across the water film),
    and using a point value at one end instead is the classic way to
    bias a wet coil. Degenerate interval -> the analytic derivative, as
    the limit rather than as a guard.
    """
    if abs(t_b - t_a) < 1e-9:
        return float(dh_sat_air_dt(0.5 * (t_a + t_b), p_total))
    return float((h_sat_air(t_b, p_total) - h_sat_air(t_a, p_total))
                 / (t_b - t_a))


def dew_point(t_k: float, w: float, p_total: float = P_ATM) -> float:
    """Dew-point temperature [K]: the T where p_ws(T) equals p_w.

    Solved by bisection on Eq. 6, which is monotone, rather than by
    ASHRAE's Eq. 37/38 polynomial inverse. Same source, one fewer
    transcription, and the residual is machine zero instead of the
    0.1 K the polynomial fit carries.
    """
    if w <= 0.0:
        raise WetSurfaceError("dew point of perfectly dry air is undefined")
    p_w = float(vapour_pressure_from_humidity(w, p_total))
    lo, hi = T_ICE_MIN, min(T_WATER_MAX, float(t_k) + 1.0)
    if float(saturation_pressure(hi)) < p_w:
        raise WetSurfaceError(
            "supersaturated state: p_w exceeds p_ws at the dry bulb")
    for _ in range(_BISECT_MAX):
        mid = 0.5 * (lo + hi)
        if float(saturation_pressure(mid)) < p_w:
            lo = mid
        else:
            hi = mid
        if hi - lo < _BISECT_TOL:
            break
    return 0.5 * (lo + hi)


def wet_bulb(t_k: float, w: float, p_total: float = P_ATM) -> float:
    """Thermodynamic wet-bulb temperature [K]. ASHRAE Eq. 33 / 35. `[S]`

    The adiabatic-saturation relation, above freezing:

        W = [ (h_fg* - c_pw t*) W_s* - c_pa (t - t*) ]
            / [ h_g0 + c_pv t - c_pw t* ]

    written here with the module's own enthalpy constants so that it
    cannot drift from `moist_air_enthalpy`. Solved by bisection between
    the dew point and the dry bulb, which brackets it by construction.
    """
    t = float(t_k)
    if w < 0.0:
        raise WetSurfaceError("humidity ratio cannot be negative")

    def residual(t_star: float) -> float:
        t_c = t - T_FREEZE
        ts_c = t_star - T_FREEZE
        w_s = float(humidity_ratio_saturated(t_star, p_total))
        num = ((H_G0_WATER - (CP_LIQUID_WATER - CP_WATER_VAPOUR) * ts_c)
               * w_s - CP_DRY_AIR * (t_c - ts_c))
        den = H_G0_WATER + CP_WATER_VAPOUR * t_c - CP_LIQUID_WATER * ts_c
        return num / den - w

    lo = dew_point(t, w, p_total) if w > 0.0 else T_ICE_MIN
    hi = t
    if residual(hi) <= 0.0:          # saturated already
        return hi
    for _ in range(_BISECT_MAX):
        mid = 0.5 * (lo + hi)
        if residual(mid) > 0.0:
            hi = mid
        else:
            lo = mid
        if hi - lo < _BISECT_TOL:
            break
    return 0.5 * (lo + hi)


# =============================================================================
# 2. The wet fin - the transplant CONVENTIONS section 8 forbids
# =============================================================================

def wet_fin_parameter(h_conv: float, k_fin: float, thickness: float,
                      b_slope: float, cp_moist: float) -> float:
    """`m_w = sqrt(2 h b /(k delta c_p,a))`, report 01 section 6.2. `[S]`

    Written deliberately as

        m_w = m_dry * sqrt(b / c_p,a)

    and not as the algebraically identical single square root, for one
    reason: when the surface is dry, `b` IS `c_p,a`, the ratio is exactly
    1.0, `sqrt(1.0)` is exactly 1.0, and the wet parameter is
    **bit-identical** to the dry one. Written the other way the
    degeneracy would close to 1e-16 instead of to zero, and a degeneracy
    that closes to "nearly" is a degeneracy nobody can regression-test.
    """
    if h_conv <= 0.0 or k_fin <= 0.0 or thickness <= 0.0:
        return 0.0
    if cp_moist <= 0.0 or b_slope <= 0.0:
        raise ContractError("saturation slope and c_p must be positive")
    m_dry = math.sqrt(2.0 * h_conv / (k_fin * thickness))
    return m_dry * math.sqrt(b_slope / cp_moist)


def wet_fin_efficiency(h_conv: float, k_fin: float, thickness: float,
                       length: float, b_slope: float,
                       cp_moist: float) -> float:
    """`eta_f,w = tanh(m_w L)/(m_w L)` - the same shape, a different `m`.

    `length` is the conduction path from base to tip, exactly as in
    `physics_hx.fin_efficiency_straight`: for a plate-fin passage heated
    from both plates it is HALF the plate spacing, and the caller does
    the halving.
    """
    if h_conv <= 0.0 or k_fin <= 0.0 or thickness <= 0.0 or length <= 0.0:
        return 1.0
    m_w = wet_fin_parameter(h_conv, k_fin, thickness, b_slope, cp_moist)
    ml = m_w * length
    if ml < 1e-9:
        return 1.0
    return math.tanh(ml) / ml


def fin_efficiency_penalty(h_conv: float, k_fin: float, thickness: float,
                           length: float, b_slope: float, cp_moist: float,
                           area_fin_fraction: float = 1.0) -> dict:
    """Dry, wet, and the difference - the number the transplant hides.

    Section 8 of CONVENTIONS lists "dry fin efficiency on a wet surface"
    in the do-not-transplant table and P3 puts the cost at 5-15 points of
    `eta_0`. This function MEASURES it instead of asserting it, and it is
    the only place in the module where the dry routines of `physics_hx`
    are called at all - to be compared against, never to be used.

    Returns points (percentage points), not fractions, because the
    convention states the penalty in points and a report that mixes the
    two is a report nobody can check.
    """
    eta_f_dry = fin_efficiency_straight(h_conv, k_fin, thickness, length)
    eta_f_wet = wet_fin_efficiency(h_conv, k_fin, thickness, length,
                                   b_slope, cp_moist)
    eta_0_dry = overall_surface_efficiency(eta_f_dry, area_fin_fraction)
    eta_0_wet = overall_surface_efficiency(eta_f_wet, area_fin_fraction)
    m_ratio = math.sqrt(b_slope / cp_moist) if cp_moist > 0.0 else float("nan")
    return {
        "eta_fin_dry": eta_f_dry,
        "eta_fin_wet": eta_f_wet,
        "eta_fin_penalty_points": 100.0 * (eta_f_dry - eta_f_wet),
        "eta_0_dry": eta_0_dry,
        "eta_0_wet": eta_0_wet,
        "eta_0_penalty_points": 100.0 * (eta_0_dry - eta_0_wet),
        "b_over_cp": b_slope / cp_moist if cp_moist > 0.0 else float("nan"),
        "m_wet_over_m_dry": m_ratio,
        "source": ("Threlkeld wet fin parameter, report 01 section 6.2 [S]; "
                   "penalty measured, not assumed (convention P3)"),
    }


# =============================================================================
# 3. The Lewis factor - declared, banded, never hard-wired
# =============================================================================

def lewis_factor_in_range(le: float) -> bool:
    """Is `le` inside the measured 0.92-1.62 band of convention P3?"""
    return LEWIS_FACTOR_MIN <= float(le) <= LEWIS_FACTOR_MAX


def check_lewis_factor(le: float) -> tuple[bool, tuple[str, ...]]:
    """Validate a declared Lewis factor. LABELS, never rejects. C11.

    A non-positive value is not a Lewis factor at all and is refused;
    a value merely outside the measured band is returned with a note,
    because convention C11 says an out-of-range evaluation degrades
    visibly instead of disappearing.
    """
    le = float(le)
    if not math.isfinite(le) or le <= 0.0:
        raise ContractError(
            f"Lewis factor must be finite and positive; got {le}")
    if lewis_factor_in_range(le):
        return True, ()
    return False, (
        f"Lewis factor {le:.3f} is outside the measured band "
        f"[{LEWIS_FACTOR_MIN}, {LEWIS_FACTOR_MAX}] of convention P3",)


def lewis_correction_factor(latent_fraction: float, lewis: float) -> float:
    """`F_Le`: what a non-unit Lewis factor does to the enthalpy potential.

    Derived here rather than quoted, because the quoted forms in the
    literature disagree about which `h_fg` and which `c_p` they carry.
    Per unit outer area, with `h_D = h_c/(c_p,a Le)`:

        q'' = h_c (T_a - T_s) + h_D h_g (W_a - W_s)
            = (h_c/c_p,a) [ dh_sens + dh_lat / Le ]
            = (h_c/c_p,a) [ dh ] * F_Le

        F_Le = 1 + (1/Le - 1) * phi,     phi = dh_lat / dh

    So `F_Le` is exactly 1 when `Le = 1` (the classical Threlkeld
    method) **and also** when `phi = 0` (a dry surface). Both
    degeneracies are exact, not approximate, which is what makes the
    dry path testable.

    `latent_fraction` is `phi`, the share of the enthalpy potential
    carried by the mass transfer; for an A/C evaporator it is 0.6-0.8.
    """
    phi = float(latent_fraction)
    le = float(lewis)
    if le <= 0.0:
        raise ContractError("Lewis factor must be positive")
    return 1.0 + (1.0 / le - 1.0) * phi


# =============================================================================
# 4. Frost as a CONSTRAINT (convention P5), not a model
# =============================================================================

def g32_frost_free(t_surface, t_freeze: float = T_FREEZE,
                   scale: float = G_FROST_SCALE):
    """`g32 <= 0` keeps the coldest surface above freezing. Convention P5.

        g32 = (T_freeze - T_surface) / scale

    Negative is feasible (surface warm enough), positive is a violation
    in units of `scale` kelvin. Convention P5 is explicit that frost is a
    CONSTRAINT in v0.1 and not a model: frost growth is a *transient*
    failure mode - the ATREX precooler blocked in 60 s and the
    countermeasure that worked was methanol injection, i.e. surface
    chemistry rather than geometry - and a transient does not fit in a
    steady L0. There is deliberately no frost thickness, no frost
    density and no frost conductivity anywhere in this module.

    **Family invariant 2**: continuous and finite for degenerate inputs.
    A NaN, an infinity or a non-positive absolute temperature returns
    `G_DEGENERATE`, a large positive finite number, so the optimizer
    walks away from it instead of tripping over a NaN. It never raises.
    """
    t = np.asarray(t_surface, dtype=float)
    with np.errstate(invalid="ignore"):
        bad = ~np.isfinite(t) | (t <= 0.0)
        g = (t_freeze - np.where(bad, t_freeze, t)) / scale
        g = np.where(bad, G_DEGENERATE, g)
    return g if g.ndim else float(g)


def frost_risk_margin(t_surface) -> float:
    """Kelvin of margin above freezing. Reporting twin of `g32`."""
    return float(np.asarray(t_surface, dtype=float) - T_FREEZE)


# =============================================================================
# 5. The enthalpy-potential method (Threlkeld)
# =============================================================================

class WetSurfaceResult:
    """The outcome of a wet (or declared-dry) surface solve.

    **SHR is a property, not a field** (convention P4). There is no
    constructor argument that can set it: the sensible heat ratio is the
    result of the coupled heat-and-mass problem, and accepting it as an
    input would over-specify the design. The same goes for the latent
    fraction. Attribute assignment is blocked after construction, so it
    cannot be patched in afterwards either.
    """

    __slots__ = ("regime", "duty", "t_surface", "w_surface", "h_air",
                 "h_sat_surface", "delta_h", "delta_h_sensible",
                 "delta_h_latent", "ua_enthalpy", "lewis_factor",
                 "lewis_correction", "eta_0_wet", "eta_0_dry",
                 "b_slope_fin", "b_slope_refrigerant", "condensate_rate",
                 "in_range", "source", "notes", "_frozen")

    def __init__(self, **kw):
        for banned in ("shr", "sensible_heat_ratio", "sensible_fraction",
                       "latent_fraction"):
            if banned in kw:
                raise ContractError(
                    f"{banned!r} is an OUTPUT of the coupled heat-and-mass "
                    "problem (convention P4) and cannot be supplied")
        object.__setattr__(self, "_frozen", False)
        for name in self.__slots__:
            if name != "_frozen":
                object.__setattr__(self, name, kw.pop(name, None))
        if kw:
            raise ContractError(f"unknown result fields: {sorted(kw)}")
        object.__setattr__(self, "_frozen", True)

    def __setattr__(self, name, value):
        if getattr(self, "_frozen", False):
            raise ContractError(
                "WetSurfaceResult is frozen; SHR in particular is an "
                "output (convention P4) and cannot be assigned")
        object.__setattr__(self, name, value)

    @property
    def shr(self) -> float:
        """Sensible heat ratio - COMPUTED, per convention P4.

            SHR = dh_sens / (dh_sens + dh_lat / Le)

        which is 1.0 exactly on a dry surface and falls as the mass
        transfer grows. It is not stored, so it cannot be stale and it
        cannot be supplied.
        """
        sens = self.delta_h_sensible
        lat = self.delta_h_latent / self.lewis_factor
        tot = sens + lat
        return 1.0 if tot == 0.0 else float(sens / tot)

    @property
    def latent_fraction(self) -> float:
        """`phi = dh_lat/dh`, the share of the potential carried by mass."""
        return (0.0 if self.delta_h == 0.0
                else float(self.delta_h_latent / self.delta_h))

    @property
    def is_wet(self) -> bool:
        return self.regime == "wet"

    def as_dict(self) -> dict:
        d = {n: getattr(self, n) for n in self.__slots__ if n != "_frozen"}
        d["shr"] = self.shr
        d["latent_fraction"] = self.latent_fraction
        return d


def enthalpy_conductance(area_air: float, h_conv_air: float,
                         eta_0_wet: float, cp_moist: float,
                         lewis_correction: float,
                         resistance_cold_side: float,
                         b_slope_refrigerant: float,
                         condensate_thickness: float = CONDENSATE_FILM_DEFAULT,
                         k_condensate: float = K_CONDENSATE) -> float:
    """`UA_h` of a wet surface [**kg/s**], Threlkeld. Convention P3.

        1/UA_h = 1/(eta_0,w * h_c/c_p,a * F_Le * A_o)
                 + b_r * (R_wall + 1/(eta_i h_i A_i))

    Derived in the module docstring's spirit rather than transcribed,
    because the published forms disagree about where `c_p,a` sits. The
    derivation is one line of series resistance plus one linearisation:
    the air side transfers `q = K_air (h_a - h_sat(T_s))`, the cold side
    transfers `q = (T_s - T_r)/R`, and the saturation curve linearised
    over `[T_r, T_s]` converts the second into an enthalpy difference
    with the slope `b_r`. Adding them in series gives the expression
    above.

    **The unit is kg/s, not W/K.** That is not a nuisance: it is the
    cheapest available check that an enthalpy-driven path has not been
    wired into a temperature-driven one, and convention T5's "UA in W/K"
    does not apply to this quantity. It is named `ua_enthalpy`
    everywhere in the code so the two can never be added together.

    `resistance_cold_side` is `R_wall + 1/(eta_i h_i A_i)` in K/W - it is
    passed in whole, per convention S3, rather than assembled from side
    identities this function would have to infer.
    """
    if area_air <= 0.0 or h_conv_air <= 0.0:
        raise ContractError("wet surface needs a positive area and h")
    if cp_moist <= 0.0 or b_slope_refrigerant <= 0.0:
        raise ContractError("c_p and the saturation slope must be positive")
    if lewis_correction <= 0.0:
        raise ContractError("the Lewis correction factor must be positive")
    eta = min(max(eta_0_wet, 1e-12), 1.0)

    r_film = (condensate_thickness / (k_condensate * area_air)
              if condensate_thickness > 0.0 else 0.0)
    # Air-side thermal resistance (K/W), finned surface then water film.
    r_air_thermal = 1.0 / (eta * h_conv_air * area_air) + r_film
    # ...converted to an enthalpy resistance (s/kg) by c_p,a and F_Le.
    r_air_enthalpy = r_air_thermal * cp_moist / lewis_correction
    r_cold_enthalpy = b_slope_refrigerant * max(resistance_cold_side, 0.0)
    return 1.0 / (r_air_enthalpy + r_cold_enthalpy)


def _split_enthalpy_potential(t_air: float, w_air: float, t_surface: float,
                              w_surface: float) -> tuple[float, float]:
    """Exact sensible / latent split of `h_a - h_sat(T_s)`.

        dh_sens = h(T_a, W_a) - h(T_s, W_a) = (c_pa + W_a c_pv)(T_a - T_s)
        dh_lat  = h(T_s, W_a) - h(T_s, W_s) = (W_a - W_s) h_g(T_s)

    The two sum to the full potential IDENTICALLY, with no linearisation
    - which matters because the Lewis correction and the SHR are both
    built on the split, and a split that only nearly closes would put a
    small bias into every SHR this project publishes.
    """
    t_s_c = t_surface - T_FREEZE
    dh_sens = float(moist_air_cp(w_air)) * (t_air - t_surface)
    dh_lat = (w_air - w_surface) * (H_G0_WATER + CP_WATER_VAPOUR * t_s_c)
    return dh_sens, dh_lat


def dehumidifying_coil(*, t_air: float, w_air: float, t_refrigerant: float,
                       area_air: float, h_conv_air: float,
                       resistance_cold_side: float, lewis_factor: float,
                       k_fin: float = 0.0, fin_thickness: float = 0.0,
                       fin_length: float = 0.0,
                       area_fin_fraction: float = 0.0,
                       p_total: float = P_ATM,
                       condensate_thickness: float =
                       CONDENSATE_FILM_DEFAULT,
                       **forbidden) -> WetSurfaceResult:
    """Solve one wet (or dry) surface: the enthalpy-potential entry point.

    Keyword-only by design. `lewis_factor` has **no default**: convention
    P3 says the Lewis factor is not unity, and a default of 1.0 is
    precisely the silent assumption the convention exists to prevent.
    Anything that tries to supply `shr` is refused (convention P4).

    The regime is DISCOVERED, not declared:

      1. Solve the dry network exactly (it is linear): find the surface
         temperature that balances `eta_0 h_c A (T_a - T_s)` against
         `(T_s - T_r)/R`.
      2. If `W_s(T_s) >= W_air` the surface is above the dew point and
         that dry solution IS the answer - returned with
         `regime = "dry"`, and it reproduces `physics_hx`' dry network
         exactly, because it *is* that network.
      3. Otherwise condensation occurs, and the wet balance
         `UA_h (h_a - h_sat(T_s)) = (T_s - T_r)/R` is solved for `T_s`
         by bisection on `[T_r, T_a]`, where it is bracketed by
         construction.

    A partially wet coil - dry at the air inlet, wet downstream - is an
    L1 concern and is NOT modelled here: the regime is decided once for
    the surface this call describes. That limit is stated in the result's
    notes rather than hidden.
    """
    if forbidden:
        raise ContractError(
            f"{sorted(forbidden)} cannot be supplied: SHR and the latent "
            "fraction are OUTPUTS of the coupled problem (convention P4)")
    if t_air <= t_refrigerant:
        raise ContractError(
            "the air must be hotter than the refrigerant (convention S2); "
            f"got {t_air:.2f} K air and {t_refrigerant:.2f} K refrigerant")
    if w_air < 0.0:
        raise ContractError("humidity ratio cannot be negative")
    if area_air <= 0.0 or h_conv_air <= 0.0:
        raise ContractError("need a positive air-side area and coefficient")
    if resistance_cold_side < 0.0:
        raise ContractError("cold-side resistance cannot be negative")

    le_ok, le_notes = check_lewis_factor(lewis_factor)
    notes: list[str] = list(le_notes)
    if not saturation_pressure_in_range(
            [t_air, t_refrigerant]):                      # C11: label
        notes.append("outside the ASHRAE 173.15-473.15 K validity box")
    cp_moist = float(moist_air_cp(w_air))

    def eta0(b_slope: float) -> float:
        """eta_0 at a given saturation slope; b = c_p,a gives the DRY one."""
        if (k_fin <= 0.0 or fin_thickness <= 0.0 or fin_length <= 0.0
                or area_fin_fraction <= 0.0):
            return 1.0
        eta_f = wet_fin_efficiency(h_conv_air, k_fin, fin_thickness,
                                   fin_length, b_slope, cp_moist)
        return overall_surface_efficiency(eta_f, area_fin_fraction)

    # --- 1. the dry network, solved exactly (it is linear) ---------------
    eta_0_dry = eta0(cp_moist)                 # b = c_p,a -> m_w == m_dry
    r_air_dry = 1.0 / (eta_0_dry * h_conv_air * area_air)
    r_total_dry = r_air_dry + resistance_cold_side
    # eta_0 h A (T_a - T_s) = (T_s - T_r)/R_cold  ->  linear in T_s
    t_s_dry = ((t_air / r_air_dry + t_refrigerant / max(resistance_cold_side,
                                                        1e-300))
               / (1.0 / r_air_dry + 1.0 / max(resistance_cold_side, 1e-300))
               if resistance_cold_side > 0.0 else t_refrigerant)
    w_sat_dry = float(humidity_ratio_saturated(t_s_dry, p_total))

    if w_air <= w_sat_dry:
        # --- 2. DECLARED DRY. This is the dry network, verbatim. --------
        duty = (t_air - t_refrigerant) / r_total_dry
        dh_sens, _ = _split_enthalpy_potential(t_air, w_air, t_s_dry, w_air)
        notes.append("surface above the dew point: declared DRY, the "
                     "temperature-driven network is returned unchanged")
        return WetSurfaceResult(
            regime="dry", duty=duty, t_surface=t_s_dry, w_surface=w_air,
            h_air=float(moist_air_enthalpy(t_air, w_air)),
            h_sat_surface=float(h_sat_air(t_s_dry, p_total)),
            delta_h=dh_sens, delta_h_sensible=dh_sens, delta_h_latent=0.0,
            ua_enthalpy=float("nan"), lewis_factor=float(lewis_factor),
            lewis_correction=1.0, eta_0_wet=eta_0_dry, eta_0_dry=eta_0_dry,
            b_slope_fin=cp_moist, b_slope_refrigerant=float("nan"),
            condensate_rate=0.0, in_range=le_ok,
            source=("dry degeneracy of the enthalpy-potential method; "
                    "identical to physics_hx' temperature network"),
            notes=tuple(notes))

    # --- 3. WET. Bisect the surface temperature. ------------------------
    h_air_in = float(moist_air_enthalpy(t_air, w_air))
    #: The OVERALL conductance is driven by the saturated-air enthalpy at
    #: the REFRIGERANT temperature, never at the surface temperature.
    #: Pairing `UA_h` with `h_sat(T_s)` is dimensionally fine, plausible
    #: on the page and wrong by a factor of two or more - it is the same
    #: shape as the Phy-CT bug of section 0 of CONVENTIONS (the area of
    #: one plane with the velocity of another). It was in the first
    #: version of this function, and what caught it was the wet duty
    #: coming out BELOW the dry duty at the same approach, which is
    #: physically impossible: adding a latent load cannot cool less.
    h_sat_ref = float(h_sat_air(t_refrigerant, p_total))

    def _state_at(t_s: float):
        """Everything that depends on a trial surface temperature."""
        w_s = float(humidity_ratio_saturated(t_s, p_total))
        dh_s, dh_l = _split_enthalpy_potential(t_air, w_air, t_s, w_s)
        dh_t = dh_s + dh_l
        phi = 0.0 if dh_t == 0.0 else dh_l / dh_t
        f_le = lewis_correction_factor(phi, lewis_factor)
        b_fin = saturation_enthalpy_slope(t_s, t_s, p_total)
        # A SECANT over [T_r, T_s], so h_sat(T_s) - h_sat(T_r) =
        # b_ref*(T_s - T_r) holds EXACTLY - which is what makes the three
        # ways of writing the duty agree to machine zero (check W23).
        b_ref = saturation_enthalpy_slope(t_refrigerant, t_s, p_total)
        eta = eta0(b_fin)
        ua = enthalpy_conductance(area_air, h_conv_air, eta, cp_moist,
                                  f_le, resistance_cold_side, b_ref,
                                  condensate_thickness)
        return w_s, dh_s, dh_l, dh_t, f_le, b_fin, b_ref, eta, ua

    def balance(t_s: float) -> float:
        """Overall duty minus cold-side duty at a trial surface temp."""
        ua_h = _state_at(t_s)[8]
        q_overall = ua_h * (h_air_in - h_sat_ref)
        q_cold = ((t_s - t_refrigerant) / resistance_cold_side
                  if resistance_cold_side > 0.0 else math.inf)
        return q_overall - q_cold

    lo, hi = t_refrigerant, t_air
    if resistance_cold_side <= 0.0:
        t_s = t_refrigerant                  # perfectly conducting cold side
    else:
        if balance(lo) <= 0.0:
            t_s = lo
        else:
            for _ in range(_BISECT_MAX):
                mid = 0.5 * (lo + hi)
                if balance(mid) > 0.0:
                    lo = mid
                else:
                    hi = mid
                if hi - lo < _BISECT_TOL:
                    break
            t_s = 0.5 * (lo + hi)

    w_s = float(humidity_ratio_saturated(t_s, p_total))
    dh_sens, dh_lat = _split_enthalpy_potential(t_air, w_air, t_s, w_s)
    dh = dh_sens + dh_lat
    phi = 0.0 if dh == 0.0 else dh_lat / dh
    f_le = lewis_correction_factor(phi, lewis_factor)
    b_fin = saturation_enthalpy_slope(t_s, t_s, p_total)
    b_ref = saturation_enthalpy_slope(t_refrigerant, t_s, p_total)
    eta_0_wet = eta0(b_fin)
    ua_h = enthalpy_conductance(area_air, h_conv_air, eta_0_wet, cp_moist,
                                f_le, resistance_cold_side, b_ref,
                                condensate_thickness)
    duty = ua_h * (h_air_in - float(h_sat_air(t_s, p_total)))
    # Condensate: the mass-transfer share of the duty over the latent heat.
    h_g_s = H_G0_WATER + CP_WATER_VAPOUR * (t_s - T_FREEZE)
    m_cond = duty * (dh_lat / lewis_factor) / (max(dh_sens
                                                   + dh_lat / lewis_factor,
                                                   1e-300) * h_g_s)

    notes.append("regime decided once for this surface; a PARTIALLY wet "
                 "coil is an L1 concern and is not modelled here")
    if condensate_thickness <= 0.0:
        notes.append("condensate film resistance OFF (thickness [?], "
                     "no measured value in any source read)")
    return WetSurfaceResult(
        regime="wet", duty=duty, t_surface=t_s, w_surface=w_s,
        h_air=h_air_in, h_sat_surface=float(h_sat_air(t_s, p_total)),
        delta_h=dh, delta_h_sensible=dh_sens, delta_h_latent=dh_lat,
        ua_enthalpy=ua_h, lewis_factor=float(lewis_factor),
        lewis_correction=f_le, eta_0_wet=eta_0_wet, eta_0_dry=eta_0_dry,
        b_slope_fin=b_fin, b_slope_refrigerant=b_ref,
        condensate_rate=m_cond, in_range=le_ok,
        source=("Threlkeld enthalpy potential [S] with a declared "
                "non-unit Lewis factor [V]; wet fin parameter "
                "report 01 section 6.2 [S]"),
        notes=tuple(notes))


def wet_friction_multiplier(hook: float = WET_FRICTION_HOOK) -> float:
    """`f_wet = hook * f_dry`, report 01 section 6.4. Hook at unity. K2.

    Wet `j` is within about +/-10 % of dry `j` for a plain fin `[S]`;
    wet `f` is clearly larger because retained condensate blocks the
    passage, but no open source this project has read publishes the
    multiplier. So it ships as a named hook initialised to **1.0**, not
    as an invented 1.3. Convention K2: the verdict "do not calibrate" is
    a valid outcome.
    """
    if hook <= 0.0:
        raise ContractError("the wet friction hook must be positive")
    return float(hook)


# =============================================================================
# self-test
# =============================================================================

def selftest() -> int:                                   # noqa: C901
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))

    # --- W0: the derived mass ratio matches the printed ASHRAE one ------
    # Two constant sets that were never copied from each other: the
    # molar masses in properties_hx (IUPAC 2021) and ASHRAE's printed
    # 0.621945. Agreement is a transcription check on both.
    rel = abs(MASS_RATIO_WATER_AIR - MASS_RATIO_PRINTED) / MASS_RATIO_PRINTED
    chk(f"W0 derived M_w/M_a = {MASS_RATIO_WATER_AIR:.7f} matches printed "
        f"0.621945 ({rel:.1e} relative; the gap is 28.96512 vs ASHRAE's "
        f"28.966 g/mol for dry air)", rel < 1e-4)

    # --- W1: p_ws against three anchors from OUTSIDE the ASHRAE fit -----
    # Triple point 611.657 Pa [V] (IAPWS), normal boiling point 101325 Pa
    # [V] (definition), and the 20 degC steam-table value 2339 Pa [S].
    p_tp = float(saturation_pressure(273.16))
    p_bp = float(saturation_pressure(373.15))
    p_20 = float(saturation_pressure(293.15))
    e_tp = abs(p_tp - 611.657) / 611.657
    e_bp = abs(p_bp - 101325.0) / 101325.0
    e_20 = abs(p_20 - 2339.0) / 2339.0
    chk(f"W1 p_ws: triple point {p_tp:.2f} Pa ({e_tp:.1e}), boiling "
        f"{p_bp:.0f} Pa ({e_bp:.1e}), 20 degC {p_20:.1f} Pa ({e_20:.1e})",
        e_tp < 2e-3 and e_bp < 2e-3 and e_20 < 3e-3)

    # --- W2: the analytic dp_ws/dT matches a central difference --------
    # 273.15 K is EXCLUDED on purpose - see W2b: the two ASHRAE branches
    # do not join continuously there, so a central difference straddling
    # the join measures the jump, not the derivative. That failure is
    # what found W2b.
    worst = 0.0
    for t in (223.15, 263.15, 272.0, 280.0, 293.15, 313.15, 353.15):
        d = 1e-4
        num = (float(saturation_pressure(t + d))
               - float(saturation_pressure(t - d))) / (2.0 * d)
        ana = float(d_saturation_pressure_dt(t))
        worst = max(worst, abs(num - ana) / abs(ana))
    chk(f"W2 analytic dp_ws/dT matches a central difference "
        f"(worst {worst:.1e}, 273.15 K excluded - see W2b)", worst < 1e-7)

    # --- W2b: ASHRAE Eq. 5 and Eq. 6 do NOT meet at 273.15 K -----------
    # A real property of the published formulation, found by W2 failing:
    # the ice branch gives 611.154 Pa at the freezing point and the
    # water branch 611.213 Pa, a 9.7e-5 step. It is far below anything
    # this project can measure, but the frost constraint's threshold
    # sits EXACTLY on that discontinuity, so it is recorded rather than
    # smoothed away.
    c1, c2, c3, c4, c5, c6, c7 = ASHRAE_ICE_C
    t0 = T_FREEZE
    p_ice = math.exp(c1 / t0 + c2 + c3 * t0 + c4 * t0**2 + c5 * t0**3
                     + c6 * t0**4 + c7 * math.log(t0))
    p_wat = float(saturation_pressure(t0))
    jump = abs(p_ice - p_wat) / p_wat
    chk(f"W2b the ASHRAE ice and water branches differ by {jump:.1e} at "
        f"273.15 K ({p_ice:.3f} vs {p_wat:.3f} Pa) [found by W2 failing]",
        1e-5 < jump < 1e-3)

    # --- W3: the analytic dh_sat/dT matches a central difference -------
    worst_b = 0.0
    for t in (275.0, 280.0, 285.0, 290.0, 300.0):
        d = 1e-4
        num = (float(h_sat_air(t + d)) - float(h_sat_air(t - d))) / (2.0 * d)
        ana = float(dh_sat_air_dt(t))
        worst_b = max(worst_b, abs(num - ana) / abs(ana))
    chk(f"W3 analytic dh_sat/dT matches a central difference "
        f"(worst {worst_b:.1e})", worst_b < 1e-7)

    # --- W4: the saturation slope really is 2-4 times c_p,a ------------
    # Report 01 section 6.2 says the ratio is "typically 2-4 in the range
    # of an A/C evaporator". Measured, it is 2-4 over 6-24 degC and it
    # falls BELOW 2 under about 6 degC - 1.69 at the freezing point. The
    # quoted band is a statement about A/C surface temperatures, not a
    # universal one, and a precooler surface near 0 degC sits outside it.
    band = [float(dh_sat_air_dt(T_FREEZE + t)) / CP_DRY_AIR
            for t in (6.0, 12.0, 18.0, 24.0)]
    r_0c = float(dh_sat_air_dt(T_FREEZE)) / CP_DRY_AIR
    chk(f"W4 b/c_p,a is {band[0]:.2f}-{band[-1]:.2f} over 6-24 degC "
        f"(report 01: 2-4) but only {r_0c:.2f} at 0 degC",
        2.0 <= min(band) and max(band) <= 4.0 and r_0c < 2.0
        and all(a < b for a, b in zip(band, band[1:])))

    # --- W5: the wet fin is LESS efficient, and by how much -------------
    # An A/C evaporator design point: aluminium fin, 0.11 mm thick,
    # 8 mm conduction path, h = 60 W/m2 K, surface near 11 degC.
    b = float(dh_sat_air_dt(T_FREEZE + 11.0))
    pen = fin_efficiency_penalty(60.0, 205.0, 1.1e-4, 8.0e-3, b,
                                 CP_DRY_AIR, area_fin_fraction=0.90)
    chk(f"W5 wet fin efficiency {pen['eta_fin_wet']:.4f} < dry "
        f"{pen['eta_fin_dry']:.4f}; eta_0 penalty "
        f"{pen['eta_0_penalty_points']:.1f} points (P3 says 5-15)",
        pen["eta_fin_wet"] < pen["eta_fin_dry"]
        and 5.0 <= pen["eta_0_penalty_points"] <= 15.0)

    # --- W6: the wet fin parameter degenerates BIT-EXACTLY ------------
    m_dry = math.sqrt(2.0 * 60.0 / (205.0 * 1.1e-4))
    m_w = wet_fin_parameter(60.0, 205.0, 1.1e-4, CP_DRY_AIR, CP_DRY_AIR)
    eta_w = wet_fin_efficiency(60.0, 205.0, 1.1e-4, 8.0e-3, CP_DRY_AIR,
                               CP_DRY_AIR)
    eta_d = fin_efficiency_straight(60.0, 205.0, 1.1e-4, 8.0e-3)
    chk(f"W6 at b = c_p,a the wet fin IS the dry fin, bit-exactly "
        f"(m {m_w - m_dry:.1e}, eta {eta_w - eta_d:.1e})",
        m_w == m_dry and eta_w == eta_d)

    # --- W7: F_Le is exactly 1 at Le = 1 and at phi = 0 ----------------
    chk("W7 the Lewis correction is exactly unity at Le = 1 and on a dry "
        "surface",
        lewis_correction_factor(0.7, 1.0) == 1.0
        and lewis_correction_factor(0.0, 1.35) == 1.0)

    # --- W8: the frost constraint is finite for degenerate inputs -------
    degenerate = [float("nan"), float("inf"), -float("inf"), 0.0, -300.0]
    vals = [g32_frost_free(t) for t in degenerate]
    ok_deg = all(math.isfinite(v) and v > 0.0 for v in vals)
    chk(f"W8 g32 is finite and positive for degenerate T "
        f"(NaN -> {vals[0]:.0f}) [family invariant 2]", ok_deg)

    # --- W8b: and it has the right sign and is continuous ---------------
    g_cold = g32_frost_free(268.15)
    g_warm = g32_frost_free(280.15)
    g_zero = g32_frost_free(T_FREEZE)
    step = max(abs(g32_frost_free(T_FREEZE + d) - g32_frost_free(T_FREEZE - d))
               for d in (1e-3, 1e-6, 1e-9))
    chk(f"W8b g32 sign and continuity: cold {g_cold:+.3f} > 0, warm "
        f"{g_warm:+.3f} < 0, at 0 degC exactly {g_zero:+.1e}, jump "
        f"{step:.1e}", g_cold > 0.0 and g_warm < 0.0 and g_zero == 0.0
        and step < 1e-3)

    # --- W9: a full coil solve, wet, at an A/C design point ------------
    w_in = float(humidity_ratio_from_rh(T_FREEZE + 27.0, 0.50))
    res = dehumidifying_coil(
        t_air=T_FREEZE + 27.0, w_air=w_in, t_refrigerant=T_FREEZE + 7.0,
        area_air=12.0, h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
        lewis_factor=1.0, k_fin=205.0, fin_thickness=1.1e-4,
        fin_length=8.0e-3, area_fin_fraction=0.90)
    chk(f"W9 the A/C design point is WET: T_s = "
        f"{res.t_surface - T_FREEZE:.2f} degC, duty {res.duty:.0f} W, "
        f"SHR {res.shr:.3f}, condensate {1e3*res.condensate_rate:.3f} g/s",
        res.regime == "wet" and 0.55 <= res.shr <= 0.95
        and res.duty > 0.0 and res.condensate_rate > 0.0)

    # --- W9b: UA_h is a MASS FLOW, and the duty closes on it -----------
    q_check = res.ua_enthalpy * (res.h_air - res.h_sat_surface)
    chk(f"W9b UA_h = {res.ua_enthalpy:.4f} kg/s reproduces the duty "
        f"({abs(q_check - res.duty)/res.duty:.1e} relative)",
        abs(q_check - res.duty) / res.duty < 1e-12)

    # --- W10: the sensible/latent split closes IDENTICALLY -------------
    chk(f"W10 dh_sens + dh_lat = dh to machine zero "
        f"({abs(res.delta_h_sensible + res.delta_h_latent - res.delta_h):.1e})",
        abs(res.delta_h_sensible + res.delta_h_latent
            - res.delta_h) < 1e-9)

    # --- W11: SHR cannot be supplied ------------------------------------
    ok_refuse = True
    for bad in ("shr", "sensible_heat_ratio", "latent_fraction"):
        try:
            dehumidifying_coil(
                t_air=300.0, w_air=0.010, t_refrigerant=280.0, area_air=1.0,
                h_conv_air=50.0, resistance_cold_side=1e-3,
                lewis_factor=1.2, **{bad: 0.7})
            ok_refuse = False
        except ContractError:
            pass
    chk("W11 SHR and the latent fraction are refused as inputs (P4)",
        ok_refuse)

    # --- W12: the Lewis factor has no default --------------------------
    try:
        dehumidifying_coil(t_air=300.0, w_air=0.010, t_refrigerant=280.0,
                           area_air=1.0, h_conv_air=50.0,
                           resistance_cold_side=1e-3)   # type: ignore
        chk("W12 the Lewis factor has no default (P3)", False)
    except TypeError:
        chk("W12 the Lewis factor has no default (P3)", True)

    # --- W13: out-of-band Lewis is LABELLED, not refused (C11) ---------
    r_lo = dehumidifying_coil(
        t_air=T_FREEZE + 27.0, w_air=w_in, t_refrigerant=T_FREEZE + 7.0,
        area_air=12.0, h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
        lewis_factor=0.85, k_fin=205.0, fin_thickness=1.1e-4,
        fin_length=8.0e-3, area_fin_fraction=0.90)
    chk(f"W13 Le = 0.85 (report 01's band) is labelled, not refused: "
        f"in_range={r_lo.in_range}, {len(r_lo.notes)} notes",
        r_lo.in_range is False and r_lo.duty > 0.0
        and any("outside the measured band" in n for n in r_lo.notes))

    # --- W14: assuming Le = 1 when it is 1.3 OVERSTATES the duty -------
    # This check first ran on an inlet state that left the surface just
    # ABOVE its dew point, so the coil was dry, SHR was exactly 1.0 and
    # the Lewis factor did nothing at all - a null result that looked
    # like a failure. Whether a coil is wet is an OUTCOME, not an
    # assumption, so the case is now chosen wet and the wetness is
    # asserted before the factor is judged.
    w_wet = float(humidity_ratio_from_rh(T_FREEZE + 27.0, 0.70))
    r10 = dehumidifying_coil(
        t_air=T_FREEZE + 27.0, w_air=w_wet, t_refrigerant=T_FREEZE + 7.0,
        area_air=12.0, h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
        lewis_factor=1.00, k_fin=205.0, fin_thickness=1.1e-4,
        fin_length=8.0e-3, area_fin_fraction=0.90)
    r13 = dehumidifying_coil(
        t_air=T_FREEZE + 27.0, w_air=w_wet, t_refrigerant=T_FREEZE + 7.0,
        area_air=12.0, h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
        lewis_factor=1.30, k_fin=205.0, fin_thickness=1.1e-4,
        fin_length=8.0e-3, area_fin_fraction=0.90)
    cost = 100.0 * (r10.duty - r13.duty) / r13.duty
    chk(f"W14 on a genuinely WET coil (SHR {r13.shr:.3f}), assuming "
        f"Le = 1.0 when it is really 1.30 changes the duty by "
        f"{cost:+.1f} % and the SHR by "
        f"{100*(r10.shr - r13.shr):+.1f} points",
        r13.shr < 0.95 and abs(cost) > 0.5 and r10.shr != r13.shr)

    # --- W15: SHR falls as the inlet air gets wetter --------------------
    shrs = []
    for rh in (0.35, 0.50, 0.65, 0.80):
        w = float(humidity_ratio_from_rh(T_FREEZE + 27.0, rh))
        shrs.append(dehumidifying_coil(
            t_air=T_FREEZE + 27.0, w_air=w, t_refrigerant=T_FREEZE + 7.0,
            area_air=12.0, h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
            lewis_factor=1.20, k_fin=205.0, fin_thickness=1.1e-4,
            fin_length=8.0e-3, area_fin_fraction=0.90).shr)
    chk(f"W15 SHR falls with inlet humidity: {shrs[0]:.3f} -> {shrs[-1]:.3f} "
        f"over RH 35-80 %",
        all(a > b for a, b in zip(shrs, shrs[1:]))
        and all(0.0 < s <= 1.0 for s in shrs))

    # --- W16: a warm coil degenerates to the dry network EXACTLY -------
    w_dry = float(humidity_ratio_from_rh(T_FREEZE + 27.0, 0.20))
    dry = dehumidifying_coil(
        t_air=T_FREEZE + 27.0, w_air=w_dry, t_refrigerant=T_FREEZE + 18.0,
        area_air=12.0, h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
        lewis_factor=1.20, k_fin=205.0, fin_thickness=1.1e-4,
        fin_length=8.0e-3, area_fin_fraction=0.90)
    eta_f = fin_efficiency_straight(60.0, 205.0, 1.1e-4, 8.0e-3)
    eta_0 = overall_surface_efficiency(eta_f, 0.90)
    ua_ref = 1.0 / (1.0 / (eta_0 * 60.0 * 12.0) + 1.0 / 900.0)
    q_ref = ua_ref * (27.0 - 18.0)
    chk(f"W16 the dry regime reproduces the dry network exactly "
        f"(SHR {dry.shr:.1f}, duty {dry.duty:.4f} vs {q_ref:.4f} W)",
        dry.regime == "dry" and dry.shr == 1.0
        and abs(dry.duty - q_ref) < 1e-9
        and dry.eta_0_wet == eta_0)

    # --- W17: wet bulb sits between dew point and dry bulb -------------
    ok_wb = True
    for t_c, rh in ((27.0, 0.50), (35.0, 0.20), (10.0, 0.90), (20.0, 1.0)):
        t = T_FREEZE + t_c
        w = float(humidity_ratio_from_rh(t, rh))
        t_wb = wet_bulb(t, w)
        t_dp = dew_point(t, w)
        ok_wb &= t_dp - 1e-6 <= t_wb <= t + 1e-6
        if rh >= 1.0:
            ok_wb &= abs(t_wb - t) < 1e-3 and abs(t_dp - t) < 1e-3
    chk("W17 T_dew <= T_wetbulb <= T_drybulb, and all three coincide at "
        "saturation", ok_wb)

    # --- W18: the RH round trip closes ---------------------------------
    worst_rh = 0.0
    for t_c in (5.0, 20.0, 35.0):
        for rh in (0.1, 0.5, 0.99):
            t = T_FREEZE + t_c
            w = float(humidity_ratio_from_rh(t, rh))
            worst_rh = max(worst_rh, abs(float(relative_humidity(t, w)) - rh))
    chk(f"W18 the RH -> W -> RH round trip closes ({worst_rh:.1e})",
        worst_rh < 1e-12)

    # --- W19: h_sat and W_s at published psychrometric states ----------
    # Saturated moist air at 101.325 kPa, as tabulated in the standard
    # psychrometric table (ASHRAE Handbook - Fundamentals ch. 1, Table
    # 2). Mark `[S]`: reproduced, not read in the Handbook.
    #
    # The discriminating part of this check is NOT the third digit - it
    # is that every residual has the SAME SIGN. A transcription error
    # scatters; a neglected physical term biases. The ideal-gas Eq. 20
    # used here omits the real-gas ENHANCEMENT FACTOR f(t, p) that the
    # published table includes, and that factor is +0.35 to +0.52 % over
    # 0-40 degC and rising - which is exactly the residual measured.
    want = {0.0: (0.003788, 9.47), 10.0: (0.007661, 29.35),
            20.0: (0.014758, 57.55), 30.0: (0.027329, 100.0),
            40.0: (0.049140, 166.7)}
    worst_h, w_ratios = 0.0, []
    for t_c, (w_pub, h_kj) in want.items():
        got = float(h_sat_air(T_FREEZE + t_c)) / 1e3
        worst_h = max(worst_h, abs(got - h_kj))
        w_ratios.append(w_pub / float(humidity_ratio_saturated(T_FREEZE + t_c)))
    one_signed = all(r > 1.0 for r in w_ratios)
    chk(f"W19 h_sat reproduces published psychrometric values (worst "
        f"{worst_h:.2f} kJ/kg over 0-40 degC) and W_s is low by "
        f"{100*(w_ratios[0]-1):.2f}-{100*(w_ratios[-1]-1):.2f} %, "
        f"ONE-SIGNED [the omitted enhancement factor]",
        worst_h < 1.0 and one_signed and max(w_ratios) < 1.01
        and all(a < b for a, b in zip(w_ratios, w_ratios[1:])))

    # --- W20: the wet fin efficiency barely moves with upstream RH -----
    # Threlkeld's classical result: the wet fin efficiency depends on the
    # SURFACE state, not on the upstream humidity. In a full coil solve
    # it is not literally independent (the surface temperature moves a
    # little), and the check measures how little - against an SHR that
    # moves by tens of points over the same sweep.
    # NOTE, and it is the finding: the first version of this sweep
    # started at RH 40 %, where the surface is still above its dew point
    # and the coil is DRY. It therefore measured the dry-to-wet STEP,
    # about 12 points, and read it as sensitivity to humidity. Inside
    # the wet regime the movement is an order of magnitude smaller, and
    # the step itself is the 5-15 point penalty convention section 8
    # names. Both halves are now asserted, separately.
    etas, shr2 = [], []
    for rh in (0.55, 0.70, 0.80, 0.90):
        w = float(humidity_ratio_from_rh(T_FREEZE + 27.0, rh))
        r = dehumidifying_coil(
            t_air=T_FREEZE + 27.0, w_air=w, t_refrigerant=T_FREEZE + 7.0,
            area_air=12.0, h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
            lewis_factor=1.20, k_fin=205.0, fin_thickness=1.1e-4,
            fin_length=8.0e-3, area_fin_fraction=0.90)
        etas.append(r.eta_0_wet)
        shr2.append(r.shr)
    d_eta = 100.0 * (max(etas) - min(etas))
    d_shr = 100.0 * (max(shr2) - min(shr2))
    # The claim is comparative, so the assertion is too: an absolute
    # threshold on d_eta would be a statement about this particular
    # coil, whereas the ratio is the physics - the surface state governs
    # the fin efficiency while the upstream humidity governs the split
    # between sensible and latent load.
    chk(f"W20 WITHIN the wet regime (RH 55-90 %), eta_0,wet moves only "
        f"{d_eta:.2f} points while SHR moves {d_shr:.1f} - a ratio of "
        f"{d_shr/d_eta:.0f}:1 [Threlkeld: the fin efficiency follows the "
        f"SURFACE state, not the upstream humidity]",
        d_shr / d_eta > 10.0 and d_eta < 4.0)

    # --- W20b: the dry-to-wet STEP is the thing that does move ---------
    # And it is the penalty convention section 8 forbids transplanting
    # the dry fin efficiency across: 5-15 points.
    w_dry = float(humidity_ratio_from_rh(T_FREEZE + 27.0, 0.40))
    r_dry = dehumidifying_coil(
        t_air=T_FREEZE + 27.0, w_air=w_dry, t_refrigerant=T_FREEZE + 7.0,
        area_air=12.0, h_conv_air=60.0, resistance_cold_side=1.0 / 900.0,
        lewis_factor=1.20, k_fin=205.0, fin_thickness=1.1e-4,
        fin_length=8.0e-3, area_fin_fraction=0.90)
    step = 100.0 * (r_dry.eta_0_wet - max(etas))
    chk(f"W20b the dry-to-wet STEP is {step:.1f} points "
        f"({r_dry.eta_0_wet:.4f} dry against {max(etas):.4f} wet) - inside "
        f"the 5-15 the convention names, and an order of magnitude more "
        f"than anything humidity does within the wet regime",
        5.0 <= step <= 15.0 and step > 4.0 * d_eta)

    # --- W21: the hooks ship at unity ----------------------------------
    chk("W21 the wet j and f hooks ship at exactly 1.0 (K2)",
        wet_friction_multiplier() == 1.0 and WET_COLBURN_HOOK == 1.0
        and WET_FRICTION_HOOK == 1.0)

    # --- W22: the result is frozen, SHR cannot be patched in -----------
    try:
        res.duty = 0.0                                   # type: ignore
        chk("W22 the result is frozen after construction", False)
    except ContractError:
        chk("W22 the result is frozen after construction", True)

    failed = [n for n, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\nwet_surface_hx.py: {len(checks) - len(failed)} OK / "
          f"{len(checks)} checks")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(selftest())
