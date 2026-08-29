"""QUASAR Phy-HX - the correlation library.

Every class here satisfies the `Closure` protocol of `interfaces_hx.py`:
it is handed a `LocalState` and a `SurfaceGeometry` and returns
`(h, dp/dz)`. Nothing here looks up a property - the property basis is
CASE DATA (convention C6) and the caller has already resolved it, which
is why `LocalState` carries rho, mu, k, cp and Pr as values.

Conventions in force, and what each one costs if it is broken
-------------------------------------------------------------

* **C4** - `j` is Colburn and `f` is **Fanning**. Any Darcy quantity in
  this file says `darcy` in its name. The factor of four between the two
  is the most common silent error in the compact-HX literature, so the
  conversion happens in exactly one place (`fanning_from_darcy`).
* **C5** - `Re` is on `D_h` and `G = mdot/A_c` with `A_c` the *minimum*
  free-flow area, **except** for the families that define their own
  length: louvered fins use `Re_Dc` (fin collar diameter, per Wang 1999)
  and tube banks use `Re_max` on the tube diameter. The characteristic
  length is in the variable name, always.
* **C10** - a `j` or an `f` without its five reference descriptors is
  not a number. Every closure publishes `descriptors()`.
* **C11** - an out-of-range evaluation is **labelled and returned**,
  never rejected. No closure in this file raises for a state outside its
  box; `in_range` goes False and `notes` says which bound was crossed.
* **K2** - the learned-correction hooks are initialised to exactly
  unity and are only moved by the calibration flywheel.

What is deliberately NOT here
-----------------------------

**Chang et al. (2000/2006) louvered friction.** F0.1 established that no
reading of the open reproductions survives a continuity test at
`Re_Lp = 150` - the majority reading gives an 18x jump and `f ~ 19`,
which is not a Fanning friction factor. Convention C12 makes **Wang,
Lee, Chang & Lin (1999)** the default louvered closure instead. Shipping
Chang's friction would inject an unbounded 2-60x error into every
radiator and evaporator pressure drop.

Usage:
    python closures_hx.py        # self-test
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from interfaces_hx import ClosureResult, LocalState, SurfaceGeometry

# --- the hooks, and the rule about them --------------------------------------

#: Convention K2. Every closure emits these verbatim. They are module
#: constants rather than literals so that a test can assert, in one
#: place, that nothing has quietly been calibrated - and so that the
#: flywheel has exactly one thing to move when the verdict is "calibrate".
HOOK_H_INIT = 1.0
HOOK_F_INIT = 1.0


# --- shared reductions -------------------------------------------------------


def mass_velocity(state: LocalState, geom: SurfaceGeometry):
    """G = mdot / A_c on the MINIMUM free-flow area (convention C5)."""
    return state.m_dot / geom.area_flow


def reynolds(state: LocalState, geom: SurfaceGeometry, length: float | None
             = None):
    """Re = G L / mu. `length` defaults to the surface's own `d_h`.

    The caller names the length it wants because C5 makes that part of
    the correlation's identity: `Re_Dh`, `Re_Lp`, `Re_Dc` and `Re_max`
    are four different numbers on one geometry.
    """
    ell = geom.d_h if length is None else length
    return mass_velocity(state, geom) * ell / state.mu


def h_from_colburn_j(j, g, cp, prandtl):
    """h = j G c_p Pr^(-2/3). The definition of the Colburn factor.

    Equivalent to the `h = j Re Pr^(1/3) k / L` form the Modelica
    reference implementation uses, and the equivalence is asserted in
    the self-test rather than assumed - it is the one place where a
    stray Pr exponent would hide.
    """
    return j * g * cp * prandtl ** (-2.0 / 3.0)


def dpdz_from_fanning(f, g, rho, d_h):
    """dp/dz = 2 f G^2 / (rho D_h), from dp = f (4L/D_h) G^2/(2 rho).

    Positive is a loss, matching `ClosureResult.dpdz_friction`.
    """
    return 2.0 * f * g * g / (rho * d_h)


def fanning_from_darcy(f_darcy):
    """The factor of four, in exactly one place (convention C4)."""
    return 0.25 * f_darcy


def _smoothstep(x):
    """C1 blend weight on [0, 1]: w(0)=0, w(1)=1, w'(0)=w'(1)=0."""
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)


def _box_check(values: dict[str, tuple[float, float, float]]
               ) -> tuple[bool, tuple[str, ...]]:
    """Honest `in_range`: which named bound was crossed, and by how much.

    `values` maps a name to `(value, lo, hi)`. Returns `(ok, notes)`.
    Nothing is raised - convention C11.
    """
    notes: list[str] = []
    for name, (val, lo, hi) in values.items():
        v = float(np.min(np.asarray(val, dtype=float)))
        w = float(np.max(np.asarray(val, dtype=float)))
        if v < lo:
            notes.append(f"{name}={v:.4g} below {lo:.4g}")
        if w > hi:
            notes.append(f"{name}={w:.4g} above {hi:.4g}")
    return (not notes), tuple(notes)


# =============================================================================
# 1. Manglik & Bergles offset-strip fin - THE ANCHOR SURFACE
# =============================================================================
# R.M. Manglik & A.E. Bergles, "Heat transfer and pressure drop
# correlations for the rectangular offset strip fin compact heat
# exchanger", Experimental Thermal and Fluid Science 10(2):171-180
# (1995).
#
# Provenance [V]: report 01 section 3.4 records the eight constants and
# the two bracket terms; F0.1 section 1.7 upgraded the block to [V] by
# finding the SAME expression in executable open-source code (Modelica
# Standard Library 4.0.0, Dissipation.mo), which also settled the
# notation trap below.
#
# THE NOTATION TRAP, and it is dangerous. Many secondary sources write
# alpha = b/h and gamma = t/b using `b` for the fin SPACING, not the
# channel height. Read `b` as the height and alpha comes out inverted
# and j is wrong by a large factor. The orientation shipped here is
#     alpha = s/h   (clear lateral spacing / clear fin height)
#     delta = t/l   (fin thickness / offset length)
#     gamma = t/s   (fin thickness / clear lateral spacing)
# and the acceptance test report 01 demands - the SIGN of dj/dalpha -
# is asserted in the self-test.

MB_J_LEAD = 0.6522                      # [V]
MB_J_RE = -0.5403                       # [V]  Re_Dh
MB_J_ALPHA = -0.1541                    # [V]  alpha = s/h
MB_J_DELTA = 0.1499                     # [V]  delta = t/l
MB_J_GAMMA = -0.0678                    # [V]  gamma = t/s
MB_J_BRACKET = 5.269e-5                 # [V]
MB_J_BRACKET_RE = 1.340                 # [V]
MB_J_BRACKET_ALPHA = 0.504              # [V]
MB_J_BRACKET_DELTA = 0.456              # [V]
MB_J_BRACKET_GAMMA = -1.055             # [V]
MB_J_BRACKET_POWER = 0.1                # [V]

MB_F_LEAD = 9.6243                      # [V]
MB_F_RE = -0.7422                       # [V]
MB_F_ALPHA = -0.1856                    # [V]
MB_F_DELTA = 0.3053                     # [V]
MB_F_GAMMA = -0.2659                    # [V]
MB_F_BRACKET = 7.669e-8                 # [V]
MB_F_BRACKET_RE = 4.429                 # [V]
MB_F_BRACKET_ALPHA = 0.920              # [V]
MB_F_BRACKET_DELTA = 3.767              # [V]
MB_F_BRACKET_GAMMA = 0.236              # [V]
MB_F_BRACKET_POWER = 0.1                # [V]

#: Validity box as recorded in report 01 section 3.4: Re 120-1e4 `[S]`,
#: alpha 0.13-1.0, delta 0.01-0.14, gamma 0.02-0.20 `[S]`, claimed
#: accuracy +/-20 % `[V]`.
#:
#: **Contradiction to declare (see docs/f1).** `validation/fin_geometry.py`
#: check G4 tests the same box as `delta 0.01-0.32, gamma 0.02-0.10`.
#: Those are not the same numbers, and neither pair matches the other.
#: The box shipped here is report 01's, because report 01 is the F0
#: record of what was read; the difference does not change the verdict
#: for the HX-1 surfaces (delta 0.028-0.032, gamma 0.068 - inside both),
#: but a surface with delta 0.2 would be called in-range by one and
#: extrapolated by the other.
MB_RE_MIN, MB_RE_MAX = 120.0, 1.0e4
#: PRANDTL BOUNDS, added after the first anchor run. `[M]`, with the
#: reason: Manglik & Bergles fitted their correlation on air and water,
#: so the Colburn grouping `j = St * Pr^(2/3)` was calibrated over
#: Pr >~ 0.7 and never below it. The BHXU runs on helium-xenon 83.8,
#: whose Prandtl number is about 0.23 - the low-Pr behaviour is the very
#: reason NASA chose the mixture - and at that value `Pr^(-2/3)` is 2.08
#: times its value for air. Without these bounds the closure reported
#: `in_range=True` while extrapolating hard in the one variable that
#: mattered most, and a two-fold error in h arrived silently labelled as
#: valid. The bounds do not change any number; they change what the
#: model ADMITS about the number.
MB_PR_MIN, MB_PR_MAX = 0.5, 150.0
MB_ALPHA_MIN, MB_ALPHA_MAX = 0.13, 1.0
MB_DELTA_MIN, MB_DELTA_MAX = 0.01, 0.14
MB_GAMMA_MIN, MB_GAMMA_MAX = 0.02, 0.20
MB_DECLARED_ACCURACY = 0.20             # [V] +/-20 % on j and on f

MB_BOX_DISAGREEMENT = (
    "validation/fin_geometry.py G4 uses delta 0.01-0.32 and gamma "
    "0.02-0.10 for the same box that report 01 section 3.4 records as "
    "delta 0.01-0.14 and gamma 0.02-0.20. Both boxes accept the four "
    "HX-1 surfaces, so nothing measured today changes; the two must be "
    "reconciled before a new surface is admitted on the strength of "
    "either.")


def manglik_bergles_groups(geom: SurfaceGeometry) -> tuple[float, float,
                                                           float]:
    """(alpha, delta, gamma) for an offset-strip surface.

    Read straight from `geom.extra` when the caller supplies them - that
    is the path `validation/fin_geometry.py` feeds - and otherwise
    derived from the clear dimensions `s`, `h`, `t`, `l`, which is the
    path a raw geometry takes. Both are offered because a `SurfaceGeometry`
    is allowed to carry either, and silently defaulting to one of them
    would reintroduce the notation trap by the back door.
    """
    ex = geom.extra
    if all(kk in ex for kk in ("alpha", "delta", "gamma")):
        return float(ex["alpha"]), float(ex["delta"]), float(ex["gamma"])
    try:
        s, h, t, ell = (float(ex["s"]), float(ex["h"]),
                        float(ex["t"]), float(ex["l"]))
    except KeyError as exc:                       # pragma: no cover - guard
        raise KeyError(
            "offset-strip closure needs either (alpha, delta, gamma) or "
            "the clear dimensions (s, h, t, l) in SurfaceGeometry.extra; "
            f"missing {exc}") from exc
    return s / h, t / ell, t / s


def manglik_bergles_j(re_dh, alpha, delta, gamma):
    """Colburn j for the rectangular offset-strip fin. C1 in Re by
    construction: one expression covers laminar, transition and
    turbulent, which is exactly what an optimizer needs."""
    re = np.asarray(re_dh, dtype=float)
    base = (MB_J_LEAD * re**MB_J_RE * alpha**MB_J_ALPHA
            * delta**MB_J_DELTA * gamma**MB_J_GAMMA)
    brk = (1.0 + MB_J_BRACKET * re**MB_J_BRACKET_RE
           * alpha**MB_J_BRACKET_ALPHA * delta**MB_J_BRACKET_DELTA
           * gamma**MB_J_BRACKET_GAMMA)
    return base * brk**MB_J_BRACKET_POWER


def manglik_bergles_f(re_dh, alpha, delta, gamma):
    """FANNING friction factor for the rectangular offset-strip fin."""
    re = np.asarray(re_dh, dtype=float)
    base = (MB_F_LEAD * re**MB_F_RE * alpha**MB_F_ALPHA
            * delta**MB_F_DELTA * gamma**MB_F_GAMMA)
    brk = (1.0 + MB_F_BRACKET * re**MB_F_BRACKET_RE
           * alpha**MB_F_BRACKET_ALPHA * delta**MB_F_BRACKET_DELTA
           * gamma**MB_F_BRACKET_GAMMA)
    return base * brk**MB_F_BRACKET_POWER


class OffsetStripFinManglikBergles:
    """The HX-1 recuperator surface. Convention C10 descriptors below."""

    name = "offset_strip_manglik_bergles_1995"
    source = ("Manglik & Bergles (1995), Exp. Therm. Fluid Sci. "
              "10(2):171-180 [V]; constants cross-checked against "
              "Modelica Standard Library 4.0.0 Dissipation.mo")

    @staticmethod
    def descriptors() -> dict:
        return {
            "d_h_definition": "4*s*h*l / (2*(s*l + h*l + t*h) + t*s)",
            "area_flow": "minimum free-flow area, s*h per cell",
            "area_htx": ("fin side walls + plate strips + exposed strip "
                         "edges + fin base"),
            "property_reference": "bulk unless the case declares otherwise",
            "nusselt_type": "module-averaged over one offset length",
        }

    def evaluate(self, state: LocalState,
                 geom: SurfaceGeometry) -> ClosureResult:
        alpha, delta, gamma = manglik_bergles_groups(geom)
        g = mass_velocity(state, geom)
        re = reynolds(state, geom)
        j = manglik_bergles_j(re, alpha, delta, gamma)
        f = manglik_bergles_f(re, alpha, delta, gamma)
        ok, notes = _box_check({
            "Re_Dh": (re, MB_RE_MIN, MB_RE_MAX),
            "Pr": (state.prandtl, MB_PR_MIN, MB_PR_MAX),
            "alpha": (alpha, MB_ALPHA_MIN, MB_ALPHA_MAX),
            "delta": (delta, MB_DELTA_MIN, MB_DELTA_MAX),
            "gamma": (gamma, MB_GAMMA_MIN, MB_GAMMA_MAX)})
        return ClosureResult(
            h_conv=float(h_from_colburn_j(j, g, state.cp, state.prandtl)),
            dpdz_friction=float(dpdz_from_fanning(f, g, state.rho,
                                                  geom.d_h)),
            source=self.source, in_range=ok,
            hook_h=HOOK_H_INIT, hook_f=HOOK_F_INIT,
            notes=notes + (f"Re_Dh={float(re):.1f}", f"j={float(j):.5f}",
                           f"f_fanning={float(f):.5f}",
                           "declared accuracy +/-20 % on j and on f"))


# =============================================================================
# 2. Plain internal flow: laminar / transition / Gnielinski
# =============================================================================
# Laminar fully-developed Nu and f*Re from Shah & London, as tabulated in
# report 01 section 3.1 [S]. Turbulent from Petukhov's friction and
# Gnielinski's Nusselt, report 01 section 3.1 [S]/[V].
#
# THE TRANSITION. Gnielinski's own box starts at Re = 3000 and the
# laminar solution ends at about 2300; between them the two forms differ
# by a factor of two in Nu and there is no published closure. A step
# there is not merely inelegant: convention F1/the family invariant
# requires g(theta) to be C1, and an optimizer that walks across a step
# in h will chatter. So the two are blended with a smoothstep in ln(Re),
# which is C1 by construction and reproduces each branch exactly at its
# own end of the window. **That blend is [M]** - it is our choice, not a
# published correlation - and it is labelled in every result that lands
# inside the window.

#: Shah & London fully-developed laminar values. [S]
LAMINAR_NU_CONST_T = {"circular": 3.657, "square": 2.976,
                      "triangular": 2.47, "parallel_plates": 7.541,
                      "rectangular_ar_0.5": 3.39, "semicircular": 3.34}
LAMINAR_NU_CONST_Q = {"circular": 4.364, "square": 3.608,
                      "triangular": 3.11, "parallel_plates": 8.235,
                      "rectangular_ar_0.5": 4.12, "semicircular": 4.09}
#: f * Re, FANNING (convention C4). Circular is 16, not 64.
LAMINAR_F_RE = {"circular": 16.00, "square": 14.23, "triangular": 13.33,
                "parallel_plates": 24.00, "rectangular_ar_0.5": 15.55,
                "semicircular": 15.77}

PETUKHOV_A, PETUKHOV_B = 0.790, 1.64    # f_darcy = (A ln Re - B)^-2  [S]
GNIELINSKI_OFFSET = 1000.0              # the (Re - 1000) in the numerator
GNIELINSKI_C = 12.7                     # [V]
GNIELINSKI_RE_MIN, GNIELINSKI_RE_MAX = 3000.0, 5.0e6      # [V]
GNIELINSKI_PR_MIN, GNIELINSKI_PR_MAX = 0.5, 2000.0        # [V], constraint g4
GNIELINSKI_ACCURACY = 0.10              # [S] +/-10 %

#: The blend window. Its ends are the two published boundaries: the
#: laminar solution is valid to ~2300 and Gnielinski's box opens at
#: 3000. The window is widened to 4000 so that the blend weight, and
#: therefore dNu/dRe, stays gentle. [M]
TRANSITION_RE_LO, TRANSITION_RE_HI = 2300.0, 4000.0
TRANSITION_NOTE = ("laminar<->turbulent blend is [M]: a smoothstep in "
                   "ln(Re) over 2300-4000, C1 by construction, exact at "
                   "both ends, and NOT a published correlation")


def darcy_petukhov(re):
    """Petukhov's smooth-tube DARCY friction factor. Name says darcy."""
    re = np.asarray(re, dtype=float)
    return (PETUKHOV_A * np.log(re) - PETUKHOV_B) ** -2.0


def nusselt_gnielinski(re, prandtl):
    """Gnielinski (1976). Uses Petukhov's f_darcy internally."""
    re = np.asarray(re, dtype=float)
    pr = np.asarray(prandtl, dtype=float)
    fd8 = darcy_petukhov(re) / 8.0
    return (fd8 * (re - GNIELINSKI_OFFSET) * pr
            / (1.0 + GNIELINSKI_C * np.sqrt(fd8) * (pr ** (2.0 / 3.0) - 1.0)))


def _blend_weight(re):
    """0 below the laminar end, 1 above Gnielinski's opening, C1 between."""
    x = ((np.log(np.asarray(re, dtype=float)) - np.log(TRANSITION_RE_LO))
         / (np.log(TRANSITION_RE_HI) - np.log(TRANSITION_RE_LO)))
    return _smoothstep(x)


def nusselt_internal(re, prandtl, shape: str = "circular",
                     boundary: str = "const_T"):
    """Nu from laminar through transition to turbulent, continuously."""
    table = (LAMINAR_NU_CONST_T if boundary == "const_T"
             else LAMINAR_NU_CONST_Q)
    nu_lam = table[shape]
    nu_turb = nusselt_gnielinski(np.maximum(np.asarray(re, dtype=float),
                                            TRANSITION_RE_LO), prandtl)
    w = _blend_weight(re)
    return (1.0 - w) * nu_lam + w * nu_turb


def fanning_internal(re, shape: str = "circular"):
    """FANNING friction, laminar through transition to turbulent."""
    re = np.asarray(re, dtype=float)
    f_lam = LAMINAR_F_RE[shape] / re
    f_turb = fanning_from_darcy(darcy_petukhov(np.maximum(
        re, TRANSITION_RE_LO)))
    w = _blend_weight(re)
    return (1.0 - w) * f_lam + w * f_turb


@dataclass
class PlainChannelInternalFlow:
    """Single-phase internal flow in a plain duct of a declared shape.

    `shape` selects the laminar constants; `boundary` selects between
    the constant-wall-temperature and constant-heat-flux laminar Nusselt
    numbers, which differ by 19 % for a circular tube and are not
    interchangeable.
    """

    shape: str = "circular"
    boundary: str = "const_T"
    name: str = "plain_internal_gnielinski_petukhov"
    source: str = ("Shah & London laminar [S]; Petukhov f_darcy [S]; "
                   "Gnielinski (1976) Nu [V]; transition blend [M]")

    @staticmethod
    def descriptors() -> dict:
        return {
            "d_h_definition": "4 A_c / P, the local wetted definition",
            "area_flow": "cross-sectional flow area",
            "area_htx": "wetted perimeter times flow length",
            "property_reference": "bulk unless the case declares otherwise",
            "nusselt_type": "fully developed, global",
        }

    def evaluate(self, state: LocalState,
                 geom: SurfaceGeometry) -> ClosureResult:
        g = mass_velocity(state, geom)
        re = reynolds(state, geom)
        nu = nusselt_internal(re, state.prandtl, self.shape, self.boundary)
        f = fanning_internal(re, self.shape)
        h = nu * state.k / geom.d_h
        # in_range is honest about which sub-model is being used: below
        # 2300 the laminar constants apply and Gnielinski's Pr box does
        # not, so the Pr bound is only enforced where it bites.
        limits = {"Re_Dh": (re, 1.0, GNIELINSKI_RE_MAX)}
        if float(np.max(np.asarray(re))) > TRANSITION_RE_LO:
            limits["Pr"] = (state.prandtl, GNIELINSKI_PR_MIN,
                            GNIELINSKI_PR_MAX)
        ok, notes = _box_check(limits)
        w = float(np.max(_blend_weight(re)))
        if 0.0 < w < 1.0:
            notes = notes + (TRANSITION_NOTE,)
        return ClosureResult(
            h_conv=float(h),
            dpdz_friction=float(dpdz_from_fanning(f, g, state.rho,
                                                  geom.d_h)),
            source=self.source, in_range=ok,
            hook_h=HOOK_H_INIT, hook_f=HOOK_F_INIT,
            notes=notes + (f"Re_Dh={float(re):.1f}", f"Nu={float(nu):.3f}",
                           f"blend_weight={w:.3f}",
                           f"shape={self.shape}, boundary={self.boundary}"))


# =============================================================================
# 3. Zukauskas tube bank
# =============================================================================
#     Nu = C Re_max^m Pr^0.36 (Pr/Pr_s)^0.25
# with the C and m table of report 01 section 3.2 [V], and the row
# correction of the same section [V] in structure, [S] in values.
#
# The FRICTION side is the declared gap H4: Zukauskas publishes f and
# the correction factor chi as CHARTS, and no open algebraic form of
# them was found (the `ht` implementation carries them digitised). So
# the friction here is **Jakob (1938)**, an algebraic classic with a
# different pedigree, marked [S] and named in `source` - convention M2,
# because a degradation that is not labelled is a defect of the same
# severity as a wrong number.

#: (Re_lo, Re_hi, C, m, pitch_exponent). `pitch_exponent` is the power
#: of (S_T/S_L) that multiplies C in the two upper staggered bands.
ZUKAUSKAS_ALIGNED = (
    (1.0, 100.0, 0.90, 0.40, 0.0),
    (100.0, 1.0e3, 0.52, 0.50, 0.0),
    (1.0e3, 2.0e5, 0.27, 0.63, 0.0),
    (2.0e5, 2.0e6, 0.033, 0.80, 0.0),
)
ZUKAUSKAS_STAGGERED = (
    (1.0, 500.0, 1.04, 0.40, 0.0),
    (500.0, 1.0e3, 0.71, 0.50, 0.0),
    (1.0e3, 2.0e4, 0.35, 0.60, 0.2),
    (2.0e4, 2.0e6, 0.031, 0.80, 0.2),
)
ZUKAUSKAS_PR_EXPONENT = 0.36            # [V]
ZUKAUSKAS_PRS_EXPONENT = 0.25           # [V]
ZUKAUSKAS_PR_MIN, ZUKAUSKAS_PR_MAX = 0.7, 500.0            # [V]
ZUKAUSKAS_PITCH_MIN, ZUKAUSKAS_PITCH_MAX = 1.0, 4.0        # [V]
#: Constraint g6 of report 01: below three rows the row correction is
#: not reliable.
ZUKAUSKAS_ROWS_MIN = 3                                     # [M]

#: Row-count correction C2, for Re_max >= 1000. Tabulated, and 1.0 from
#: about 20 rows on. [S]
_ROW_N = np.array([1, 2, 3, 4, 5, 7, 10, 13, 16, 20], dtype=float)
_ROW_C2_ALIGNED = np.array([0.70, 0.80, 0.86, 0.90, 0.92, 0.95, 0.97,
                            0.98, 0.99, 1.00])
_ROW_C2_STAGGERED = np.array([0.64, 0.76, 0.84, 0.89, 0.92, 0.95, 0.97,
                              0.98, 0.99, 1.00])

ZUKAUSKAS_FRICTION_NOTE = (
    "friction is JAKOB (1938) [S], not Zukauskas: Zukauskas publishes f "
    "and chi as charts and no open algebraic form was found (F0.1 gap "
    "H4). The two are different correlations and the substitution is "
    "declared here, per convention M2.")

#: Micro-scale caveat from F0.1 section 3.2: against sub-2 mm tube
#: bundles Zukauskas under-predicts Nu by 17-32 %, and at M ~ 0.2 the
#: incompressible form is 30-60 % out. Both are declared, not modelled.
ZUKAUSKAS_SCALE_NOTE = (
    "Zukauskas is calibrated on tubes >= 9 mm: +16.8 % to +32.1 % in Nu "
    "against sub-2 mm bundles, and 30-60 % at M ~ 0.2 (F0.1 3.2)")


def zukauskas_row_correction(n_rows, arrangement: str = "staggered"):
    """C2(N). Linear in N between the tabulated points, 1.0 above 20."""
    tab = (_ROW_C2_STAGGERED if arrangement == "staggered"
           else _ROW_C2_ALIGNED)
    return float(np.interp(float(n_rows), _ROW_N, tab, left=tab[0],
                           right=1.0))


def zukauskas_c_m(re_max, s_t, s_l, arrangement: str = "staggered"):
    """The (C, m) pair for one Re band, with the staggered pitch factor."""
    bands = (ZUKAUSKAS_STAGGERED if arrangement == "staggered"
             else ZUKAUSKAS_ALIGNED)
    re = float(np.max(np.asarray(re_max, dtype=float)))
    for lo, hi, c, m, pexp in bands:
        if lo <= re < hi:
            break
    else:                                # outside the table: hold the end
        lo, hi, c, m, pexp = bands[0] if re < bands[0][0] else bands[-1]
    if pexp:
        c = c * (s_t / s_l) ** pexp
    return c, m


def nusselt_zukauskas(re_max, prandtl, s_t, s_l, n_rows,
                      arrangement: str = "staggered",
                      prandtl_wall=None):
    """Nu = C Re_max^m Pr^0.36 (Pr/Pr_s)^0.25 * C2(N).

    `prandtl_wall` is optional. When it is not supplied the wall
    correction degrades to 1.0 - and the caller is told so, because a
    silent (Pr/Pr_s)^0.25 of unity is a 5-15 % error on a liquid.
    """
    c, m = zukauskas_c_m(re_max, s_t, s_l, arrangement)
    pr = np.asarray(prandtl, dtype=float)
    wall = 1.0 if prandtl_wall is None else (pr / prandtl_wall) \
        ** ZUKAUSKAS_PRS_EXPONENT
    return (c * np.asarray(re_max, dtype=float) ** m
            * pr ** ZUKAUSKAS_PR_EXPONENT * wall
            * zukauskas_row_correction(n_rows, arrangement))


def euler_per_row_jakob(re_max, s_t_over_d, s_l_over_d,
                        arrangement: str = "staggered"):
    """Jakob (1938) friction factor for a tube bank. [S]

    **This is not a Fanning factor.** It is defined by
    `dp = N_rows * f * rho V_max^2 / 2`, i.e. an Euler number per row,
    which is why the function is named for that and not for `f`.
    Convention C4 is about not confusing two definitions that differ by
    a factor of four; this one differs by a factor of `4L/D_h`.
    """
    re = np.asarray(re_max, dtype=float)
    if arrangement == "staggered":
        return (0.25 + 0.1175 / (s_t_over_d - 1.0) ** 1.08) * re ** -0.16
    b = s_l_over_d
    return (0.044 + 0.08 * b
            / (s_t_over_d - 1.0) ** (0.43 + 1.13 / b)) * re ** -0.15


@dataclass
class ZukauskasTubeBank:
    """Cross-flow over a bank of tubes. `Re_max` on the tube diameter.

    Reads from `SurfaceGeometry.extra`: `d_o` (tube outer diameter),
    `s_t` (transverse pitch), `s_l` (longitudinal pitch), `n_rows`, and
    optionally `arrangement` ("staggered" or "aligned") and
    `prandtl_wall`.
    """

    arrangement: str = "staggered"
    name: str = "tube_bank_zukauskas"
    source: str = ("Zukauskas Nu with the C-m table [V]; row correction "
                   "[S]; friction by Jakob (1938) [S] because "
                   "Zukauskas' f is chart-only (gap H4)")

    @staticmethod
    def descriptors() -> dict:
        return {
            "d_h_definition": "tube outer diameter d_o (the Re length)",
            "area_flow": "minimum free-flow area between tubes, gives V_max",
            "area_htx": "bare tube outer surface",
            "property_reference": ("bulk, with a wall Prandtl in the "
                                   "(Pr/Pr_s)^0.25 factor"),
            "nusselt_type": "bank-averaged",
        }

    def evaluate(self, state: LocalState,
                 geom: SurfaceGeometry) -> ClosureResult:
        ex = geom.extra
        d_o = float(ex["d_o"])
        s_t, s_l = float(ex["s_t"]), float(ex["s_l"])
        n_rows = float(ex.get("n_rows", 1))
        arrangement = str(ex.get("arrangement", self.arrangement))
        pr_wall = ex.get("prandtl_wall")
        g = mass_velocity(state, geom)              # already G_max: A_c is min
        re_max = g * d_o / state.mu
        nu = nusselt_zukauskas(re_max, state.prandtl, s_t, s_l, n_rows,
                               arrangement, pr_wall)
        h = nu * state.k / d_o
        eu = euler_per_row_jakob(re_max, s_t / d_o, s_l / d_o, arrangement)
        depth = geom.length_flow if geom.length_flow > 0.0 else n_rows * s_l
        dpdz = n_rows * eu * g * g / (2.0 * state.rho) / depth
        ok, notes = _box_check({
            "Re_max": (re_max, 1.0, 2.0e6),
            "Pr": (state.prandtl, ZUKAUSKAS_PR_MIN, ZUKAUSKAS_PR_MAX),
            "S_T/D": (s_t / d_o, ZUKAUSKAS_PITCH_MIN, ZUKAUSKAS_PITCH_MAX),
            "S_L/D": (s_l / d_o, ZUKAUSKAS_PITCH_MIN, ZUKAUSKAS_PITCH_MAX),
            "n_rows": (n_rows, ZUKAUSKAS_ROWS_MIN, 1.0e6)})
        notes = notes + (ZUKAUSKAS_FRICTION_NOTE,)
        if pr_wall is None:
            notes = notes + ("(Pr/Pr_s)^0.25 degraded to 1.0: no wall "
                             "Prandtl supplied",)
        if d_o < 2.0e-3:
            notes = notes + (ZUKAUSKAS_SCALE_NOTE,)
        c2 = zukauskas_row_correction(n_rows, arrangement)
        return ClosureResult(
            h_conv=float(h), dpdz_friction=float(dpdz),
            source=self.source, in_range=ok,
            hook_h=HOOK_H_INIT, hook_f=HOOK_F_INIT,
            notes=notes + (f"Re_max={float(re_max):.1f}",
                           f"Nu={float(nu):.2f}",
                           f"C2(N={n_rows:.0f})={c2:.3f}"))


# =============================================================================
# 4. Wang, Lee, Chang & Lin (1999) round-tube louvered fin
# =============================================================================
# Convention C12: this is the DEFAULT louvered closure, not Chang &
# Wang. F0.1 section 1.4 recovered it complete - j confirmed by two
# independent sources one of which is executable [V], f from one source
# [S] - and it is the correlation that actually owns the 95.5 % / 90.8 %
# accuracy figure that report 01 had attributed to Chang & Wang.
#
# The Reynolds number is Re_Dc, on the FIN COLLAR diameter.

WANG99_J_LEAD_LOW = 14.3117             # [V]
WANG99_J_LEAD_HIGH = 1.1373             # [V]
WANG99_J1 = (-0.991, -0.1055, 3.1)      # [V]
WANG99_J2 = (-0.7344, 2.1059, 0.55, -3.2)         # [V]
WANG99_J3 = (0.08485, -4.4, -0.68)      # [V]
WANG99_J4 = -0.1741                     # [V]
WANG99_PLPT_LOW = -1.724                # [V]
WANG99_J5 = (-0.6027, 0.02593, 0.52, -0.5)        # [V]
WANG99_J6 = (-0.4776, 0.40774, 0.7, -4.4)         # [V]
WANG99_J7 = (-0.58655, 2.3, -1.6, -0.65)          # [V]
WANG99_J8 = (0.0814, -3.0)              # [V]
WANG99_N_EXP_HIGH = 0.3545              # [V]

WANG99_F_LEAD = 0.06393                 # [S]
WANG99_F5 = (0.1395, -0.0101, 0.58, -2.0, 1.9)    # [S]
WANG99_F6 = -6.4367                     # [S]
WANG99_F7 = 0.07191                     # [S]
WANG99_F8 = (-2.0585, 1.67)             # [S]
WANG99_F9 = 0.1036                      # [S]
WANG99_F_LOGRE_EXP = -1.093             # [S]

#: The C1 blend window between the two j branches. Modelica smooths over
#: the same 900-1100; the explicit smoothstep below is [M] but it
#: reproduces both branches exactly at the endpoints.
WANG99_BLEND_LO, WANG99_BLEND_HI = 900.0, 1100.0

#: Validity box (F0.1 section 1.4, from the Georgia Tech thesis Table 2.7).
WANG99_ROWS = (1, 6)                    # [V]
WANG99_DC = (6.93e-3, 10.42e-3)         # [V] tube OD, m
WANG99_FP = (1.21e-3, 2.49e-3)          # [V] fin pitch, m
WANG99_PT = (17.7e-3, 25.4e-3)          # [V]
WANG99_PL = (12.7e-3, 22.0e-3)          # [V]
WANG99_LH = (0.9e-3, 1.4e-3)            # [V] louver height
WANG99_LP = (1.7e-3, 3.75e-3)           # [V] major louver pitch
WANG99_RE_MIN, WANG99_RE_MAX = 300.0, 2.0e4       # [S]

WANG99_ROUND_TUBE_CAVEAT = (
    "ROUND-tube louvered fin-and-tube. It is NOT the flat-tube "
    "microchannel geometry, whose j is Chang & Wang 1997 and whose f "
    "does not exist in a trustworthy form. A flat-tube core's dp must "
    "never be presented with this f (F0.1 1.4).")
WANG99_KNOWN_BIAS = (
    "known bias [V]: against an independent 49-coil dataset this j "
    "over-predicts and this f under-predicts; the refit needed was "
    "-14 % on j and +42 % on f. Those refits are NOT adopted - they are "
    "the expected sign and size of the F1.3 correction hook.")


def _wang99_extra(geom: SurfaceGeometry) -> dict:
    ex = geom.extra
    need = ("d_c", "f_p", "p_t", "p_l", "l_h", "l_p", "n_rows")
    missing = [kk for kk in need if kk not in ex]
    if missing:                                  # pragma: no cover - guard
        raise KeyError(f"Wang 1999 louvered closure needs {missing} in "
                       f"SurfaceGeometry.extra")
    return {kk: float(ex[kk]) for kk in need}


def wang_1999_j(re_dc, d_c, f_p, p_t, p_l, l_h, l_p, n_rows, d_h):
    """Colburn j, both branches, C1-blended over 900 <= Re_Dc <= 1100."""
    re = np.asarray(re_dc, dtype=float)
    log_re = np.log(re)
    a, b, c = WANG99_J1
    j1 = a + b * (p_l / p_t) ** c * np.log(l_h / l_p)
    a, b, c, d = WANG99_J2
    j2 = a + b * n_rows ** c / (log_re + d)
    a, b, c = WANG99_J3
    j3 = a * (p_l / p_t) ** b * n_rows ** c
    j4 = WANG99_J4 * np.log(n_rows)
    j_low = (WANG99_J_LEAD_LOW * re**j1 * (f_p / d_c)**j2
             * (l_h / l_p)**j3 * (f_p / p_l)**j4
             * (p_l / p_t)**WANG99_PLPT_LOW)
    a, b, c, d = WANG99_J5
    j5 = a + b * (p_l / d_h) ** c * n_rows ** d * np.log(l_h / l_p)
    a, b, c, d = WANG99_J6
    j6 = a + b * n_rows ** c / (log_re + d)
    a, b, c, d = WANG99_J7
    j7 = a * (f_p / d_h) ** b * (p_l / p_t) ** c * n_rows ** d
    a, b = WANG99_J8
    j8 = a * (log_re + b)
    j_high = (WANG99_J_LEAD_HIGH * re**j5 * (f_p / p_l)**j6
              * (l_h / l_p)**j7 * (p_l / p_t)**j8
              * n_rows**WANG99_N_EXP_HIGH)
    w = _smoothstep((re - WANG99_BLEND_LO)
                    / (WANG99_BLEND_HI - WANG99_BLEND_LO))
    return (1.0 - w) * j_low + w * j_high


def wang_1999_f(re_dc, d_c, f_p, p_t, p_l, l_h, l_p, n_rows, d_h,
                area_ratio):
    """FANNING friction factor. One branch over the whole Re range. [S]

    `area_ratio` is A_o/A_t, total air-side area over bare-tube area.
    """
    re = np.asarray(re_dc, dtype=float)
    log_re = np.log(re)
    a, b, c, d, e = WANG99_F5
    f5 = (a + b * (f_p / p_l) ** c * (l_h / l_p) ** d
          * np.log(area_ratio) * (p_l / p_t) ** e)
    f6 = WANG99_F6 / log_re
    f7 = WANG99_F7 * log_re
    a, b = WANG99_F8
    f8 = a * (f_p / p_t) ** b * log_re
    f9 = WANG99_F9 * np.log(p_l / p_t)
    return (WANG99_F_LEAD * re**f5 * (f_p / d_c)**f6 * (d_h / d_c)**f7
            * (l_h / l_p)**f8 * n_rows**f9
            * (log_re - 4.0)**WANG99_F_LOGRE_EXP)


class LouveredFinWang1999:
    """The v0.1 default louvered closure (convention C12)."""

    name = "louvered_round_tube_wang_1999"
    source = ("Wang, Lee, Chang & Lin (1999), IJHMT 42:1945-1956; j [V] "
              "(two sources, one executable), f [S] (one source). "
              "Chang et al. friction is NOT shipped - see C12 and "
              "F0.1 1.3")

    @staticmethod
    def descriptors() -> dict:
        return {
            "d_h_definition": "4 A_c L / A_o",
            "area_flow": ("A_fr (F_p P_t - F_p D_c - (P_t - D_c) delta_f) "
                          "/ (F_p P_t)"),
            "area_htx": "total air-side area A_o (fin + exposed tube)",
            "property_reference": "bulk",
            "nusselt_type": ("coil-averaged; Re and h both on the fin "
                             "collar diameter D_c"),
        }

    def evaluate(self, state: LocalState,
                 geom: SurfaceGeometry) -> ClosureResult:
        p = _wang99_extra(geom)
        d_h = geom.d_h
        area_ratio = float(geom.extra.get("area_ratio", 20.0))
        g = mass_velocity(state, geom)
        re_dc = g * p["d_c"] / state.mu
        j = wang_1999_j(re_dc, p["d_c"], p["f_p"], p["p_t"], p["p_l"],
                        p["l_h"], p["l_p"], p["n_rows"], d_h)
        f = wang_1999_f(re_dc, p["d_c"], p["f_p"], p["p_t"], p["p_l"],
                        p["l_h"], p["l_p"], p["n_rows"], d_h, area_ratio)
        ok, notes = _box_check({
            "Re_Dc": (re_dc, WANG99_RE_MIN, WANG99_RE_MAX),
            "n_rows": (p["n_rows"], *WANG99_ROWS),
            "D_c": (p["d_c"], *WANG99_DC),
            "F_p": (p["f_p"], *WANG99_FP),
            "P_t": (p["p_t"], *WANG99_PT),
            "P_l": (p["p_l"], *WANG99_PL),
            "L_h": (p["l_h"], *WANG99_LH),
            "L_p": (p["l_p"], *WANG99_LP)})
        w = float(_smoothstep((float(re_dc) - WANG99_BLEND_LO)
                              / (WANG99_BLEND_HI - WANG99_BLEND_LO)))
        return ClosureResult(
            h_conv=float(h_from_colburn_j(j, g, state.cp, state.prandtl)),
            dpdz_friction=float(dpdz_from_fanning(f, g, state.rho, d_h)),
            source=self.source, in_range=ok,
            hook_h=HOOK_H_INIT, hook_f=HOOK_F_INIT,
            notes=notes + (WANG99_ROUND_TUBE_CAVEAT, WANG99_KNOWN_BIAS,
                           f"Re_Dc={float(re_dc):.1f}", f"j={float(j):.5f}",
                           f"f_fanning={float(f):.5f}",
                           f"branch_weight={w:.3f}",
                           "accuracy: j 95.5 %, f 90.8 % within +/-15 % "
                           "over 49 samples"))


# =============================================================================
# 5. Kroeger axial (longitudinal) wall conduction - NOT a Closure
# =============================================================================
# P. Kroeger, "Performance deterioration in high effectiveness heat
# exchangers due to axial heat conduction effects", Advances in
# Cryogenic Engineering 12:363-372 (1967). Primary paywalled; the closed
# form below is the one reproduced in arXiv:2504.03372 Eqs. 6-7 and
# carried by Kays & London for the C*=1 case. Marked [S]; both limits
# verified numerically and marked [V] (F0.1 section 2.3).
#
# This is a function and not a Closure on purpose: it does not act at a
# local state on one side. It is a whole-exchanger degradation, and
# convention C9 puts it in the model from F1 rather than treating it as
# a refinement - the anchor's own "predicted UA" already contains a
# -8 % axial-conduction correction, so a Phy-HX without this term is not
# comparable to the A2 anchor at all.

KROEGER_ARRANGEMENT = "counterflow"     # [V]
KROEGER_CSTAR = 1.0                     # [V] balanced only
KROEGER_LIMIT_LAMBDA_ZERO = "NTU/(1+NTU)"          # [V] verified
KROEGER_LIMIT_LAMBDA_INF = 0.5                     # [V] verified

KROEGER_UNBALANCED_NOTE = (
    "C* < 1 has NO closed form in Kroeger - that is a property of the "
    "paper, not a sourcing failure. The rule used here charges the "
    "unbalanced exchanger the BALANCED degradation ratio, which the "
    "literature says is the maximum, so it is pessimistic by "
    "construction. Marked [M] and reported as its own line, never "
    "folded into a total.")


def axial_conduction_lambda(k_wall: float, area_metal: float,
                            length: float, c_min: float) -> float:
    """lambda = k_w A_k / (L C_min). `area_metal` is the METAL cross
    section in the flow direction, not the flow area. [V]"""
    if length <= 0.0 or c_min <= 0.0:
        raise ValueError("length and C_min must be positive")
    return k_wall * area_metal / (length * c_min)


def epsilon_counterflow_balanced(ntu):
    """The C*=1 counterflow limit, NTU/(1+NTU). Kroeger's lambda->0."""
    ntu = np.asarray(ntu, dtype=float)
    return ntu / (1.0 + ntu)


def kroeger_balanced_effectiveness(ntu, lam):
    """Effectiveness of a balanced counterflow exchanger with axial
    wall conduction. Kroeger (1967), closed form.

        r   = lambda NTU / (1 + lambda NTU)
        phi = sqrt(r) tanh(NTU / sqrt(r))
        eps = 1 - 1 / (1 + NTU (1 + lambda phi)/(1 + lambda NTU))

    Verified limits: `lam -> 0` gives NTU/(1+NTU) exactly, and
    `lam, NTU -> inf` gives exactly 0.5 - the isothermal-wall balanced
    case, where both streams leave at the mean of the two inlets.

    The `[M]` placeholder that report 01 section 2.4 proposed,
    `NTU_eff = NTU/(1 + lambda NTU)`, is **wrong by 50 effectiveness
    points** in that second limit: it sends eps to 0 where the physics
    gives 0.5. `kroeger_placeholder_effectiveness` below keeps it, but
    only as a regression comparator.
    """
    ntu = np.asarray(ntu, dtype=float)
    lam = np.asarray(lam, dtype=float)
    lam_ntu = lam * ntu
    r = np.where(lam > 0.0, lam_ntu / (1.0 + lam_ntu), 0.0)
    sr = np.sqrt(np.where(r > 0.0, r, 1.0))
    # tanh saturates at 1 long before overflow; clip keeps lam -> 0
    # (where NTU/sqrt(r) -> inf) finite instead of warning.
    phi = sr * np.tanh(np.clip(ntu / sr, 0.0, 700.0))
    eps = 1.0 - 1.0 / (1.0 + ntu * (1.0 + lam * phi) / (1.0 + lam_ntu))
    return np.where(lam > 0.0, eps, epsilon_counterflow_balanced(ntu))


def kroeger_placeholder_effectiveness(ntu, lam):
    """The superseded `[M]` placeholder, kept ONLY as a comparator.

    `NTU_eff = NTU/(1 + lambda NTU)`, then the balanced counterflow
    relation. Report 01 claimed it was exact in both limits. It is not,
    and the self-test measures by how much rather than repeating the
    claim.
    """
    ntu = np.asarray(ntu, dtype=float)
    lam = np.asarray(lam, dtype=float)
    return epsilon_counterflow_balanced(ntu / (1.0 + lam * ntu))


def epsilon_axial_conduction(ntu, cstar, lam, eps_no_conduction):
    """Degrade a no-conduction effectiveness for axial wall conduction.

    At `C* = 1` this is Kroeger's closed form outright. Below it, the
    balanced degradation RATIO is applied to the unbalanced
    no-conduction effectiveness the caller supplies - pessimistic by
    construction, `[M]`, and reported as its own line (convention T3d
    scores A8(a) on the conductance, never on a Delta-eps).

    `eps_no_conduction` comes from `validation/eps_ntu.py`; it is passed
    in rather than imported so that this module stays free of the
    arrangement algebra.
    """
    ntu = np.asarray(ntu, dtype=float)
    lam = np.asarray(lam, dtype=float)
    eps0 = np.asarray(eps_no_conduction, dtype=float)
    ratio = np.where(
        lam > 0.0,
        kroeger_balanced_effectiveness(ntu, lam)
        / epsilon_counterflow_balanced(ntu),
        1.0)
    return np.where(np.asarray(cstar, dtype=float) >= 1.0 - 1e-12,
                    kroeger_balanced_effectiveness(ntu, lam),
                    eps0 * ratio)


# --- registry ----------------------------------------------------------------

#: Every closure this project ships, by the name a case file uses.
CLOSURES = {
    "offset_strip_manglik_bergles_1995": OffsetStripFinManglikBergles,
    "plain_internal_gnielinski_petukhov": PlainChannelInternalFlow,
    "tube_bank_zukauskas": ZukauskasTubeBank,
    "louvered_round_tube_wang_1999": LouveredFinWang1999,
}

#: Correlations deliberately NOT shipped, with the reason. Silence about
#: a gap is a claim of coverage.
DECLARED_ABSENCES = {
    "chang_2000_2006_louvered_friction":
        "[?] no reading of the open reproductions is continuous at "
        "Re_Lp=150 (best ratio 0.50, majority reading 17.9). Would "
        "inject a 2-60x error into every radiator dp. Convention C12.",
    "wavy_herringbone_kim_youn_webb":
        "[?] OSTI 419626 holds no full text; the Modelica wavy j has no "
        "geometric ratios at all. No declared band, cannot compete.",
    "kays_london_kc_ke_chart_interiors":
        "[?] 4 core geometries x 5 Reynolds curves, no open "
        "digitisation. Only the exact limiting forms are shipped.",
    "zukauskas_friction_charts":
        "[?] chart-only; Jakob (1938) is substituted and labelled.",
    "kroeger_unbalanced_cstar_below_1":
        "[?] no closed form exists in Kroeger. The balanced ratio is "
        "applied as a pessimistic bound, marked [M].",
}


# =============================================================================
# self-test
# =============================================================================


def _state(fluid="air", m_dot=1.0, rho=1.0, mu=2.0e-5, k=0.03, cp=1050.0,
           t=600.0, p=2.4e5, t_wall=600.0) -> LocalState:
    return LocalState(fluid=fluid, m_dot=m_dot, pressure=p, temperature=t,
                      wall_temperature=t_wall, quality=float("nan"),
                      rho=rho, mu=mu, k=k, cp=cp, prandtl=cp * mu / k)


def _osf_geometry(alpha=0.3926, delta=0.0280, gamma=0.0684, d_h=1.9e-3,
                  area_flow=0.02) -> SurfaceGeometry:
    sigma = 0.42
    return SurfaceGeometry(
        name="test osf", d_h=d_h, d_h_definition="Manglik-Bergles",
        sigma=sigma, beta=4.0 * sigma / d_h, area_htx=10.0,
        area_flow=area_flow, area_frontal=area_flow / sigma,
        length_flow=0.15,
        extra={"alpha": alpha, "delta": delta, "gamma": gamma})


def _close(a, b, rtol=1e-12) -> bool:
    return abs(float(a) - float(b)) <= rtol * max(1.0, abs(float(a)),
                                                  abs(float(b)))


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))

    # --- C0: the closures really do satisfy the protocol ------------------
    from interfaces_hx import Closure
    chk("C0 all four closures satisfy the Closure protocol of "
        "interfaces_hx",
        all(isinstance(cls(), Closure) for cls in CLOSURES.values()))

    # --- C1: Manglik-Bergles against the HX-1 surfaces --------------------
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent / "validation"))
    import fin_geometry as fg                        # noqa: E402

    surfaces = fg.hx1_surfaces()[:3]
    worst = 0.0
    for surf in surfaces:
        geom = SurfaceGeometry(
            name=surf.name, d_h=surf.d_h, d_h_definition="Manglik-Bergles",
            sigma=surf.sigma_layer, beta=surf.beta_layer, area_htx=1.0,
            area_flow=0.02, area_frontal=0.05, length_flow=0.15,
            extra={"s": surf.s, "h": surf.h, "t": surf.t, "l": surf.l})
        a, d, g = manglik_bergles_groups(geom)
        worst = max(worst, abs(a - surf.alpha), abs(d - surf.delta),
                    abs(g - surf.gamma))
    chk(f"C1 the closure derives the same (alpha, delta, gamma) as "
        f"fin_geometry.py for all three HX-1 offset-strip surfaces "
        f"(worst {worst:.1e})", worst < 1e-14)

    hot = surfaces[0]
    chk(f"C1b the HX-1 recuperator hot surface sits at alpha="
        f"{hot.alpha:.4f}, delta={hot.delta:.4f}, gamma={hot.gamma:.4f} "
        f"- inside the Manglik-Bergles box",
        MB_ALPHA_MIN <= hot.alpha <= MB_ALPHA_MAX
        and MB_DELTA_MIN <= hot.delta <= MB_DELTA_MAX
        and MB_GAMMA_MIN <= hot.gamma <= MB_GAMMA_MAX)

    # C1c - THE NOTATION TRAP, as report 01 demands it be tested. If
    # alpha is read inverted, dj/dalpha flips sign. j ~ alpha^-0.1541 at
    # low Re, so j must FALL as alpha rises.
    j1 = manglik_bergles_j(500.0, 0.30, 0.03, 0.07)
    j2 = manglik_bergles_j(500.0, 0.60, 0.03, 0.07)
    chk(f"C1c dj/dalpha < 0 at alpha < 1 ({float(j1):.5f} -> "
        f"{float(j2):.5f}) - the acceptance test report 01 demands for "
        f"the alpha = s/h orientation", float(j2) < float(j1))

    # C1d - the two asymptotes. Below the bracket's turn-on the exponent
    # is the laminar one; far above it the bracket^0.1 adds 0.1*1.340,
    # giving the turbulent exponent. Measured, not asserted from the
    # algebra.
    def _slope(fn, re, **kw):
        lo, hi = fn(re * 0.99, **kw), fn(re * 1.01, **kw)
        return float(np.log(hi / lo) / np.log(1.01 / 0.99))
    kw = dict(alpha=0.4, delta=0.03, gamma=0.07)
    s_lo = _slope(lambda r, **k: manglik_bergles_j(r, k["alpha"],
                                                   k["delta"], k["gamma"]),
                  50.0, **kw)
    s_hi = _slope(lambda r, **k: manglik_bergles_j(r, k["alpha"],
                                                   k["delta"], k["gamma"]),
                  5.0e5, **kw)
    chk(f"C1d j slope runs from {s_lo:.4f} (laminar {MB_J_RE}) to "
        f"{s_hi:.4f} (turbulent "
        f"{MB_J_RE + MB_J_BRACKET_POWER * MB_J_BRACKET_RE:.4f})",
        abs(s_lo - MB_J_RE) < 0.01
        and abs(s_hi - (MB_J_RE + MB_J_BRACKET_POWER * MB_J_BRACKET_RE))
        < 0.01)
    s_lo = _slope(lambda r, **k: manglik_bergles_f(r, k["alpha"],
                                                   k["delta"], k["gamma"]),
                  50.0, **kw)
    s_hi = _slope(lambda r, **k: manglik_bergles_f(r, k["alpha"],
                                                   k["delta"], k["gamma"]),
                  5.0e6, **kw)
    chk(f"C1e f slope runs from {s_lo:.4f} (laminar {MB_F_RE}) to "
        f"{s_hi:.4f} (turbulent "
        f"{MB_F_RE + MB_F_BRACKET_POWER * MB_F_BRACKET_RE:.4f})",
        abs(s_lo - MB_F_RE) < 0.01
        and abs(s_hi - (MB_F_RE + MB_F_BRACKET_POWER * MB_F_BRACKET_RE))
        < 0.01)

    # C1f - C1 in Re: one expression, so the derivative must be smooth
    # everywhere. Asserted as a REFINEMENT rate, not a threshold: a C1
    # function's finite-difference slope jump falls in proportion to the
    # grid, a kink's does not. A fixed threshold would fail `f` for
    # having a Re^4.429 bracket rather than for having a kink.
    def _jump(fn, n):
        re_ = np.logspace(2, 6, n)
        y = fn(re_, 0.4, 0.03, 0.07)
        s = np.diff(np.log(y)) / np.diff(np.log(re_))
        return float(np.max(np.abs(np.diff(s))))

    rates = [(_jump(fn, 1001) / _jump(fn, 4001))
             for fn in (manglik_bergles_j, manglik_bergles_f)]
    chk(f"C1f offset-strip j and f are C1 across 1e2-1e6: the slope "
        f"jump falls by {rates[0]:.2f}x and {rates[1]:.2f}x under a "
        f"4x refinement (a kink would not fall at all)",
        all(3.5 < r < 4.5 for r in rates))

    # C1g - magnitudes on the anchor surface. A j of 0.01-0.02 and an f
    # of 0.05-0.12 at Re ~ 700 is what a 16-fpi offset-strip fin does; an
    # order-of-magnitude slip in the lead constant lands outside this.
    j_a = float(manglik_bergles_j(700.0, hot.alpha, hot.delta, hot.gamma))
    f_a = float(manglik_bergles_f(700.0, hot.alpha, hot.delta, hot.gamma))
    chk(f"C1g HX-1 hot surface at Re=700: j={j_a:.5f}, f={f_a:.5f}, "
        f"f/j={f_a / j_a:.2f}",
        0.008 < j_a < 0.025 and 0.04 < f_a < 0.15 and 3.0 < f_a / j_a < 8.0)

    # C1h - and the closure's h and dp/dz are the reductions they claim.
    st = _state()
    geom = _osf_geometry(hot.alpha, hot.delta, hot.gamma, hot.d_h)
    res = OffsetStripFinManglikBergles().evaluate(st, geom)
    g = mass_velocity(st, geom)
    re_a = reynolds(st, geom)
    j_b = manglik_bergles_j(re_a, hot.alpha, hot.delta, hot.gamma)
    chk("C1h h = j G cp Pr^(-2/3) and the Modelica form "
        "h = j Re Pr^(1/3) k/L agree to machine precision",
        _close(res.h_conv,
               float(j_b * re_a * st.prandtl**(1 / 3) * st.k / geom.d_h),
               1e-12))

    # --- C2: plain internal flow ------------------------------------------
    # C2a - the laminar constants, and the C4 trap. f*Re is 16 in
    # Fanning; a Darcy 64 hiding here would quadruple every laminar
    # pressure drop.
    chk("C2a laminar f*Re is 16 (FANNING) for a circular tube, and the "
        "Darcy converter is the only bridge",
        _close(fanning_internal(100.0, "circular") * 100.0, 16.0, 1e-12)
        and _close(fanning_from_darcy(64.0 / 100.0),
                   fanning_internal(100.0, "circular"), 1e-12))
    chk("C2b Nu -> 3.657 (const T) and 4.364 (const q) in the laminar "
        "limit, and they are not interchangeable",
        _close(nusselt_internal(200.0, 0.7, "circular", "const_T"),
               3.657, 1e-12)
        and _close(nusselt_internal(200.0, 0.7, "circular", "const_q"),
                   4.364, 1e-12))

    # C2c - THE TRANSITION. No step, in Nu or in f, anywhere across the
    # window. This is the check that would have failed if the laminar
    # and Gnielinski branches were simply switched at Re=2300: they
    # differ by a factor of two there.
    re = np.linspace(500.0, 20000.0, 40001)
    nu = nusselt_internal(re, 0.7)
    ff = fanning_internal(re)
    jump_nu = float(np.max(np.abs(np.diff(nu)) / nu[:-1]))
    jump_f = float(np.max(np.abs(np.diff(ff)) / ff[:-1]))
    chk(f"C2c no step in Nu across 500-20000 (largest relative step "
        f"between adjacent Re is {jump_nu:.2e})", jump_nu < 1e-3)
    chk(f"C2d no step in f across the same range ({jump_f:.2e})",
        jump_f < 1e-3)
    # ... and the size of the discontinuity that the blend removes,
    # stated as a number so nobody later decides the blend is cosmetic.
    gap = (float(nusselt_gnielinski(TRANSITION_RE_LO, 0.7))
           / LAMINAR_NU_CONST_T["circular"])
    chk(f"C2e the blend is not cosmetic: switching abruptly at Re=2300 "
        f"would step Nu by {gap:.2f}x", gap > 1.7)
    chk("C2f the blend reproduces each branch exactly at its own end",
        _close(nusselt_internal(TRANSITION_RE_LO, 0.7), 3.657, 1e-12)
        and _close(nusselt_internal(TRANSITION_RE_HI, 0.7),
                   float(nusselt_gnielinski(TRANSITION_RE_HI, 0.7)), 1e-12))
    # C2g - Nu is monotone in Re. A blend can easily produce a dip;
    # this catches one.
    chk("C2g Nu is monotone non-decreasing in Re through the transition",
        bool(np.all(np.diff(nu) >= -1e-12)))

    # C2h - Gnielinski against a hand-checkable point. Re=1e4, Pr=0.7:
    # f_darcy = 0.03092, Nu = 26.3 (textbook worked example range).
    chk(f"C2h Gnielinski at Re=1e4, Pr=0.7 gives "
        f"Nu={float(nusselt_gnielinski(1e4, 0.7)):.1f} and "
        f"f_darcy={float(darcy_petukhov(1e4)):.5f}",
        24.0 < float(nusselt_gnielinski(1e4, 0.7)) < 30.0
        and 0.029 < float(darcy_petukhov(1e4)) < 0.033)

    # --- C3: Zukauskas -----------------------------------------------------
    bank = SurfaceGeometry(
        name="bank", d_h=10.0e-3, d_h_definition="tube OD", sigma=0.4,
        beta=160.0, area_htx=5.0, area_flow=0.05, area_frontal=0.125,
        length_flow=0.10,
        extra={"d_o": 10.0e-3, "s_t": 20.0e-3, "s_l": 20.0e-3,
               "n_rows": 5, "arrangement": "staggered"})
    st_b = _state(m_dot=0.5, rho=1.0, mu=2.0e-5, k=0.03, cp=1050.0)
    rb = ZukauskasTubeBank().evaluate(st_b, bank)
    chk(f"C3 Zukauskas on a 5-row staggered bank returns a physical h "
        f"({rb.h_conv:.1f} W/m2K) and a positive dp/dz "
        f"({rb.dpdz_friction:.1f} Pa/m)",
        10.0 < rb.h_conv < 1000.0 and rb.dpdz_friction > 0.0)
    chk("C3b the C-m table is selected by Reynolds band",
        zukauskas_c_m(50.0, 0.02, 0.02, "staggered")[0:2] == (1.04, 0.40)
        and zukauskas_c_m(700.0, 0.02, 0.02, "staggered")[0:2]
        == (0.71, 0.50)
        and zukauskas_c_m(50.0, 0.02, 0.02, "aligned")[0:2] == (0.90, 0.40)
        and zukauskas_c_m(1e4, 0.02, 0.02, "aligned")[0:2] == (0.27, 0.63))
    c_hi, m_hi = zukauskas_c_m(1e4, 0.025, 0.020, "staggered")
    chk(f"C3c the staggered band above Re=1e3 carries the (S_T/S_L)^0.2 "
        f"pitch factor (C={c_hi:.4f} against the bare 0.35)",
        abs(c_hi - 0.35 * (0.025 / 0.020) ** 0.2) < 1e-12 and m_hi == 0.60)
    chk("C3d the row correction rises to 1.0 by 20 rows and is below "
        "0.8 for a single row",
        zukauskas_row_correction(20, "staggered") == 1.0
        and zukauskas_row_correction(100, "aligned") == 1.0
        and zukauskas_row_correction(1, "staggered") < 0.8)
    chk("C3e the wall-Prandtl factor is DEGRADED to 1.0 and says so, "
        "rather than silently vanishing",
        any("degraded to 1.0" in n for n in rb.notes))
    # C3f - and when a wall Prandtl IS supplied it moves the answer,
    # which is why the degradation has to be labelled.
    bank2 = SurfaceGeometry(**{**bank.__dict__,
                               "extra": {**bank.extra, "prandtl_wall": 3.0}})
    rb2 = ZukauskasTubeBank().evaluate(
        _state(m_dot=0.5, cp=4180.0, mu=1.0e-3, k=0.6, rho=1000.0), bank2)
    rb3 = ZukauskasTubeBank().evaluate(
        _state(m_dot=0.5, cp=4180.0, mu=1.0e-3, k=0.6, rho=1000.0), bank)
    chk(f"C3f a wall Prandtl of 3 against a bulk 7 moves h by "
        f"{100 * (rb2.h_conv / rb3.h_conv - 1):.1f} % - not a rounding "
        f"error", abs(rb2.h_conv / rb3.h_conv - 1.0) > 0.1)
    chk("C3g the Jakob substitution for Zukauskas' chart friction is "
        "named in every result (convention M2)",
        any("JAKOB" in n for n in rb.notes)
        and "Jakob" in ZukauskasTubeBank().source)

    # --- C4: Wang 1999 louvered -------------------------------------------
    lv = SurfaceGeometry(
        name="louvered", d_h=3.0e-3, d_h_definition="4 A_c L / A_o",
        sigma=0.5, beta=666.7, area_htx=8.0, area_flow=0.03,
        area_frontal=0.06, length_flow=0.04,
        extra={"d_c": 8.5e-3, "f_p": 1.8e-3, "p_t": 21.0e-3,
               "p_l": 18.0e-3, "l_h": 1.1e-3, "l_p": 2.5e-3,
               "n_rows": 2, "area_ratio": 18.0})
    st_l = _state(m_dot=0.08, rho=1.15, mu=1.85e-5, k=0.026, cp=1006.0,
                  t=300.0)
    rl = LouveredFinWang1999().evaluate(st_l, lv)
    chk(f"C4 Wang 1999 returns a physical h ({rl.h_conv:.1f} W/m2K) and "
        f"dp/dz ({rl.dpdz_friction:.0f} Pa/m) inside its box",
        rl.in_range and 20.0 < rl.h_conv < 300.0
        and 0.0 < rl.dpdz_friction < 5.0e4)

    # C4b - the C1 blend between the two j branches. If the branches
    # were simply switched at Re=1000 there would be a step; measure it.
    p = _wang99_extra(lv)
    args = (p["d_c"], p["f_p"], p["p_t"], p["p_l"], p["l_h"], p["l_p"],
            p["n_rows"], lv.d_h)
    re = np.linspace(300.0, 5000.0, 40001)
    jj = wang_1999_j(re, *args)
    step = float(np.max(np.abs(np.diff(jj)) / jj[:-1]))
    chk(f"C4b the 900-1100 branch blend leaves no step in j "
        f"({step:.2e} largest relative step)", step < 1e-3)
    chk("C4c and it reproduces each branch exactly outside the window",
        _close(wang_1999_j(WANG99_BLEND_LO, *args),
               wang_1999_j(WANG99_BLEND_LO - 1e-9, *args), 1e-9)
        and float(wang_1999_j(2000.0, *args)) > 0.0)
    chk(f"C4d j falls with Re, as an air-side j must "
        f"({float(jj[0]):.5f} at Re=300 -> {float(jj[-1]):.5f} at 5000)",
        float(jj[-1]) < float(jj[0]))
    chk("C4e the round-tube caveat and the known bias travel with every "
        "result (they are what stops this f being used on a flat tube)",
        any("ROUND-tube" in n for n in rl.notes)
        and any("known bias" in n for n in rl.notes))
    chk("C4f Chang's louvered friction is declared ABSENT with its "
        "reason, not silently missing (convention C12)",
        "chang_2000_2006_louvered_friction" in DECLARED_ABSENCES
        and "Re_Lp=150" in
        DECLARED_ABSENCES["chang_2000_2006_louvered_friction"])

    # --- C5: Kroeger -------------------------------------------------------
    # The two verified limits of F0.1 section 2.3, and monotonicity
    # between them.
    worst = max(abs(float(kroeger_balanced_effectiveness(n, 0.0))
                    - n / (1.0 + n)) for n in (0.5, 2.0, 5.0, 10.0, 50.0))
    chk(f"C5 lambda -> 0 gives NTU/(1+NTU) EXACTLY (worst {worst:.1e})",
        worst < 1e-15)
    lim = float(kroeger_balanced_effectiveness(1.0e4, 1.0e12))
    chk(f"C5b lambda, NTU -> inf gives exactly 0.5 ({lim:.12f}) - the "
        f"isothermal-wall balanced case", abs(lim - 0.5) < 1e-9)
    lam_grid = [0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 1.0, 10.0, 100.0]
    vals = [float(kroeger_balanced_effectiveness(10.0, x)) for x in lam_grid]
    chk(f"C5c eps decreases monotonically in lambda at NTU=10 "
        f"({vals[0]:.5f} -> {vals[-1]:.5f})",
        all(vals[i] > vals[i + 1] for i in range(len(vals) - 1)))
    chk("C5d and monotonically in lambda at every NTU on a grid",
        all(float(kroeger_balanced_effectiveness(n, lam_grid[i]))
            > float(kroeger_balanced_effectiveness(n, lam_grid[i + 1]))
            for n in (1.0, 3.0, 8.0, 20.0)
            for i in range(len(lam_grid) - 1)))
    # C5e - this check began as "eps never falls below 0.5, because the
    # isothermal-wall limit is 0.5". IT FAILED, and the failure is a
    # real property worth keeping: 0.5 is the limit of the limit, taken
    # at NTU -> infinity as well. At FINITE NTU the lambda -> infinity
    # asymptote is 1 - 1/(1 + tanh NTU), which is 0.0906 at NTU = 0.1
    # and 0.4908 at NTU = 2 - below 0.5, and it rises to 0.5 only as
    # NTU grows. So the floor is a curve, not a number, and an optimizer
    # told that 0.5 is a hard floor would be told something false at
    # every NTU a radiator lives at.
    floor = [(n, 1.0 - 1.0 / (1.0 + np.tanh(n)))
             for n in (0.1, 1.0, 2.0, 5.0, 20.0)]
    chk(f"C5e the lambda -> inf asymptote is 1 - 1/(1 + tanh NTU): "
        f"{floor[0][1]:.4f} at NTU=0.1 and {floor[2][1]:.4f} at NTU=2, "
        f"BELOW 0.5 - the 0.5 floor is the NTU -> inf limit as well",
        all(abs(float(kroeger_balanced_effectiveness(n, 1e12)) - v) < 1e-9
            for n, v in floor))
    chk("C5e2 and every eps stays above that curve and below 1 for any "
        "lambda >= 0",
        all(float(kroeger_balanced_effectiveness(n, x))
            >= 1.0 - 1.0 / (1.0 + np.tanh(n)) - 1e-12
            and float(kroeger_balanced_effectiveness(n, x)) < 1.0
            for n in (0.1, 1.0, 5.0, 20.0, 100.0)
            for x in (0.0, 0.01, 1.0, 1e3, 1e9)))
    # C5e3 - the same failure caught a MISPRINT in F0.1 itself, and the
    # source's own numbers are the witness. See docs/f1.
    chk(f"C5e3 F0.1 2.3 prints this asymptote as 1 - 1/(1 + 1/tanh NTU), "
        f"which gives {1 - 1 / (1 + 1 / np.tanh(2.0)):.6f} at NTU=2, not "
        f"the 0.490842 tabulated on the same row; the tanh form gives "
        f"{1 - 1 / (1 + np.tanh(2.0)):.6f} exactly",
        abs(float(kroeger_balanced_effectiveness(2.0, 1e12)) - 0.490842)
        < 1e-6)

    # C5f - the recuperator box: the superseded placeholder is safe
    # there (report 01's claim survives, but only there), and the
    # degradation is the 1-4 points report 01 estimated.
    err = max(abs(float(kroeger_balanced_effectiveness(n, x))
                  - float(kroeger_placeholder_effectiveness(n, x)))
              for n in (5.0, 8.0, 10.0) for x in (0.01, 0.03, 0.05))
    chk(f"C5f inside the recuperator box (NTU 5-10, lambda 0.01-0.05) "
        f"the superseded placeholder is within {100 * err:.2f} "
        f"effectiveness points", err < 0.005)
    # C5g - THE FINDING F0.1 recorded: it is not exact in both limits.
    big = abs(float(kroeger_balanced_effectiveness(10.0, 1e6))
              - float(kroeger_placeholder_effectiveness(10.0, 1e6)))
    chk(f"C5g and it is wrong by {100 * big:.1f} effectiveness points at "
        f"lambda=1e6 - it sends eps to 0 where the physics gives 0.5",
        big > 0.49)
    deg = (float(epsilon_counterflow_balanced(10.0))
           - float(kroeger_balanced_effectiveness(10.0, 0.05)))
    chk(f"C5h at NTU=10, lambda=0.05 the penalty is "
        f"{100 * deg:.1f} points - report 01's [M] estimate of 1-4 "
        f"points, confirmed", 0.01 < deg < 0.05)

    # C5i - lambda itself, and the unbalanced rule.
    lam = axial_conduction_lambda(k_wall=15.0, area_metal=2.0e-4,
                                  length=0.15, c_min=50.0)
    chk(f"C5i lambda = k_w A_k/(L C_min) = {lam:.5f} for a stainless "
        f"foil core", 0.0 < lam < 1.0)
    eps0 = 0.90
    e_un = float(epsilon_axial_conduction(10.0, 0.8, 0.05, eps0))
    e_bal = float(epsilon_axial_conduction(10.0, 1.0, 0.05, eps0))
    chk("C5j the C*<1 rule applies the balanced ratio and is therefore "
        "pessimistic; at C*=1 it IS Kroeger",
        e_un < eps0
        and _close(e_bal, kroeger_balanced_effectiveness(10.0, 0.05), 1e-12))
    chk("C5k Kroeger is a function, not a Closure - it is a "
        "whole-exchanger degradation, not a local state",
        not isinstance(kroeger_balanced_effectiveness, type)
        and "kroeger" not in " ".join(CLOSURES))

    # --- C6: the invariants that apply to EVERY closure --------------------
    everyone = [
        (OffsetStripFinManglikBergles(), _state(), _osf_geometry()),
        (PlainChannelInternalFlow(), _state(), _osf_geometry()),
        (ZukauskasTubeBank(), st_b, bank),
        (LouveredFinWang1999(), st_l, lv),
    ]
    chk("C6 every closure initialises BOTH hooks to exactly 1.0 "
        "(convention K2)",
        all(r.hook_h == 1.0 and r.hook_f == 1.0
            for c, s, gg in everyone for r in [c.evaluate(s, gg)]))
    chk("C6b and the module constants they come from are exactly 1.0",
        HOOK_H_INIT == 1.0 and HOOK_F_INIT == 1.0)
    chk("C6c every closure names its source and its year (C11)",
        all(len(c.source) > 20 and any(ch.isdigit() for ch in c.source)
            for c, _, _ in everyone))
    chk("C6d every closure publishes the five C10 descriptors",
        all(set(c.descriptors()) == {"d_h_definition", "area_flow",
                                     "area_htx", "property_reference",
                                     "nusselt_type"}
            for c, _, _ in everyone))
    chk("C6e h and dp/dz are finite and positive for every closure at a "
        "nominal state",
        all(np.isfinite(r.h_conv) and r.h_conv > 0.0
            and np.isfinite(r.dpdz_friction) and r.dpdz_friction > 0.0
            for c, s, gg in everyone for r in [c.evaluate(s, gg)]))

    # C6f - THE C11 INVARIANT. Far outside every box, each closure must
    # LABEL rather than raise, and must still return a finite number.
    far_osf = _osf_geometry(alpha=2.5, delta=0.5, gamma=0.5, d_h=1.9e-3)
    hot_state = _state(m_dot=200.0)
    far_bank = SurfaceGeometry(**{
        **bank.__dict__,
        "extra": {**bank.extra, "s_t": 90.0e-3, "n_rows": 1}})
    far_lv = SurfaceGeometry(**{
        **lv.__dict__,
        "extra": {**lv.extra, "n_rows": 12, "f_p": 5.0e-3}})
    outside = [
        (OffsetStripFinManglikBergles(), hot_state, far_osf),
        (PlainChannelInternalFlow(),
         _state(m_dot=1.0, mu=2e-5, cp=4180.0, k=0.6), _osf_geometry()),
        (ZukauskasTubeBank(), st_b, far_bank),
        (LouveredFinWang1999(), st_l, far_lv),
    ]
    ok_all = True
    for closure, s, gg in outside:
        try:
            r = closure.evaluate(s, gg)
        except Exception:                            # noqa: BLE001
            ok_all = False
            break
        ok_all &= (r.in_range is False and np.isfinite(r.h_conv)
                   and len(r.notes) > 0)
    chk("C6f every closure LABELS an out-of-range state and returns a "
        "finite number, instead of raising (convention C11)", ok_all)
    chk("C6g and the label names the bound that was crossed, with its "
        "value",
        any("above" in n or "below" in n
            for n in OffsetStripFinManglikBergles()
            .evaluate(hot_state, far_osf).notes))

    # C6h - the dp/dz reduction is basis-consistent: 2 f G^2/(rho D_h)
    # equals f (A_htx/A_c) G^2/(2 rho L) whenever D_h = 4 sigma/beta
    # holds, which is convention C5b. Two formulas, one geometry.
    surf = surfaces[0]
    a_c = surf.ac_per_cell
    a_o = surf.area_per_length * 0.15
    d_h_id = 4.0 * a_c * 0.15 / a_o
    f_test = 0.08
    chk(f"C6h the two dp/dz reductions agree when D_h = 4 A_c L / A "
        f"(C5b): {float(dpdz_from_fanning(f_test, 30.0, 1.0, d_h_id)):.3f} "
        f"vs {f_test * (a_o / a_c) * 900.0 / (2.0 * 0.15):.3f} Pa/m",
        _close(dpdz_from_fanning(f_test, 30.0, 1.0, d_h_id),
               f_test * (a_o / a_c) * 30.0**2 / (2.0 * 1.0 * 0.15), 1e-12))

    # C6i - declared absences are not empty, and each one carries a
    # reason. Silence about a gap is a claim of coverage.
    chk(f"C6i {len(DECLARED_ABSENCES)} correlations are declared ABSENT "
        f"with a stated reason",
        len(DECLARED_ABSENCES) >= 5
        and all(len(v) > 40 for v in DECLARED_ABSENCES.values()))

    failed = [n for n, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\nclosures_hx.py: {len(checks) - len(failed)} OK / "
          f"{len(checks)} checks")
    return 1 if failed else 0


if __name__ == "__main__":
    import sys
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(selftest())


# --- rectangular ducts by aspect ratio ---------------------------------------
# Added when the anchor's sibling case (HX-3, NISTIR 3959) turned out to
# run in channels of aspect ratio 0.176, which the fixed `shape` table
# does not cover: parallel plates would overpredict f*Re by 23 % and a
# square duct would underpredict it by 27 %. Neither is a rounding
# question - it is the whole friction factor.
#
# Shah & London (1978) fitted the fully developed laminar solutions of
# the rectangular duct as polynomials in the aspect ratio, and they are
# reproduced identically across the compact-exchanger literature. The
# three of them are exact at both ends by construction, which is what
# makes them testable rather than merely plausible.

#: alpha = short side / long side, in [0, 1]. alpha -> 1 is a square,
#: alpha -> 0 is parallel plates.
SHAH_LONDON_F_RE = (24.0, -1.3553, 1.9467, -1.7012, 0.9564, -0.2537)  # [S]
SHAH_LONDON_NU_T = (7.541, -2.610, 4.970, -5.119, 2.702, -0.548)      # [S]
SHAH_LONDON_NU_Q = (8.235, -2.0421, 3.0853, -2.4765, 1.0578, -0.1861)  # [S]


def _shah_london(coeffs, alpha):
    lead = coeffs[0]
    poly = 1.0
    for i, c in enumerate(coeffs[1:], start=1):
        poly += c * alpha ** i
    return lead * poly


def rectangular_duct_constants(aspect_ratio: float) -> dict:
    """Laminar f*Re and Nusselt numbers of a rectangular duct.

    `aspect_ratio` is the SHORT side over the long side, so it lies in
    (0, 1] and a square is 1.0. Passing the ratio the other way up is
    the obvious mistake, and it is caught here rather than producing a
    quietly wrong friction factor.
    """
    a = float(aspect_ratio)
    if not 0.0 < a <= 1.0:
        raise ValueError(
            f"aspect ratio must be short/long in (0, 1], got {a!r}; "
            "a value above 1 means the sides were passed the wrong way up")
    return {"f_Re": _shah_london(SHAH_LONDON_F_RE, a),
            "Nu_const_T": _shah_london(SHAH_LONDON_NU_T, a),
            "Nu_const_q": _shah_london(SHAH_LONDON_NU_Q, a),
            "aspect_ratio": a, "source": "Shah & London 1978 [S]"}


@dataclass
class RectangularDuctShahLondon:
    """Plain rectangular channel with aspect-ratio-correct constants.

    Same turbulent branch and same blend as the plain-duct closure - it
    differs only in the laminar constants, which is exactly the part the
    fixed shape table could not express.
    """

    boundary: str = "const_q"
    name: str = "rectangular_duct_shah_london"
    source: str = ("Shah & London 1978 laminar constants with "
                   "Gnielinski/Petukhov turbulent branch")

    def evaluate(self, state: LocalState,
                 geom: SurfaceGeometry) -> ClosureResult:
        alpha = geom.extra.get("aspect_ratio")
        if alpha is None:
            raise KeyError(
                "rectangular duct closure needs geom.extra['aspect_ratio'] "
                "(short side / long side)")
        const = rectangular_duct_constants(alpha)
        g = geom.mass_velocity(state.m_dot)
        re = float(g * geom.d_h / state.mu)

        nu_lam = (const["Nu_const_q"] if self.boundary == "const_q"
                  else const["Nu_const_T"])
        nu_turb = float(nusselt_gnielinski(max(re, TRANSITION_RE_LO),
                                           state.prandtl))
        f_lam = const["f_Re"] / re
        f_turb = float(fanning_from_darcy(darcy_petukhov(
            max(re, TRANSITION_RE_LO))))
        w = float(_blend_weight(re))
        nu = (1.0 - w) * nu_lam + w * nu_turb
        f = (1.0 - w) * f_lam + w * f_turb

        limits = {"Re_Dh": (re, 1.0, GNIELINSKI_RE_MAX),
                  "aspect_ratio": (alpha, 0.0, 1.0)}
        if re > TRANSITION_RE_LO:
            limits["Pr"] = (state.prandtl, GNIELINSKI_PR_MIN,
                            GNIELINSKI_PR_MAX)
        ok, notes = _box_check(limits)
        if 0.0 < w < 1.0:
            notes = notes + (TRANSITION_NOTE,)
        return ClosureResult(
            h_conv=float(nu * state.k / geom.d_h),
            dpdz_friction=float(dpdz_from_fanning(f, g, state.rho, geom.d_h)),
            source=self.source, in_range=ok,
            hook_h=HOOK_H_INIT, hook_f=HOOK_F_INIT,
            notes=notes + (f"Re_Dh={re:.1f}", f"f_Fanning={f:.6f}",
                           f"Nu={nu:.3f}", f"fRe_laminar={const['f_Re']:.3f}",
                           f"blend_w={w:.3f}"))


CLOSURES["rectangular_duct_shah_london"] = RectangularDuctShahLondon
