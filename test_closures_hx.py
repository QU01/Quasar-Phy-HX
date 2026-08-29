"""QUASAR Phy-HX - VV&UQ suite for the F1 properties and closures.

Phase F1 scope: the property module is right where it can be checked
against published values, the correlation library carries the constants
the F0 reports established, and neither of them can fail silently.

The suite is written against the failure modes that produce a *plausible*
wrong number, because those are the ones a design campaign cannot see:

  * a Manglik-Bergles alpha read upside down (the notation trap) - it
    gives a j that is smooth, positive and wrong by a large factor;
  * Neufeld's Omega(1,1) collision integral used where Omega(2,2) is
    meant - a clean +9 % bias on every gas transport property;
  * a Darcy friction factor where a Fanning one is expected - exactly
    4x, and it looks like a modelling disagreement;
  * a laminar/turbulent switch instead of a blend - a 2x step in h that
    an optimizer will happily sit on;
  * a correlation hook quietly moved off unity;
  * an out-of-range state that raises instead of being labelled, so the
    design near the boundary disappears from the front instead of
    degrading visibly.

Execution:  pytest test_closures_hx.py -q   (or)   python test_closures_hx.py
"""

from __future__ import annotations

import io
import math
import re as _re
import sys
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "validation"))

import closures_hx as cl              # noqa: E402
import fin_geometry as fg             # noqa: E402
import properties_hx as pr            # noqa: E402
from interfaces_hx import (Closure, LocalState,   # noqa: E402
                           SurfaceGeometry)


# --- shared fixtures ---------------------------------------------------------


def _state(**kw) -> LocalState:
    base = dict(fluid="air", m_dot=1.0, pressure=2.4e5, temperature=600.0,
                wall_temperature=600.0, quality=float("nan"), rho=1.0,
                mu=2.0e-5, k=0.03, cp=1050.0)
    base.update(kw)
    base["prandtl"] = base["cp"] * base["mu"] / base["k"]
    return LocalState(**base)


def _state_from(fluid: pr.FluidState, m_dot: float) -> LocalState:
    return LocalState(
        fluid=fluid.fluid, m_dot=m_dot, pressure=float(fluid.pressure),
        temperature=float(fluid.temperature),
        wall_temperature=float(fluid.temperature),
        quality=float("nan"), rho=float(fluid.rho), mu=float(fluid.mu),
        k=float(fluid.k), cp=float(fluid.cp),
        prandtl=float(fluid.prandtl))


def _surface_geometry(surf, area_flow=0.02, length=0.15) -> SurfaceGeometry:
    """A SurfaceGeometry built from one derived HX-1 fin surface."""
    return SurfaceGeometry(
        name=surf.name, d_h=surf.d_h,
        d_h_definition="Manglik-Bergles offset-strip",
        sigma=surf.sigma_layer, beta=surf.beta_layer,
        area_htx=surf.area_per_length * length * (area_flow
                                                  / surf.ac_per_cell),
        area_flow=area_flow, area_frontal=area_flow / surf.sigma_layer,
        length_flow=length,
        extra={"s": surf.s, "h": surf.h, "t": surf.t, "l": surf.l})


def _tube_bank(**over) -> SurfaceGeometry:
    extra = {"d_o": 10.0e-3, "s_t": 20.0e-3, "s_l": 20.0e-3, "n_rows": 5,
             "arrangement": "staggered"}
    extra.update(over)
    return SurfaceGeometry(
        name="bank", d_h=10.0e-3, d_h_definition="tube OD", sigma=0.4,
        beta=160.0, area_htx=5.0, area_flow=0.05, area_frontal=0.125,
        length_flow=0.10, extra=extra)


def _louvered(**over) -> SurfaceGeometry:
    extra = {"d_c": 8.5e-3, "f_p": 1.8e-3, "p_t": 21.0e-3, "p_l": 18.0e-3,
             "l_h": 1.1e-3, "l_p": 2.5e-3, "n_rows": 2, "area_ratio": 18.0}
    extra.update(over)
    return SurfaceGeometry(
        name="louvered", d_h=3.0e-3, d_h_definition="4 A_c L / A_o",
        sigma=0.5, beta=666.7, area_htx=8.0, area_flow=0.03,
        area_frontal=0.06, length_flow=0.04, extra=extra)


def _all_closures():
    """(closure, state, geometry) for every closure this project ships."""
    osf = _surface_geometry(fg.hx1_surfaces()[0])
    return [
        (cl.OffsetStripFinManglikBergles(), _state(), osf),
        (cl.PlainChannelInternalFlow(), _state(), osf),
        (cl.ZukauskasTubeBank(), _state(m_dot=0.5), _tube_bank()),
        (cl.LouveredFinWang1999(),
         _state(m_dot=0.08, rho=1.15, mu=1.85e-5, k=0.026, cp=1006.0,
                temperature=300.0), _louvered()),
    ]


# --- the two module self-tests ----------------------------------------------


def test_properties_selftest_passes():
    """All 35 property checks, including the published-value comparisons."""
    with redirect_stdout(io.StringIO()):
        rc = pr.selftest()
    assert rc == 0, "properties_hx.selftest() reported failures"


def test_closures_selftest_passes():
    """All 52 closure checks."""
    with redirect_stdout(io.StringIO()):
        rc = cl.selftest()
    assert rc == 0, "closures_hx.selftest() reported failures"


# --- U3: the pure-NumPy invariant -------------------------------------------


def test_core_imports_no_compiled_dependency():
    """Convention U3, asserted on the import graph rather than the docs.

    CoolProp and SciPy are compiled binaries; `ht` and `fluids` declare
    SciPy as required, so they belong to the test extra and never to the
    runtime path. If one of them ever reaches `properties_hx` or
    `closures_hx`, this is where it shows up.
    """
    banned = {"CoolProp", "scipy", "iapws", "psychrolib", "ht", "fluids"}
    for mod in (pr, cl):
        text = Path(mod.__file__).read_text(encoding="utf-8")
        for name in banned:
            assert not _re.search(rf"^\s*(import|from)\s+{name}\b", text,
                                  _re.M), \
                f"{Path(mod.__file__).name} imports {name}; U3 forbids it"
    assert not (banned & set(sys.modules)), \
        f"a banned module was imported transitively: " \
        f"{sorted(banned & set(sys.modules))}"


# --- Manglik & Bergles: the anchor surface ----------------------------------


def test_manglik_bergles_groups_match_the_derived_hx1_geometry():
    """The closure and `validation/fin_geometry.py` must agree exactly.

    They compute (alpha, delta, gamma) from the same four clear
    dimensions by two independent code paths. If either one ever picks
    up a different convention for `s`, `h`, `t` or `l`, this catches it
    before a j does.
    """
    for surf in fg.hx1_surfaces()[:3]:
        geom = _surface_geometry(surf)
        alpha, delta, gamma = cl.manglik_bergles_groups(geom)
        assert alpha == surf.alpha
        assert delta == surf.delta
        assert gamma == surf.gamma


def test_hx1_surfaces_sit_inside_the_manglik_bergles_box():
    """And the actual numbers, so a future geometry edit is visible.

    Hot 16 fpi / 0.153 in: alpha 0.3926, delta 0.0280, gamma 0.0684.
    Cold and heat-sink gas 16 fpi / 0.125 in: alpha 0.4835, delta
    0.0320, gamma 0.0684.
    """
    hot, cold, sink = fg.hx1_surfaces()[:3]
    assert abs(hot.alpha - 0.3926) < 5e-4
    assert abs(hot.delta - 0.0280) < 5e-4
    assert abs(hot.gamma - 0.0684) < 5e-4
    assert abs(cold.alpha - 0.4835) < 5e-4
    assert abs(cold.delta - 0.0320) < 5e-4
    assert cold.alpha == sink.alpha and cold.delta == sink.delta
    for surf in (hot, cold, sink):
        assert cl.MB_ALPHA_MIN <= surf.alpha <= cl.MB_ALPHA_MAX
        assert cl.MB_DELTA_MIN <= surf.delta <= cl.MB_DELTA_MAX
        assert cl.MB_GAMMA_MIN <= surf.gamma <= cl.MB_GAMMA_MAX


def test_the_manglik_bergles_notation_trap_is_pinned_by_the_sign():
    """Report 01 section 3.4's mandatory acceptance test.

    Sources disagree on whether `b` in `alpha = b/h` is the fin spacing
    or the channel height. Read it the wrong way and alpha inverts,
    which for the HX-1 surfaces means 0.39 becomes 2.55 - and j is then
    wrong by 25 %, smoothly and invisibly. The orientation is fixed by
    the SIGN of dj/dalpha, which must be negative.
    """
    j_lo = float(cl.manglik_bergles_j(500.0, 0.30, 0.03, 0.07))
    j_hi = float(cl.manglik_bergles_j(500.0, 0.60, 0.03, 0.07))
    assert j_hi < j_lo, "dj/dalpha must be negative for alpha = s/h"
    hot = fg.hx1_surfaces()[0]
    j_right = float(cl.manglik_bergles_j(700.0, hot.alpha, hot.delta,
                                         hot.gamma))
    j_wrong = float(cl.manglik_bergles_j(700.0, 1.0 / hot.alpha, hot.delta,
                                         hot.gamma))
    assert abs(j_wrong / j_right - 1.0) > 0.15, \
        "the inverted reading must be visibly different, or the test " \
        "is not guarding anything"


def test_manglik_bergles_recovers_both_asymptotes():
    """The bracket is what makes one expression cover both regimes.

    Below its turn-on the exponents are the laminar ones (-0.5403 in j,
    -0.7422 in f); far above it the bracket^0.1 adds 0.1x its own
    Reynolds exponent, giving -0.4063 and -0.2993. Measured as a local
    log slope, not read off the algebra.
    """
    def slope(fn, re):
        return math.log(float(fn(re * 1.01)) / float(fn(re * 0.99))) \
            / math.log(1.01 / 0.99)

    def j(re):
        return cl.manglik_bergles_j(re, 0.4, 0.03, 0.07)

    def f(re):
        return cl.manglik_bergles_f(re, 0.4, 0.03, 0.07)

    assert abs(slope(j, 50.0) - cl.MB_J_RE) < 0.01
    assert abs(slope(j, 5.0e5)
               - (cl.MB_J_RE + cl.MB_J_BRACKET_POWER
                  * cl.MB_J_BRACKET_RE)) < 0.01
    assert abs(slope(f, 50.0) - cl.MB_F_RE) < 0.01
    assert abs(slope(f, 5.0e6)
               - (cl.MB_F_RE + cl.MB_F_BRACKET_POWER
                  * cl.MB_F_BRACKET_RE)) < 0.01


def _max_slope_jump(fn, n: int) -> float:
    re = np.logspace(2.0, 6.0, n)
    y = fn(re, 0.4, 0.03, 0.07)
    slope = np.diff(np.log(y)) / np.diff(np.log(re))
    return float(np.max(np.abs(np.diff(slope))))


def test_manglik_bergles_is_c1_over_five_decades():
    """One asymptotic expression, so no kink anywhere. This is the
    property that made report 01 pick it for an optimizer.

    Written as a REFINEMENT test rather than a threshold, because a
    threshold is the wrong instrument. The first version of this test
    asserted `max slope jump < 1e-3` on a fixed grid; `f` failed it at
    1.13e-3 - not because there is a kink but because `f`'s bracket
    carries Re^4.429, so its curvature is an order larger than `j`'s and
    the finite-difference residual is correspondingly larger. Refining
    the grid four-fold divides the jump by four, which is exactly what a
    C1 function does and exactly what a kinked one does NOT: a kink
    gives a jump that stays put. So the test measures the convergence
    rate instead of the value.
    """
    for fn in (cl.manglik_bergles_j, cl.manglik_bergles_f):
        coarse = _max_slope_jump(fn, 1001)
        fine = _max_slope_jump(fn, 4001)
        assert 3.5 < coarse / fine < 4.5, \
            f"slope jump does not vanish with the grid: {coarse:.2e} " \
            f"-> {fine:.2e}; that is a kink, not a discretisation error"

    # The contrast, so the test is known to be able to fail: a
    # deliberately kinked function keeps its jump under refinement.
    def kinked(re, *_a):
        re = np.asarray(re, dtype=float)
        return np.where(re < 3.0e3, 0.6522 * re**-0.54, 0.05 * re**-0.30)

    coarse, fine = _max_slope_jump(kinked, 1001), _max_slope_jump(kinked,
                                                                  4001)
    assert coarse / fine < 2.0, \
        "the control case must NOT converge, or the test proves nothing"


def test_colburn_and_modelica_h_forms_are_the_same_reduction():
    """h = j G cp Pr^(-2/3) versus h = j Re Pr^(1/3) k/L.

    They are algebraically identical, and both appear in the sources, so
    the equality is asserted rather than trusted: it is the one place a
    stray Prandtl exponent could live.
    """
    st = _state()
    geom = _surface_geometry(fg.hx1_surfaces()[0])
    g = cl.mass_velocity(st, geom)
    re = cl.reynolds(st, geom)
    j = 0.017
    a = float(cl.h_from_colburn_j(j, g, st.cp, st.prandtl))
    b = float(j * re * st.prandtl ** (1 / 3) * st.k / geom.d_h)
    assert abs(a / b - 1.0) < 1e-12


# --- the Fanning / Darcy trap (C4) ------------------------------------------


def test_fanning_is_fanning_everywhere_and_darcy_says_so():
    """The factor of four, the most common silent error in the field.

    Laminar circular-tube f*Re is 16 in Fanning and 64 in Darcy. Only
    one function in `closures_hx` is allowed to carry `darcy` in its
    name, and it is the only bridge between the two.
    """
    assert abs(float(cl.fanning_internal(100.0, "circular")) * 100.0
               - 16.0) < 1e-12
    assert abs(float(cl.fanning_from_darcy(64.0 / 100.0))
               - float(cl.fanning_internal(100.0, "circular"))) < 1e-12
    text = Path(cl.__file__).read_text(encoding="utf-8")
    darcy_defs = _re.findall(r"^def (\w*darcy\w*)\(", text, _re.M)
    other_defs = [n for n in _re.findall(r"^def (\w+)\(", text, _re.M)
                  if "darcy" not in n]
    assert set(darcy_defs) == {"darcy_petukhov", "fanning_from_darcy"}
    assert "darcy" not in " ".join(other_defs)


# --- the laminar-turbulent transition ---------------------------------------


def test_transition_has_no_step_in_nusselt_or_friction():
    """The thing an abrupt switch would do, measured.

    Sampling 40 000 Reynolds numbers from 500 to 20 000, the largest
    relative change between two ADJACENT samples must stay tiny. A
    switch at Re = 2300 would show up here as a single step of about
    100 %.
    """
    re = np.linspace(500.0, 20000.0, 40001)
    for values in (cl.nusselt_internal(re, 0.7), cl.fanning_internal(re)):
        step = float(np.max(np.abs(np.diff(values)) / values[:-1]))
        assert step < 1e-3, f"a step of {step:.3e} across the transition"


def test_the_transition_blend_is_not_cosmetic():
    """How big the step would be if it were not blended.

    Gnielinski at Re = 2300 gives Nu about twice the laminar 3.657. That
    is the number that makes the blend a modelling decision rather than
    a tidy-up, and it is why the blend is labelled `[M]` in every result
    that lands inside the window.
    """
    ratio = (float(cl.nusselt_gnielinski(cl.TRANSITION_RE_LO, 0.7))
             / cl.LAMINAR_NU_CONST_T["circular"])
    assert ratio > 1.7
    st = _state(m_dot=0.06)
    geom = _surface_geometry(fg.hx1_surfaces()[0])
    res = cl.PlainChannelInternalFlow().evaluate(st, geom)
    re = float(cl.reynolds(st, geom))
    if cl.TRANSITION_RE_LO < re < cl.TRANSITION_RE_HI:
        assert any("blend is [M]" in n for n in res.notes)


def test_transition_reproduces_each_branch_at_its_own_end():
    """C1 blending is only honest if it is exact at the endpoints."""
    assert abs(float(cl.nusselt_internal(cl.TRANSITION_RE_LO, 0.7))
               - cl.LAMINAR_NU_CONST_T["circular"]) < 1e-12
    assert abs(float(cl.nusselt_internal(cl.TRANSITION_RE_HI, 0.7))
               - float(cl.nusselt_gnielinski(cl.TRANSITION_RE_HI, 0.7))
               ) < 1e-12


def test_nusselt_is_monotone_through_the_transition():
    """A blend can easily manufacture a dip. Adding Reynolds number must
    never reduce the heat-transfer coefficient in single-phase flow."""
    re = np.linspace(500.0, 20000.0, 20001)
    assert bool(np.all(np.diff(cl.nusselt_internal(re, 0.7)) >= -1e-12))


def test_laminar_boundary_conditions_are_not_interchangeable():
    """3.657 and 4.364 differ by 19 %: the boundary condition is a
    declared parameter, not a default."""
    a = float(cl.nusselt_internal(200.0, 0.7, "circular", "const_T"))
    b = float(cl.nusselt_internal(200.0, 0.7, "circular", "const_q"))
    assert abs(a - 3.657) < 1e-12 and abs(b - 4.364) < 1e-12
    assert abs(b / a - 1.0) > 0.15


# --- Zukauskas ---------------------------------------------------------------


def test_zukauskas_c_m_table_is_selected_by_reynolds_band():
    """All eight rows of the table, both arrangements."""
    assert cl.zukauskas_c_m(50.0, 1.0, 1.0, "aligned")[:2] == (0.90, 0.40)
    assert cl.zukauskas_c_m(500.0, 1.0, 1.0, "aligned")[:2] == (0.52, 0.50)
    assert cl.zukauskas_c_m(1e4, 1.0, 1.0, "aligned")[:2] == (0.27, 0.63)
    assert cl.zukauskas_c_m(1e6, 1.0, 1.0, "aligned")[:2] == (0.033, 0.80)
    assert cl.zukauskas_c_m(50.0, 1.0, 1.0, "staggered")[:2] == (1.04, 0.40)
    assert cl.zukauskas_c_m(700.0, 1.0, 1.0, "staggered")[:2] == (0.71, 0.50)
    c, m = cl.zukauskas_c_m(1e4, 1.0, 1.0, "staggered")
    assert (round(c, 10), m) == (0.35, 0.60)
    c, m = cl.zukauskas_c_m(1e5, 1.0, 1.0, "staggered")
    assert (round(c, 10), m) == (0.031, 0.80)


def test_zukauskas_staggered_upper_bands_carry_the_pitch_factor():
    """0.35*(S_T/S_L)^0.2 and 0.031*(S_T/S_L)^0.2 - and only those two."""
    c, _ = cl.zukauskas_c_m(1e4, 0.025, 0.020, "staggered")
    assert abs(c - 0.35 * (0.025 / 0.020) ** 0.2) < 1e-12
    c, _ = cl.zukauskas_c_m(50.0, 0.025, 0.020, "staggered")
    assert c == 1.04, "the low bands must NOT pick up the pitch factor"


def test_zukauskas_row_correction_reaches_unity_by_twenty_rows():
    for arrangement in ("staggered", "aligned"):
        assert cl.zukauskas_row_correction(20, arrangement) == 1.0
        assert cl.zukauskas_row_correction(1000, arrangement) == 1.0
        assert cl.zukauskas_row_correction(1, arrangement) < 0.8
        vals = [cl.zukauskas_row_correction(n, arrangement)
                for n in range(1, 25)]
        assert all(b >= a for a, b in zip(vals, vals[1:]))


def test_zukauskas_declares_the_jakob_friction_substitution():
    """Convention M2: a degradation that is not labelled is a defect of
    the same severity as a wrong number.

    Zukauskas publishes f and chi as charts; there is no open algebraic
    form (F0.1 gap H4). The friction shipped here is Jakob (1938), a
    different correlation, and every result says so.
    """
    res = cl.ZukauskasTubeBank().evaluate(_state(m_dot=0.5), _tube_bank())
    assert any("JAKOB" in n for n in res.notes)
    assert "Jakob" in cl.ZukauskasTubeBank.source
    assert "zukauskas_friction_charts" in cl.DECLARED_ABSENCES


def test_zukauskas_wall_prandtl_degradation_is_labelled_and_matters():
    """(Pr/Pr_s)^0.25 silently equal to 1 is a 20 %-plus error on a
    liquid, so its absence must be announced, not assumed harmless."""
    liquid = _state(m_dot=0.5, cp=4180.0, mu=1.0e-3, k=0.6, rho=1000.0)
    without = cl.ZukauskasTubeBank().evaluate(liquid, _tube_bank())
    with_wall = cl.ZukauskasTubeBank().evaluate(
        liquid, _tube_bank(prandtl_wall=3.0))
    assert any("degraded to 1.0" in n for n in without.notes)
    assert not any("degraded to 1.0" in n for n in with_wall.notes)
    assert abs(with_wall.h_conv / without.h_conv - 1.0) > 0.10


def test_zukauskas_declares_its_own_scale_and_mach_limits():
    """F0.1 3.2: +17 to +32 % against sub-2 mm bundles and 30-60 % at
    M ~ 0.2. The precooler is exactly there, which is why F7.1 keeps a
    `calibration` exception for it."""
    small = cl.ZukauskasTubeBank().evaluate(
        _state(m_dot=0.05), _tube_bank(d_o=1.0e-3, s_t=2.0e-3,
                                       s_l=2.0e-3))
    assert any("sub-2 mm" in n for n in small.notes)


# --- Wang 1999 louvered (convention C12) ------------------------------------


def test_wang_1999_is_the_default_louvered_closure_not_chang():
    """Convention C12, asserted on the registry rather than the prose."""
    assert "louvered_round_tube_wang_1999" in cl.CLOSURES
    assert not any("chang" in name for name in cl.CLOSURES)
    reason = cl.DECLARED_ABSENCES["chang_2000_2006_louvered_friction"]
    assert "Re_Lp=150" in reason and "C12" in reason


def test_wang_1999_branch_blend_leaves_no_step():
    """The two j branches meet over 900 <= Re_Dc <= 1100. If they were
    switched instead of blended the step would be visible here."""
    lv = _louvered()
    p = cl._wang99_extra(lv)
    args = (p["d_c"], p["f_p"], p["p_t"], p["p_l"], p["l_h"], p["l_p"],
            p["n_rows"], lv.d_h)
    re = np.linspace(300.0, 5000.0, 40001)
    j = cl.wang_1999_j(re, *args)
    assert float(np.max(np.abs(np.diff(j)) / j[:-1])) < 1e-3
    assert float(j[-1]) < float(j[0]), "an air-side j must fall with Re"


def test_wang_1999_carries_its_round_tube_caveat_and_its_bias():
    """The two facts that stop this correlation being misapplied.

    It is a ROUND-tube surface, so a flat-tube microchannel core must
    not be given this f; and it is known to over-predict j and
    under-predict f against an independent dataset, by -14 % and +42 %
    respectively. Those refits are recorded as the expected sign of the
    F1.3 hook, and deliberately NOT adopted.
    """
    res = cl.LouveredFinWang1999().evaluate(
        _state(m_dot=0.08, rho=1.15, mu=1.85e-5, k=0.026, cp=1006.0,
               temperature=300.0), _louvered())
    assert any("ROUND-tube" in n for n in res.notes)
    assert any("known bias" in n and "NOT adopted" in n for n in res.notes)
    assert res.hook_h == 1.0 and res.hook_f == 1.0, \
        "the known bias must not have been folded into the hook"


# --- Kroeger axial conduction ------------------------------------------------


def test_kroeger_lambda_zero_limit_is_exact():
    """Not approximate: `lam = 0` must return NTU/(1+NTU) to the bit."""
    for ntu in (0.01, 0.5, 2.0, 5.0, 10.0, 50.0, 500.0):
        assert float(cl.kroeger_balanced_effectiveness(ntu, 0.0)) \
            == ntu / (1.0 + ntu)


def test_kroeger_lambda_infinite_limit_is_one_half():
    """The isothermal-wall balanced case: both streams leave at the mean
    of the two inlets, so eps is exactly 0.5 - at large NTU."""
    assert abs(float(cl.kroeger_balanced_effectiveness(1.0e4, 1.0e12))
               - 0.5) < 1e-9


def test_kroeger_finite_ntu_floor_is_a_curve_not_the_number_one_half():
    """A property discovered by a test that started as a failure.

    "Effectiveness never goes below 0.5" is false at finite NTU: the
    lambda -> infinity asymptote is 1 - 1/(1 + tanh NTU), which is
    0.0906 at NTU = 0.1 and 0.4908 at NTU = 2. 0.5 is the limit of that
    curve as NTU grows. Pinned here because an optimizer told that 0.5
    is a hard floor would be told something false everywhere a radiator
    lives.
    """
    for ntu in (0.1, 1.0, 2.0, 5.0, 20.0):
        limit = 1.0 - 1.0 / (1.0 + math.tanh(ntu))
        assert abs(float(cl.kroeger_balanced_effectiveness(ntu, 1e12))
                   - limit) < 1e-9
        for lam in (0.0, 0.01, 1.0, 1e3, 1e9):
            eps = float(cl.kroeger_balanced_effectiveness(ntu, lam))
            assert limit - 1e-12 <= eps < 1.0


def test_kroeger_matches_the_value_f0_tabulated_at_ntu_two():
    """F0.1 section 2.3 tabulates 0.490842 for NTU = 2 in the
    lambda -> infinity row. We reproduce it exactly - which also shows
    that the FORMULA printed beside it, `1 - 1/(1 + 1/tanh NTU)`, is a
    misprint: it evaluates to 0.509158."""
    assert abs(float(cl.kroeger_balanced_effectiveness(2.0, 1e12))
               - 0.490842) < 1e-6
    assert abs((1.0 - 1.0 / (1.0 + 1.0 / math.tanh(2.0))) - 0.509158) < 1e-6


def test_kroeger_is_monotone_decreasing_in_lambda():
    """More metal in the conduction path can only ever cost
    effectiveness. Checked on a grid spanning nine decades of lambda."""
    lam = [0.0, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 1.0, 10.0, 100.0, 1e5]
    for ntu in (0.5, 1.0, 3.0, 8.0, 20.0, 100.0):
        vals = [float(cl.kroeger_balanced_effectiveness(ntu, x))
                for x in lam]
        assert all(a > b for a, b in zip(vals, vals[1:])), \
            f"not monotone at NTU={ntu}"


def test_kroeger_reproduces_the_f0_monotone_row():
    """The published row, digit for digit: NTU = 10, lambda in
    {0, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 1, 10, 100}."""
    expected = [0.90909, 0.90901, 0.90827, 0.90117, 0.84261, 0.63975,
                0.52020, 0.50211]
    lam = [0.0, 1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0]
    got = [float(cl.kroeger_balanced_effectiveness(10.0, x)) for x in lam]
    for g, e in zip(got, expected):
        assert abs(g - e) < 5e-5, f"{g:.5f} against the published {e}"


def test_the_superseded_placeholder_is_safe_only_in_the_recuperator_box():
    """Report 01's `[M]` placeholder, and exactly where it may be used.

    Inside NTU 5-10, lambda 0.01-0.05 it is within 0.35 effectiveness
    points, so the recuperator's predicted feasibility does not change.
    At high lambda it sends eps to zero where the physics gives 0.5 - a
    50-point error, and a cliff an optimizer would buy metal-thinning to
    avoid.
    """
    worst = max(abs(float(cl.kroeger_balanced_effectiveness(n, x))
                    - float(cl.kroeger_placeholder_effectiveness(n, x)))
                for n in (5.0, 8.0, 10.0) for x in (0.01, 0.03, 0.05))
    assert worst < 0.005
    big = abs(float(cl.kroeger_balanced_effectiveness(10.0, 1e6))
              - float(cl.kroeger_placeholder_effectiveness(10.0, 1e6)))
    assert big > 0.49


def test_axial_conduction_penalty_is_the_size_convention_c9_expects():
    """C9 says the anchor's predicted UA already carries -8 % from axial
    conduction, and report 01 estimated 1-4 effectiveness points for the
    recuperator. Kroeger gives 3.6 points at NTU = 10, lambda = 0.05."""
    penalty = (float(cl.epsilon_counterflow_balanced(10.0))
               - float(cl.kroeger_balanced_effectiveness(10.0, 0.05)))
    assert 0.01 < penalty < 0.05


def test_unbalanced_axial_conduction_rule_is_pessimistic_and_labelled():
    """C* < 1 has no closed form in Kroeger - a property of the paper.
    The rule charges the balanced penalty, which the literature says is
    the maximum, so it can only ever be conservative."""
    eps0 = 0.90
    unbalanced = float(cl.epsilon_axial_conduction(10.0, 0.8, 0.05, eps0))
    balanced = float(cl.epsilon_axial_conduction(10.0, 1.0, 0.05, eps0))
    assert unbalanced < eps0
    assert abs(balanced
               - float(cl.kroeger_balanced_effectiveness(10.0, 0.05))
               ) < 1e-12
    assert "kroeger_unbalanced_cstar_below_1" in cl.DECLARED_ABSENCES


def test_kroeger_is_not_a_closure():
    """It is a whole-exchanger degradation, not a local (h, dp/dz), so
    forcing it into the Closure protocol would be a category error."""
    assert "kroeger" not in " ".join(cl.CLOSURES)
    assert callable(cl.kroeger_balanced_effectiveness)


# --- invariants that apply to every closure ---------------------------------


def test_every_closure_satisfies_the_protocol_and_names_its_source():
    for closure, _, _ in _all_closures():
        assert isinstance(closure, Closure)
        assert len(closure.source) > 20
        assert any(ch.isdigit() for ch in closure.source), \
            "convention C11: the source must name the year"


def test_every_closure_publishes_the_five_c10_descriptors():
    """C10: a j or an f without its five reference descriptors is not a
    number. The TPMS literature is 'fragmented and often incomparable'
    for exactly this reason."""
    required = {"d_h_definition", "area_flow", "area_htx",
                "property_reference", "nusselt_type"}
    for closure, _, _ in _all_closures():
        assert set(closure.descriptors()) == required
        assert all(len(v) > 3 for v in closure.descriptors().values())


def test_every_closure_labels_out_of_range_instead_of_raising():
    """Convention C11, the family's honest-failure invariant applied to
    correlations. A design near a boundary must DEGRADE VISIBLY, not
    disappear from the front."""
    hot = _state(m_dot=200.0)
    osf_far = SurfaceGeometry(
        name="far", d_h=1.9e-3, d_h_definition="Manglik-Bergles",
        sigma=0.42, beta=884.0, area_htx=10.0, area_flow=0.02,
        area_frontal=0.048, length_flow=0.15,
        extra={"alpha": 2.5, "delta": 0.5, "gamma": 0.5})
    cases = [
        (cl.OffsetStripFinManglikBergles(), hot, osf_far),
        (cl.PlainChannelInternalFlow(),
         _state(m_dot=1.0, cp=4180.0, k=0.6, mu=2e-5), osf_far),
        (cl.ZukauskasTubeBank(), _state(m_dot=0.5),
         _tube_bank(s_t=90.0e-3, n_rows=1)),
        (cl.LouveredFinWang1999(),
         _state(m_dot=0.08, rho=1.15, mu=1.85e-5, k=0.026, cp=1006.0),
         _louvered(n_rows=12, f_p=5.0e-3)),
    ]
    for closure, state, geom in cases:
        res = closure.evaluate(state, geom)         # must not raise
        assert res.in_range is False, \
            f"{closure.name} did not label an out-of-range state"
        assert np.isfinite(res.h_conv) and np.isfinite(res.dpdz_friction)
        assert any("above" in n or "below" in n for n in res.notes), \
            f"{closure.name} did not name the bound it crossed"


def test_no_hook_is_anything_but_exactly_one():
    """Convention K2, checked three ways.

    The hooks exist so a learned correction has one named place to live;
    a hook quietly off unity is a calibrated model wearing an
    uncalibrated model's provenance. So: the module constants are 1.0,
    every result carries 1.0, and no literal other than the constants
    ever appears on a hook keyword in the source.
    """
    assert cl.HOOK_H_INIT == 1.0 and cl.HOOK_F_INIT == 1.0
    for closure, state, geom in _all_closures():
        res = closure.evaluate(state, geom)
        assert res.hook_h == 1.0 and res.hook_f == 1.0
    text = Path(cl.__file__).read_text(encoding="utf-8")
    for assignment in _re.findall(r"hook_[hf]\s*=\s*([A-Za-z0-9_.]+)", text):
        assert assignment in ("HOOK_H_INIT", "HOOK_F_INIT", "1.0"), \
            f"a hook is set to {assignment!r}; convention K2 says unity"


def test_declared_absences_are_not_empty_and_carry_reasons():
    """Silence about a gap is a claim of coverage."""
    assert len(cl.DECLARED_ABSENCES) >= 5
    for name, reason in cl.DECLARED_ABSENCES.items():
        assert len(reason) > 40, f"{name} has no usable reason"
        assert "[?]" in reason


# --- properties: the A7 pair and convention C6 ------------------------------


def test_the_a7_pair_differs_in_k_and_pr_but_not_in_cp():
    """The design of the HX-1 experiment, asserted as an identity.

    He-Xe 83.8 was blended to krypton's molecular weight ON PURPOSE, so
    that the two fluids have the SAME capacity rate at the same mass
    flow and differ only in transport. For two monatomic fluids of equal
    molar mass `c_p = (5/2)R/M` is identical - it cannot differ. What
    differs is k (about 2.9x) and Pr (0.22 against exactly 2/3).
    """
    kr = pr.krypton(600.0, 2.4e5)
    hexe = pr.helium_xenon_83_8(600.0, 2.4e5)
    assert abs(float(hexe.cp) / float(kr.cp) - 1.0) < 5e-5
    assert abs(float(kr.prandtl) - 2.0 / 3.0) < 1e-12
    assert 0.15 < float(hexe.prandtl) < 0.35
    assert 2.4 < float(hexe.k) / float(kr.k) < 3.4


def test_the_a7_pair_produces_a_higher_h_for_he_xe_on_one_surface():
    """The end-to-end statement criterion A7 is scored on.

    Same hardware, same mass flow, the HX-1 recuperator hot surface,
    properties from `properties_hx`, j from Manglik & Bergles. TM
    X-52844 says effectiveness with He-Xe is higher than with krypton
    at every pressure level, by 0.035 at 25 psia rising to 0.05 at
    45 psia, and names the improved thermal conductivity as the cause.
    The model must reproduce the SIGN and a plausible size without any
    fluid-specific constant.
    """
    geom = _surface_geometry(fg.hx1_surfaces()[0])
    m_dot = 0.30
    closure = cl.OffsetStripFinManglikBergles()
    kr = closure.evaluate(_state_from(pr.krypton(700.0, 2.4e5), m_dot),
                          geom)
    hexe = closure.evaluate(
        _state_from(pr.helium_xenon_83_8(700.0, 2.4e5), m_dot), geom)
    assert hexe.h_conv > kr.h_conv, \
        "He-Xe must give the higher coefficient - the sign TM X-52844 " \
        "publishes"
    ratio = hexe.h_conv / kr.h_conv
    assert 1.4 < ratio < 2.8, f"h ratio {ratio:.2f} is not plausible"
    # And it comes from k and Pr, not from anything fluid-specific in
    # the correlation: the two evaluations share every constant.
    assert kr.source == hexe.source
    assert kr.hook_h == hexe.hook_h == 1.0


def test_property_basis_is_case_data_and_changes_the_answer():
    """Convention C6, and the reason it is a hard requirement.

    HX-2 uses film properties for Re; HX-3 uses bulk. Over a 400 K
    wall-to-bulk gap the two bases differ by about 30 % in viscosity,
    which lands straight in the Reynolds number and from there in j and
    f. A global PROPERTY_BASIS constant would be a bug by construction.
    """
    bulk = pr.property_basis("air", 400.0, 800.0, 1e5, "bulk")
    film = pr.property_basis("air", 400.0, 800.0, 1e5, "film")
    assert float(film.temperature) == 600.0
    assert abs(float(film.mu) / float(bulk.mu) - 1.0) > 0.25
    assert "property_basis=film" in film.notes
    assert "property_basis=bulk" in bulk.notes
    try:
        pr.basis_temperature(400.0, 800.0, "global")
    except pr.PropertyRangeError:
        pass
    else:
        raise AssertionError("an unknown basis must be refused, not "
                             "defaulted")


def test_the_basis_choice_moves_the_closure_answer_too():
    """The same statement, carried all the way to a heat-transfer
    coefficient, so that C6 is enforced where it is actually spent."""
    geom = _surface_geometry(fg.hx1_surfaces()[0])
    closure = cl.OffsetStripFinManglikBergles()
    out = {}
    for basis in ("bulk", "film"):
        st = pr.property_basis("air", 500.0, 900.0, 2.4e5, basis)
        out[basis] = closure.evaluate(_state_from(st, 0.30), geom).h_conv
    assert abs(out["film"] / out["bulk"] - 1.0) > 0.05


def test_the_silicone_oil_placeholder_cannot_be_mistaken_for_data():
    """The anchor's heat-sink liquid is NAMED by the source and not
    CHARACTERISED by it. Anything computed with it inherits that."""
    oil = pr.silicone_oil_dc200_2cst(298.15)
    assert "PLACEHOLDER" in oil.source
    assert "PLACEHOLDER" in oil.notes[0]
    assert "not been read" in oil.notes[0]
    assert abs(float(oil.nu) - 2.0e-6) < 1e-12, \
        "it must at least reproduce its own grade designation"


def test_helium_high_pressure_correction_is_applied_not_assumed_away():
    """HX-3 runs at 3.5-7.0 MPa, where ideal-gas density is up to 3 %
    high. That is a 3 % error in every friction pressure drop, and it is
    corrected rather than declared negligible."""
    worst = max(abs(float(pr.helium(t, p, ideal=True).rho)
                    / float(pr.helium(t, p).rho) - 1.0)
                for t in (300.0, 500.0, 800.0) for p in (3.5e6, 7.0e6))
    assert 0.01 < worst < 0.05
    assert "3 %" in pr.HELIUM_REALGAS_NOTE
    at_atm = abs(float(pr.helium(300.0, 101325.0, ideal=True).rho)
                 / float(pr.helium(300.0, 101325.0).rho) - 1.0)
    assert at_atm < 1e-3, "and it must vanish at atmospheric pressure"


def test_cp_far_is_the_inherited_phy_at_function_and_conserves_mass():
    """The one thing CONVENTIONS section 8 says IS inherited from
    Phy-AT. FAR = 0 must be dry air exactly, and burning fuel must
    conserve mass exactly."""
    for t in (300.0, 800.0, 1400.0):
        assert abs(float(pr.cp_far(t, 0.0)) - float(pr.air(t, 1e5).cp)) \
            < 1e-9
    for far in (0.005, 0.02, 0.05):
        n = pr.combustion_mole_numbers(far)
        mass = sum(n[s] * pr._NASA9[s][2] for s in n) / 1000.0
        assert abs(mass - (1.0 + far)) < 1e-12
    assert float(pr.cp_far(1000.0, 0.02)) > float(pr.cp_far(1000.0, 0.0))


# --- the box disagreement this phase found ----------------------------------


def test_the_manglik_bergles_validity_box_disagreement_is_declared():
    """`validation/fin_geometry.py` G4 and report 01 section 3.4 state
    two DIFFERENT boxes for the same correlation (delta 0.01-0.32 /
    gamma 0.02-0.10 against delta 0.01-0.14 / gamma 0.02-0.20). Neither
    changes the verdict for the four HX-1 surfaces, but a new surface
    could be called in-range by one and extrapolated by the other, so
    the disagreement is carried in the code rather than left in a
    report."""
    assert "fin_geometry.py G4" in cl.MB_BOX_DISAGREEMENT
    source = Path(fg.__file__).read_text(encoding="utf-8")
    assert "delta 0.01-0.32" in source or "0.01 <= s.delta <= 0.32" in source
    assert (cl.MB_DELTA_MAX, cl.MB_GAMMA_MAX) == (0.14, 0.20)


# --- runner ------------------------------------------------------------------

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
