"""QUASAR Phy-HX - closed-form effectiveness-NTU relations and inverses.

Two jobs, one module.

**In F0** this is the instrument that QAs the transcription: an anchor
report publishes flows, inlet and outlet temperatures, an effectiveness
and sometimes a UA, and those are not independent. Recomputing one from
the others is a cross-check the source cannot fake, and it is how the
seven operating points of HX-1 are verified.

**In F1** it becomes the degeneracy oracle V-HX-0. The Phy-HX core is an
enthalpy-marching solver, not an eps-NTU engine (report 04): eps-NTU is
its single-segment, constant-property special case, and the marcher is
asserted bit-exact against these formulas. Building the oracle before the
thing it judges is deliberate.

Conventions in force (docs/CONVENTIONS.md):
  T3  eps is always defined on C_min, and NTU = UA / C_min.
  T4  every eps travels with the C* it was computed at.
  M1  a degenerate request returns a LABELLED infeasibility, never a NaN
      and never a domain exception - the family invariant that g(theta)
      stays finite for degenerate theta.

The crossflow-unmixed relation is an approximation to the Nusselt/Mason
series (error < 1 % for NTU <= 5). Report 01 records a transcription trap
worth repeating here: some documentation prints it WITHOUT the minus sign
inside the inner exponential. The correct form is the one that gives
eps -> 1 as NTU -> infinity, and the sign is pinned by a test.

Usage:
    python validation/eps_ntu.py        # self-test (V-HX-0)
"""

from __future__ import annotations

import math
from typing import NamedTuple

#: Arrangements this module knows. The strings are the vocabulary used by
#: the contract and by the case files.
ARRANGEMENTS = (
    "counterflow",
    "parallel",
    "crossflow_both_unmixed",
    "crossflow_cmax_mixed",      # C_max mixed, C_min unmixed
    "crossflow_cmin_mixed",      # C_min mixed, C_max unmixed
    "crossflow_both_mixed",
    "shell_and_tube_1_2n",       # 1 shell pass, 2n tube passes (TEMA E)
)

#: Below this, C* is treated as zero and every arrangement collapses to
#: the same relation. Chosen well above double-precision noise so the
#: 1/C* branches are never evaluated near their singularity.
CSTAR_EPS = 1e-12


class Inversion(NamedTuple):
    """Result of NTU(eps, C*): a labelled outcome, never a bare NaN."""

    ntu: float
    ok: bool
    eps_max: float
    note: str


def _check(cstar: float, arrangement: str) -> None:
    if arrangement not in ARRANGEMENTS:
        raise ValueError(f"unknown arrangement {arrangement!r}")
    if not (0.0 <= cstar <= 1.0):
        raise ValueError(f"C* must lie in [0, 1], got {cstar!r}")


# --- forward: eps(NTU, C*) ---------------------------------------------------

def effectiveness(ntu: float, cstar: float,
                  arrangement: str = "counterflow") -> float:
    """Effectiveness from NTU and the capacity-rate ratio.

    At C* = 0 every arrangement degenerates to ``1 - exp(-NTU)``; that
    identity is asserted for all seven in the self-test and is the
    cheapest correctness check available for the whole family.
    """
    _check(cstar, arrangement)
    if ntu <= 0.0:
        return 0.0
    if not math.isfinite(ntu):
        return eps_max(cstar, arrangement)

    # C* = 0: pure phase change. One relation for every arrangement.
    if cstar < CSTAR_EPS:
        return -math.expm1(-ntu)

    if arrangement == "counterflow":
        if abs(1.0 - cstar) < 1e-10:
            return ntu / (1.0 + ntu)
        d = ntu * (1.0 - cstar)
        # -expm1(-d) = 1 - exp(-d), accurate for small d
        return -math.expm1(-d) / (1.0 - cstar * math.exp(-d))

    if arrangement == "parallel":
        s = 1.0 + cstar
        return -math.expm1(-ntu * s) / s

    if arrangement == "crossflow_both_unmixed":
        # eps = 1 - exp{ (1/C*) NTU^0.22 [exp(-C* NTU^0.78) - 1] }
        # The minus sign inside the inner exponential is the trap.
        inner = math.expm1(-cstar * ntu**0.78) / cstar
        return -math.expm1(ntu**0.22 * inner)

    if arrangement == "crossflow_cmax_mixed":
        # eps = (1/C*) { 1 - exp[ -C* (1 - exp(-NTU)) ] }
        return -math.expm1(cstar * math.expm1(-ntu)) / cstar

    if arrangement == "crossflow_cmin_mixed":
        # eps = 1 - exp{ -(1/C*) [ 1 - exp(-C* NTU) ] }
        return -math.expm1(math.expm1(-cstar * ntu) / cstar)

    if arrangement == "crossflow_both_mixed":
        a = -math.expm1(-ntu)               # 1 - exp(-NTU)
        b = -math.expm1(-cstar * ntu)       # 1 - exp(-C* NTU)
        return 1.0 / (1.0 / a + cstar / b - 1.0 / ntu)

    # shell_and_tube_1_2n
    r = math.sqrt(1.0 + cstar * cstar)
    x = ntu * r
    # (1 + e^-x)/(1 - e^-x) = coth(x/2), written the stable way
    coth = 1.0 / math.tanh(0.5 * x)
    return 2.0 / (1.0 + cstar + r * coth)


def _both_mixed_peak(cstar: float) -> tuple[float, float]:
    """Locate the maximum of the both-fluids-mixed crossflow relation.

    Both-mixed crossflow is the one arrangement in the set whose
    effectiveness is **not monotone in NTU**: it rises to a maximum and
    then falls back towards 1/(1+C*). Adding area past the peak makes
    the exchanger worse, because with both streams mixed the extra area
    works against an outlet temperature that mixing has already spoiled.

    That is a real property of the arrangement, not an artefact, and it
    has two consequences this module has to honour: the ceiling is the
    PEAK and not the limit, and the inverse has two roots below it.

    Returns ``(ntu_peak, eps_peak)``. Golden-section on a unimodal
    function; no SciPy (core invariant U3).
    """
    if cstar < CSTAR_EPS:
        return math.inf, 1.0
    lo, hi = 1e-6, 1e4
    inv_phi = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = lo, hi
    c = b - inv_phi * (b - a)
    d = a + inv_phi * (b - a)
    fc = effectiveness(c, cstar, "crossflow_both_mixed")
    fd = effectiveness(d, cstar, "crossflow_both_mixed")
    for _ in range(300):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - inv_phi * (b - a)
            fc = effectiveness(c, cstar, "crossflow_both_mixed")
        else:
            a, c, fc = c, d, fd
            d = a + inv_phi * (b - a)
            fd = effectiveness(d, cstar, "crossflow_both_mixed")
        if b - a < 1e-10 * max(1.0, b):
            break
    ntu_peak = 0.5 * (a + b)
    return ntu_peak, effectiveness(ntu_peak, cstar, "crossflow_both_mixed")


def eps_max(cstar: float, arrangement: str = "counterflow") -> float:
    """The highest effectiveness the arrangement can reach, ever.

    This is the SUPREMUM over NTU, which for six of the seven
    arrangements is the NTU -> infinity limit and for both-mixed
    crossflow is an interior maximum (see :func:`_both_mixed_peak`).
    Computing it explicitly is what lets an impossible request be
    answered as a design fact instead of being discovered by a solver
    that fails to converge.
    """
    _check(cstar, arrangement)
    if cstar < CSTAR_EPS:
        return 1.0
    if arrangement in ("counterflow", "crossflow_both_unmixed"):
        return 1.0
    if arrangement == "parallel":
        return 1.0 / (1.0 + cstar)
    if arrangement == "crossflow_both_mixed":
        return _both_mixed_peak(cstar)[1]
    if arrangement == "crossflow_cmax_mixed":
        return -math.expm1(-cstar) / cstar
    if arrangement == "crossflow_cmin_mixed":
        return -math.expm1(-1.0 / cstar)
    # shell_and_tube_1_2n: coth -> 1 as NTU -> infinity
    r = math.sqrt(1.0 + cstar * cstar)
    return 2.0 / (1.0 + cstar + r)


# --- inverse: NTU(eps, C*) ---------------------------------------------------

def ntu_from_effectiveness(eps: float, cstar: float,
                           arrangement: str = "counterflow") -> Inversion:
    """NTU required for a target effectiveness.

    Returns a labelled :class:`Inversion`. Asking for more effectiveness
    than the arrangement can deliver is a *design* answer ("this flow
    arrangement cannot do that"), not a numerical failure, so it comes
    back with ``ok=False`` and the ceiling that was violated.
    """
    _check(cstar, arrangement)
    ceiling = eps_max(cstar, arrangement)

    if eps <= 0.0:
        return Inversion(0.0, True, ceiling, "eps <= 0: no exchanger needed")
    if eps >= ceiling:
        return Inversion(
            math.inf, False, ceiling,
            f"eps {eps:.4f} is at or above the {arrangement} ceiling "
            f"{ceiling:.4f} at C*={cstar:.3f}")

    if cstar < CSTAR_EPS:
        return Inversion(-math.log1p(-eps), True, ceiling, "")

    if arrangement == "counterflow":
        if abs(1.0 - cstar) < 1e-10:
            return Inversion(eps / (1.0 - eps), True, ceiling, "")
        ntu = math.log((eps - 1.0) / (eps * cstar - 1.0)) / (cstar - 1.0)
        return Inversion(ntu, True, ceiling, "")

    if arrangement == "parallel":
        s = 1.0 + cstar
        return Inversion(-math.log1p(-eps * s) / s, True, ceiling, "")

    if arrangement == "crossflow_cmax_mixed":
        return Inversion(-math.log1p(math.log1p(-eps * cstar) / cstar),
                         True, ceiling, "")

    if arrangement == "crossflow_cmin_mixed":
        return Inversion(-math.log1p(cstar * math.log1p(-eps)) / cstar,
                         True, ceiling, "")

    if arrangement == "shell_and_tube_1_2n":
        r = math.sqrt(1.0 + cstar * cstar)
        e = (2.0 / eps - (1.0 + cstar)) / r
        return Inversion(-math.log((e - 1.0) / (e + 1.0)) / r,
                         True, ceiling, "")

    # crossflow_both_unmixed and crossflow_both_mixed have no closed
    # inverse, so they are bisected. Bisection - unlike Newton - cannot
    # leave its bracket, which matters more than speed here.
    if arrangement == "crossflow_both_mixed":
        # Not monotone: bracket up to the peak and return the SMALLER of
        # the two roots, which is the one an engineer wants (less area
        # for the same duty). The larger root is real but is a worse
        # exchanger, so its existence is reported, not returned.
        ntu_peak, _ = _both_mixed_peak(cstar)
        inv = _bisect(eps, cstar, arrangement, ceiling, 1e-9, ntu_peak)
        return inv._replace(
            note=("a second, larger NTU gives the same effectiveness with "
                  "more area; the smaller root is returned"))
    return _bisect(eps, cstar, arrangement, ceiling, 1e-9, None)


def _bisect(eps: float, cstar: float, arrangement: str, ceiling: float,
            lo: float, hi: float | None, tol: float = 1e-13,
            max_iter: int = 300) -> Inversion:
    if hi is None:
        hi = 1.0
        while effectiveness(hi, cstar, arrangement) < eps:
            hi *= 2.0
            if hi > 1e4:
                return Inversion(math.inf, False, ceiling,
                                 "no NTU below 1e4 reaches this "
                                 "effectiveness")
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        if effectiveness(mid, cstar, arrangement) < eps:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol * max(1.0, hi):
            break
    return Inversion(0.5 * (lo + hi), True, ceiling, "")


# --- the F0 instrument: cross-checking a transcribed operating point ---------

class IdentityCheck(NamedTuple):
    """One eps <-> UA consistency check on a transcribed data point."""

    eps_from_temperatures: float
    eps_published: float
    cstar: float
    ntu: float
    ua: float
    ua_published: float
    residual_eps: float
    residual_ua: float
    ok: bool
    note: str


def identity_check(c_hot: float, c_cold: float, t_hot_in: float,
                   t_cold_in: float, t_hot_out: float | None = None,
                   t_cold_out: float | None = None,
                   eps_published: float | None = None,
                   ua_published: float | None = None,
                   arrangement: str = "counterflow",
                   tol_eps: float = 0.01,
                   tol_ua: float = 0.05) -> IdentityCheck:
    """Cross-check the quantities a source publishes about one point.

    Flows, terminal temperatures, effectiveness and UA are not four
    independent numbers: any three fix the fourth. Recomputing the
    redundant one is transcription QA of the kind convention M3 demands -
    a second reading that the source cannot fake - and it is what the F0
    gate means by "the seven operating points with the eps-UA identity
    verified".

    All arguments are SI. ``c_hot`` and ``c_cold`` are capacity rates
    (W/K). Returns the comparison; it never raises on disagreement,
    because a disagreement is a finding to report, not a crash.
    """
    c_min, c_max = min(c_hot, c_cold), max(c_hot, c_cold)
    if c_min <= 0.0:
        raise ValueError("capacity rates must be positive")
    cstar = c_min / c_max
    dt_max = t_hot_in - t_cold_in
    if dt_max <= 0.0:
        raise ValueError("hot inlet must be above cold inlet (convention S2)")

    # Duty from whichever outlet the source published.
    if t_hot_out is not None:
        q = c_hot * (t_hot_in - t_hot_out)
    elif t_cold_out is not None:
        q = c_cold * (t_cold_out - t_cold_in)
    else:
        q = float("nan")
    eps_t = q / (c_min * dt_max) if q == q else float("nan")

    eps_use = eps_t if eps_t == eps_t else (eps_published or float("nan"))
    inv = ntu_from_effectiveness(eps_use, cstar, arrangement)
    ua = inv.ntu * c_min

    r_eps = (abs(eps_t - eps_published)
             if (eps_published is not None and eps_t == eps_t)
             else float("nan"))
    r_ua = (abs(ua / ua_published - 1.0)
            if (ua_published not in (None, 0.0) and math.isfinite(ua))
            else float("nan"))

    ok = inv.ok
    notes = [inv.note] if inv.note else []
    if r_eps == r_eps and r_eps > tol_eps:
        ok = False
        notes.append(f"eps from temperatures differs from published by "
                     f"{r_eps:.4f} (tol {tol_eps})")
    if r_ua == r_ua and r_ua > tol_ua:
        ok = False
        notes.append(f"UA differs from published by {100 * r_ua:.2f} % "
                     f"(tol {100 * tol_ua:.0f} %)")

    return IdentityCheck(eps_t, eps_published if eps_published is not None
                         else float("nan"), cstar, inv.ntu, ua,
                         ua_published if ua_published is not None
                         else float("nan"), r_eps, r_ua, ok, "; ".join(notes))


# --- self-test (V-HX-0) ------------------------------------------------------

def _close(a: float, b: float, tol: float = 1e-12) -> bool:
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))

    grid_ntu = [0.05, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0]
    grid_cs = [0.0, 0.05, 0.2, 0.5, 0.8, 0.95, 1.0]

    # V0 - the universal degeneracy. At C* = 0 every arrangement is the
    # same relation. This one identity exercises all seven algebraic
    # branches at once, and a sign slip in any of them breaks it.
    worst = 0.0
    for arr in ARRANGEMENTS:
        for ntu in grid_ntu:
            worst = max(worst, abs(effectiveness(ntu, 0.0, arr)
                                   - (-math.expm1(-ntu))))
    chk(f"V0 every arrangement -> 1-exp(-NTU) at C*=0 (max dev {worst:.1e})",
        worst < 1e-12)

    # V0b - the same limit approached rather than taken. Catches a branch
    # that is right AT zero and wrong near it (the 1/C* terms).
    worst = 0.0
    for arr in ARRANGEMENTS:
        for ntu in grid_ntu:
            worst = max(worst, abs(effectiveness(ntu, 1e-9, arr)
                                   - (-math.expm1(-ntu))))
    chk(f"V0b limit is continuous at small C* (max dev {worst:.1e})",
        worst < 1e-7)

    # V1 - bounds, and monotonicity for the six arrangements that have
    # it. Both-mixed crossflow is deliberately excluded here and pinned
    # in V1b instead.
    monotone = [a for a in ARRANGEMENTS if a != "crossflow_both_mixed"]
    ok_bounds = ok_mono = True
    for arr in ARRANGEMENTS:
        for cs in grid_cs:
            prev = -1.0
            for ntu in grid_ntu:
                e = effectiveness(ntu, cs, arr)
                ok_bounds &= 0.0 <= e <= 1.0 + 1e-15
                if arr in monotone:
                    ok_mono &= e >= prev - 1e-15
                prev = e
    chk("V1 eps stays in [0,1] for all seven arrangements", ok_bounds)
    chk("V1 eps is non-decreasing in NTU (six monotone arrangements)",
        ok_mono)

    # V1b - the exception, asserted as a PROPERTY rather than tolerated.
    # Both-mixed crossflow peaks and then declines: past the peak, extra
    # area makes the exchanger worse. If a future edit "fixes" this into
    # monotonicity, the relation has been broken and this fails.
    n_pk, e_pk = _both_mixed_peak(0.8)
    chk(f"V1b both-mixed crossflow peaks at NTU={n_pk:.3f} "
        f"(eps={e_pk:.5f}) and then declines",
        1.0 < n_pk < 20.0
        and effectiveness(3 * n_pk, 0.8, "crossflow_both_mixed") < e_pk - 1e-4
        and e_pk > 1.0 / 1.8)
    chk("V1b the peak, not the NTU->inf limit, is the ceiling",
        _close(eps_max(0.8, "crossflow_both_mixed"), e_pk, 1e-9)
        and eps_max(0.8, "crossflow_both_mixed") > 1.0 / 1.8)

    # V2 - nothing ever exceeds its ceiling, and the six monotone
    # arrangements actually approach theirs.
    ok_ceiling = ok_approach = True
    for arr in ARRANGEMENTS:
        for cs in grid_cs:
            ceil = eps_max(cs, arr)
            for ntu in grid_ntu + [100.0, 500.0]:
                ok_ceiling &= effectiveness(ntu, cs, arr) <= ceil + 1e-9
            # The crossflow fit saturates far too slowly to be included
            # here; it gets its own check, V2c.
            if arr in monotone and arr != "crossflow_both_unmixed":
                ok_approach &= effectiveness(5000.0, cs, arr) > ceil - 1e-3
    chk("V2 eps never exceeds eps_max, any arrangement", ok_ceiling)
    chk("V2b the monotone closed forms reach their ceiling by NTU 5000",
        ok_approach)

    # V2d - balanced counterflow approaches unity ALGEBRAICALLY, as
    # 1 - 1/NTU, not exponentially like every unbalanced case. That is
    # the regime a recuperator actually lives in (C* near 1, high NTU),
    # and it is why the last points of effectiveness there cost area
    # without limit - the design fact behind convention T2.
    ok_alg = all(_close(effectiveness(n, 1.0, "counterflow"), n / (1.0 + n))
                 for n in (10.0, 100.0, 1000.0, 5000.0))
    chk(f"V2d balanced counterflow is exactly NTU/(1+NTU): "
        f"{effectiveness(500.0, 1.0, 'counterflow'):.6f} at NTU 500 "
        f"[algebraic tail, not exponential]", ok_alg)

    # V2c - the crossflow fit is the exception, and by a wide margin.
    # Its exponent grows only as NTU^0.22/C*, so at C* = 1 it still
    # reads 0.980 at NTU 500 and needs NTU ~ 1e4 to pass 0.999. Nobody
    # builds a crossflow exchanger there, which is why the fit is
    # acceptable - but a test that assumed saturation would fail for the
    # wrong reason, so the behaviour is recorded instead.
    slow = [effectiveness(n, 1.0, "crossflow_both_unmixed")
            for n in (500.0, 1e4, 1e6)]
    chk(f"V2c crossflow fit saturates slowly at C*=1: "
        f"{slow[0]:.4f} at NTU 500, {slow[1]:.4f} at 1e4, "
        f"{slow[2]:.6f} at 1e6",
        slow[0] < 0.985 < slow[1] < slow[2] < 1.0 + 1e-12)

    # V3 - THE TRANSCRIPTION TRAP. With the sign flipped, the inner
    # bracket grows instead of saturating and eps runs off to -inf. The
    # approach to 1 is genuinely slow (the exponent grows only as
    # NTU^0.22), so the test is placed where the formula has committed.
    e_big = effectiveness(500.0, 0.5, "crossflow_both_unmixed")
    chk(f"V3 crossflow -> 1 at large NTU (got {e_big:.6f}) [sign trap]",
        0.999 < e_big <= 1.0)

    # V4 - physical ordering: counterflow best, parallel worst,
    # crossflow between. Asserted for NTU >= 1; see V4c for what the
    # approximation does below that.
    ok_order = True
    for cs in [0.2, 0.5, 0.8, 1.0]:
        for ntu in [1.0, 2.0, 5.0]:
            cf = effectiveness(ntu, cs, "counterflow")
            pf = effectiveness(ntu, cs, "parallel")
            xf = effectiveness(ntu, cs, "crossflow_both_unmixed")
            xm = effectiveness(ntu, cs, "crossflow_both_mixed")
            ok_order &= pf < xf < cf and pf <= xm < cf
    chk("V4 parallel < crossflow < counterflow for NTU >= 1", ok_order)

    # V4c - a LIMITATION of the crossflow fit, measured and bounded
    # rather than hidden. At low NTU and high C* the approximation dips
    # marginally below parallel flow, which is physically impossible.
    # It is tiny, but the optimizer must never be allowed to choose an
    # arrangement in that corner on the strength of it.
    worst_dip, where = 0.0, ""
    for cs in [0.6, 0.8, 0.95, 1.0]:
        for ntu in [0.05, 0.1, 0.2, 0.5, 0.9]:
            dip = (effectiveness(ntu, cs, "parallel")
                   - effectiveness(ntu, cs, "crossflow_both_unmixed"))
            if dip > worst_dip:
                worst_dip, where = dip, f"C*={cs}, NTU={ntu}"
    chk(f"V4c the crossflow fit dips below parallel by at most "
        f"{worst_dip:.2e} at low NTU ({where}) [known fit artefact]",
        0.0 < worst_dip < 1e-2)

    # V4b - mixing degrades effectiveness. Evaluated for NTU >= 2; see
    # V4e for why not below that, and V4d for the NTU = 1 coincidence.
    ok_mix = True
    for cs in [0.3, 0.6, 0.9]:
        for ntu in [2.0, 3.0, 5.0]:
            un = effectiveness(ntu, cs, "crossflow_both_unmixed")
            m1 = effectiveness(ntu, cs, "crossflow_cmax_mixed")
            m2 = effectiveness(ntu, cs, "crossflow_cmin_mixed")
            bm = effectiveness(ntu, cs, "crossflow_both_mixed")
            ok_mix &= un > m1 > bm and un > m2 > bm
    chk("V4b mixing lowers effectiveness (unmixed > one mixed > both)",
        ok_mix)

    # V4d - at NTU = 1 the crossflow fit coincides EXACTLY with the
    # C_min-mixed closed form, because NTU^0.22 and NTU^0.78 both become
    # 1 there. That identity holds only if the two exponents sum to one,
    # so this single check pins both of them: a typo turning 0.22 into
    # 0.25 breaks it immediately.
    worst_id = max(abs(effectiveness(1.0, cs, "crossflow_both_unmixed")
                       - effectiveness(1.0, cs, "crossflow_cmin_mixed"))
                   for cs in [0.1, 0.3, 0.5, 0.7, 0.9, 1.0])
    chk(f"V4d exponents sum to 1: the two forms coincide at NTU=1 "
        f"(max dev {worst_id:.1e})", worst_id < 1e-15)

    # V4e - THE LIMIT OF WHAT L0 CAN DECIDE, measured. At NTU = 0.5 the
    # crossflow fit sits BELOW all three mixed forms, which is
    # physically impossible: mixing cannot help. The cause is that the
    # fit's own error there is larger than the real spread between
    # arrangements. Consequence for F1, and the reason this is a test
    # and not a comment: below NTU ~ 1 these closed forms cannot rank
    # flow arrangements, so the optimizer must not be allowed to choose
    # one on that basis.
    spread, err = 0.0, 0.0
    for cs in [0.3, 0.6, 0.9]:
        un = effectiveness(0.5, cs, "crossflow_both_unmixed")
        m2 = effectiveness(0.5, cs, "crossflow_cmin_mixed")
        bm = effectiveness(0.5, cs, "crossflow_both_mixed")
        spread = max(spread, abs(m2 - bm))     # real physical difference
        err = max(err, m2 - un)                # impossible inversion
    chk(f"V4e at NTU=0.5 the fit error ({err:.2e}) exceeds the spread "
        f"between arrangements ({spread:.2e}): L0 cannot rank them there",
        err > spread > 0.0)

    # V5 - counterflow at C*=1 matches its own limit form from both
    # sides. This is the branch a naive implementation divides by zero on.
    chk("V5 counterflow C*=1 equals NTU/(1+NTU)",
        _close(effectiveness(4.0, 1.0, "counterflow"), 4.0 / 5.0))
    near = effectiveness(4.0, 1.0 - 1e-9, "counterflow")
    chk(f"V5b counterflow is continuous into C*=1 (dev {abs(near-0.8):.1e})",
        abs(near - 0.8) < 1e-7)

    # V6 - round trip through the inverse, for every arrangement,
    # including the two that must be inverted numerically. Saturated
    # points are excluded on purpose: once eps sits within 1e-6 of the
    # ceiling it no longer carries information about NTU, and inverting
    # it is ill-conditioned in the data, not wrong in the code. V6b
    # states that fact rather than leaving it implicit.
    worst_rt, worst_arr = 0.0, ""
    n_skipped = 0
    for arr in ARRANGEMENTS:
        for cs in grid_cs:
            ceil = eps_max(cs, arr)
            for ntu in grid_ntu:
                if arr == "crossflow_both_mixed" and ntu > _both_mixed_peak(
                        cs)[0]:
                    n_skipped += 1        # past the peak: the other root
                    continue
                e = effectiveness(ntu, cs, arr)
                if 1.0 - e / ceil < 1e-6:
                    n_skipped += 1
                    continue
                inv = ntu_from_effectiveness(e, cs, arr)
                if not inv.ok:
                    continue
                dev = abs(inv.ntu - ntu) / max(1.0, ntu)
                if dev > worst_rt:
                    worst_rt, worst_arr = dev, f"{arr} C*={cs} NTU={ntu}"
    chk(f"V6 NTU -> eps -> NTU round trip (worst {worst_rt:.2e} at "
        f"{worst_arr}; {n_skipped} saturated points skipped)",
        worst_rt < 1e-8)

    # V6b - the saturation itself, stated as a number. At C* = 0.8 a
    # parallel-flow exchanger is within double-precision of its ceiling
    # by NTU 20, so no inverse can recover the NTU. This is the same
    # conditioning argument that makes UA, not eps, the validation
    # magnitude (convention T1).
    e_sat = effectiveness(20.0, 0.8, "parallel")
    chk(f"V6b parallel at C*=0.8 is saturated by NTU 20 "
        f"(eps={e_sat:.12f}, ceiling={1/1.8:.12f}): NTU is unrecoverable",
        abs(e_sat - 1.0 / 1.8) < 1e-12)

    # V7 - an impossible request is LABELLED, not raised and not NaN
    # (family invariant: g stays finite for degenerate theta).
    inv = ntu_from_effectiveness(0.95, 0.9, "parallel")
    chk("V7 over-ceiling request returns ok=False with the ceiling",
        (not inv.ok) and math.isinf(inv.ntu)
        and _close(inv.eps_max, 1.0 / 1.9) and "ceiling" in inv.note)
    inv = ntu_from_effectiveness(0.5, 0.0, "counterflow")
    chk("V7b feasible request is clean", inv.ok and inv.ntu > 0)

    # V8 - the F0 instrument on a synthetic point built to be exact:
    # given the capacities and a chosen NTU, the temperatures follow, and
    # identity_check must recover the same UA it was built from.
    c_h, c_c = 1000.0, 1100.0
    c_min, cstar = 1000.0, 1000.0 / 1100.0
    ntu_true = 3.0
    ua_true = ntu_true * c_min
    eps_true = effectiveness(ntu_true, cstar, "counterflow")
    t_h1, t_c1 = 900.0, 500.0
    q = eps_true * c_min * (t_h1 - t_c1)
    ic = identity_check(c_h, c_c, t_h1, t_c1, t_hot_out=t_h1 - q / c_h,
                        eps_published=eps_true, ua_published=ua_true)
    chk(f"V8 identity_check recovers UA (residual {ic.residual_ua:.2e})",
        ic.ok and ic.residual_ua < 1e-10 and ic.residual_eps < 1e-12)

    # V8b - and it FLAGS a disagreement instead of smoothing it over,
    # which is the only reason it is worth running on transcribed data.
    ic_bad = identity_check(c_h, c_c, t_h1, t_c1, t_hot_out=t_h1 - q / c_h,
                            eps_published=eps_true, ua_published=1.3 * ua_true)
    chk("V8b identity_check reports a 30 % UA disagreement",
        (not ic_bad.ok) and ic_bad.residual_ua > 0.2)

    # V9 - the sensitivity that orders this whole campaign: at high NTU,
    # effectiveness stops discriminating. Convention T1 rests on it.
    e16 = effectiveness(16.0, 0.95, "counterflow")
    e14 = effectiveness(16.0 * 0.86, 0.95, "counterflow")
    chk(f"V9 a -14 % UA error moves eps by only "
        f"{100 * (e16 - e14):.2f} points at NTU 16 [why UA is primary]",
        (e16 - e14) < 0.02)

    failed = [n for n, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\neps_ntu.py (V-HX-0): {len(checks) - len(failed)} OK / "
          f"{len(checks)} checks")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(selftest())
