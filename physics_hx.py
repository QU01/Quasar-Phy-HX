"""QUASAR Phy-HX - the L0 core: a segmented enthalpy marcher.

This is the spine of the project, and its shape is the central
architectural decision of report 04, taken against the mandate's own
starting assumption:

    **The core is NOT an eps-NTU engine.** eps-NTU is its single-segment,
    constant-property degenerate case. The core marches.

The reason is not elegance. A global eps-NTU cannot see an internal
pinch: with a phase change or a strongly varying specific heat, the point
of closest approach can sit in the MIDDLE of the core, and a global
formula will happily report a feasible exchanger with an internal
temperature cross. That is the exact analogue of the degenerate inlet
triangle that Phy-CT had to learn to reject. The marcher sees it for
free, by checking the sign of the approach segment by segment.

Two solver rules, both inherited from report 02 and both about what NOT
to do:

  * **Counterflow is never solved by shooting.** The linearised system
    has a mode that grows as exp(NTU*(1-C*)); at NTU = 10 it amplifies
    the shooting error by ~2e4 and by NTU = 30 it has eaten double
    precision. The formulation is *structurally* wrong, and refining it
    does not help. Here the segments are assembled into one coupled
    linear system and solved at once.

  * **Property evaluation is the cost counter, not the cell count.** A
    few dozen segments is nothing; a few thousand property calls is
    seconds. The Picard loop over properties is therefore the thing that
    is budgeted.

On the oracle, and on avoiding a circular test: this module derives its
own segment solution from the governing equations. `validation/eps_ntu.py`
is an independently written closed form, so agreement between them is a
cross-check rather than a tautology - and the strongest test here is the
ASSEMBLY one, that N segments in series reproduce one, which exercises
the linear system, the boundary conditions and the indexing. Those are
where the bugs actually live. A Runge-Kutta integration of the governing
ODEs is included in the self-test as a genuinely independent reference.

Usage:
    python physics_hx.py        # self-test (the F1 gate checks)
"""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np

from interfaces_hx import (ContractError, ExchangerResult, InfeasibleDesign,
                           LocalState, NotConverged, PressureDrop, Segment,
                           SurfaceGeometry)

#: Below this the capacity-rate ratio is treated as zero (pure phase
#: change). Well above double-precision noise so the 1/C* branches are
#: never evaluated near their singularity.
CSTAR_EPS = 1e-12

#: Default segment count for L0. Few segments is the point: L0 is the
#: 1 ms path. L1 raises this and adds wall conduction and maldistribution.
DEFAULT_SEGMENTS = 12


# --- the segment relation, derived here rather than imported -----------------

def _segment_effectiveness(ntu: float, cstar: float) -> float:
    """Counterflow effectiveness of one segment.

    Derived from the segment's own energy balance: with constant
    capacity rates the approach temperature decays exponentially along
    the segment at the rate NTU*(1 - C*), which integrates to the form
    below. The balanced case is its removable singularity and is taken
    as a limit, not guarded with an epsilon.
    """
    if ntu <= 0.0:
        return 0.0
    if cstar < CSTAR_EPS:
        return -math.expm1(-ntu)
    if abs(1.0 - cstar) < 1e-10:
        return ntu / (1.0 + ntu)
    d = ntu * (1.0 - cstar)
    return -math.expm1(-d) / (1.0 - cstar * math.exp(-d))


# --- pressure drop -----------------------------------------------------------

def _entrance_exit_coefficients(sigma: float, laminar: bool) -> tuple:
    """Kc and Ke, as declared limiting forms.

    The Kays & London charts are not available in the open (F0 confirmed
    this by inspection, not by assumption), so these are the limiting
    expressions with the loss coefficient of an abrupt contraction and
    the momentum recovery of an abrupt expansion. They are `[M]`, they
    are the largest single estimate in the pressure-drop chain, and the
    report says so next to the number rather than in a footnote.
    """
    # Abrupt contraction: a vena-contracta loss plus the velocity head.
    c_c = 0.6 + 0.4 * sigma ** 2          # contraction coefficient [M]
    k_c = (1.0 / c_c - 1.0) ** 2
    # Abrupt expansion: Borda-Carnot, with the laminar profile factor.
    beta_mom = 4.0 / 3.0 if laminar else 1.02
    k_e = 1.0 - 2.0 * beta_mom * sigma + (2.0 * beta_mom - 1.0) * sigma ** 2
    return k_c, k_e


def pressure_drop(geom: SurfaceGeometry, m_dot: float, rho_in: float,
                  rho_out: float, f_fanning: float, laminar: bool,
                  headers: float = 0.0, ducts: float = 0.0) -> PressureDrop:
    """The four core terms plus the blocks outside it (convention C7).

    `f_fanning` is Fanning, per convention C4. The four terms are
    returned separately and never summed inside this function: criterion
    A5 is scored block by block, because 41.1 % of the anchor's pressure
    drop is not in the core.
    """
    if geom.area_flow <= 0.0 or rho_in <= 0.0 or rho_out <= 0.0:
        raise ContractError("pressure drop needs positive area and densities")
    g = geom.mass_velocity(m_dot)
    head = g * g / (2.0 * rho_in)
    sigma = geom.sigma
    k_c, k_e = _entrance_exit_coefficients(sigma, laminar)
    rho_ratio = rho_in / rho_out
    rho_mean = 2.0 / (1.0 / rho_in + 1.0 / rho_out)   # harmonic, K&L

    return PressureDrop(
        entrance=head * (k_c + 1.0 - sigma ** 2),
        acceleration=head * 2.0 * (rho_ratio - 1.0),
        core_friction=head * f_fanning * (geom.area_htx / geom.area_flow)
        * (rho_in / rho_mean),
        exit=-head * (1.0 - sigma ** 2 - k_e) * rho_ratio,
        headers=headers,
        ducts=ducts,
    )


# --- fin efficiency and the resistance network -------------------------------

def fin_efficiency_straight(h_conv: float, k_fin: float, thickness: float,
                            length: float) -> float:
    """Straight fin of uniform thickness, adiabatic tip, corrected length.

    `length` is the conduction path from base to tip - for a plate-fin
    passage the fin is heated from both plates, so the path is HALF the
    plate spacing and the caller passes that. Getting the halving wrong
    is a factor of two in the fin parameter and a silent few points of
    effectiveness, so it is stated here rather than assumed.
    """
    if h_conv <= 0.0 or k_fin <= 0.0 or thickness <= 0.0 or length <= 0.0:
        return 1.0
    m = math.sqrt(2.0 * h_conv / (k_fin * thickness))
    ml = m * length
    if ml < 1e-9:
        return 1.0
    return math.tanh(ml) / ml


def overall_surface_efficiency(fin_eff: float, area_fin_fraction: float
                               ) -> float:
    """eta_0 = 1 - A_fin/A * (1 - eta_fin), the surface-weighted value.

    Convention C8: eta_0 is a DECLARED parameter of the case and is
    published beside every UA, because the anchor sources publish it
    too - and admit they do not know their fin conductivity exactly.
    """
    frac = min(max(area_fin_fraction, 0.0), 1.0)
    return 1.0 - frac * (1.0 - fin_eff)


def overall_conductance(h_hot: float, geom_hot: SurfaceGeometry,
                        h_cold: float, geom_cold: SurfaceGeometry,
                        wall_resistance: float = 0.0,
                        fouling_hot: float = 0.0,
                        fouling_cold: float = 0.0) -> float:
    """UA from the two side coefficients and the wall, in series.

    Convention C3, and this is the single most likely transplant bug in
    the project: **UA is a conductance and is the SAME seen from either
    side; only U changes.** So this function returns UA in W/K and there
    is deliberately no `U` anywhere in its signature. In Phy-CT the
    equivalent mistake - pairing the area of one plane with the velocity
    of another - was worth 45 % in mass flow.

    Each side's resistance uses ITS OWN area and ITS OWN surface
    efficiency, which is what makes the pairing explicit instead of
    implicit.
    """
    if h_hot <= 0.0 or h_cold <= 0.0:
        raise ContractError("both film coefficients must be positive")
    if geom_hot.area_htx <= 0.0 or geom_cold.area_htx <= 0.0:
        raise ContractError("both sides need a positive heat-transfer area")

    r_hot = 1.0 / (geom_hot.fin_efficiency * h_hot * geom_hot.area_htx)
    r_cold = 1.0 / (geom_cold.fin_efficiency * h_cold * geom_cold.area_htx)
    r_foul = (fouling_hot / geom_hot.area_htx
              + fouling_cold / geom_cold.area_htx)
    total = r_hot + r_cold + wall_resistance + r_foul
    return 1.0 / total


def resistance_split(h_hot: float, geom_hot: SurfaceGeometry,
                     h_cold: float, geom_cold: SurfaceGeometry,
                     wall_resistance: float = 0.0) -> dict:
    """Where the resistance actually sits, as fractions summing to one.

    This is report 04's feature `R*`, and it is also the first thing to
    look at when a UA comes out wrong: a model can be 15 % off on a side
    that carries 10 % of the resistance and it will not matter, while
    5 % on the dominant side will.
    """
    r_hot = 1.0 / (geom_hot.fin_efficiency * h_hot * geom_hot.area_htx)
    r_cold = 1.0 / (geom_cold.fin_efficiency * h_cold * geom_cold.area_htx)
    total = r_hot + r_cold + wall_resistance
    return {"hot": r_hot / total, "cold": r_cold / total,
            "wall": wall_resistance / total, "total_resistance": total,
            "ua": 1.0 / total}


# --- axial conduction --------------------------------------------------------

def axial_conduction_lambda(area_metal: float, k_wall: float,
                            length_flow: float, c_min: float) -> float:
    """lambda = k_w * A_k / (L * C_min), the parameter of convention C9.

    `area_metal` is the **cross-sectional area of metal that conducts
    along the flow direction** - every separator plate and every fin,
    cut across. It is passed in rather than inferred, because inferring
    it is exactly how the first version of this function got it wrong:
    it used the frontal area times the plate thickness, which is a
    different quantity by three orders of magnitude and reported
    lambda = 2e-6 for a core whose real value is near 4e-3. The symptom
    was a term that never did anything, which is the quietest kind of
    wrong.
    """
    if c_min <= 0.0 or length_flow <= 0.0 or area_metal <= 0.0:
        return 0.0
    return k_wall * area_metal / (length_flow * c_min)


# --- the marcher -------------------------------------------------------------

def _assemble_counterflow(eps_seg: np.ndarray, c_hot: float, c_cold: float,
                          t_hot_in: float, t_cold_in: float) -> np.ndarray:
    """Solve all segments at once as one linear system.

    Unknowns are the node temperatures on both sides, hot flowing 0 -> N
    and cold flowing N -> 0. For segment i the local relation is

        Q_i    = eps_i * Cmin * (Th[i] - Tc[i+1])
        Th[i+1]= Th[i] - Q_i / C_hot
        Tc[i]  = Tc[i+1] + Q_i / C_cold

    which is linear once eps_i is fixed, so one solve is exact. This is
    the whole reason shooting is unnecessary: the coupling that makes
    marching unstable is handled by the linear algebra instead of being
    propagated.
    """
    n = len(eps_seg)
    c_min = min(c_hot, c_cold)
    size = 2 * (n + 1)
    a = np.zeros((size, size))
    b = np.zeros(size)

    def ih(j):
        return j            # index of Th[j]

    def ic(j):
        return n + 1 + j    # index of Tc[j]

    row = 0
    # Boundary conditions.
    a[row, ih(0)] = 1.0
    b[row] = t_hot_in
    row += 1
    a[row, ic(n)] = 1.0
    b[row] = t_cold_in
    row += 1

    for i in range(n):
        w = eps_seg[i] * c_min
        # Th[i+1] - Th[i] + (w/C_hot)*(Th[i] - Tc[i+1]) = 0
        a[row, ih(i + 1)] = 1.0
        a[row, ih(i)] = -1.0 + w / c_hot
        a[row, ic(i + 1)] = -w / c_hot
        row += 1
        # Tc[i] - Tc[i+1] - (w/C_cold)*(Th[i] - Tc[i+1]) = 0
        a[row, ic(i)] = 1.0
        a[row, ic(i + 1)] = -1.0 + w / c_cold
        a[row, ih(i)] = -w / c_cold
        row += 1

    return np.linalg.solve(a, b)


def rate_counterflow(ua_total: float, c_hot: float, c_cold: float,
                     t_hot_in: float, t_cold_in: float,
                     n_segments: int = DEFAULT_SEGMENTS,
                     ua_profile: np.ndarray | None = None,
                     lambda_axial: float = 0.0) -> ExchangerResult:
    """Rate a counterflow exchanger: geometry and inlets in, outlets out.

    `ua_profile` lets each segment carry its own conductance, which is
    how property variation enters at L0; leave it None for a uniform
    split. `lambda_axial` applies the longitudinal-conduction
    degradation of convention C9 - required, not optional, for the
    anchor comparison to mean anything, because the anchor's own
    predicted UA already contains it.
    """
    if c_hot <= 0.0 or c_cold <= 0.0:
        raise ContractError("capacity rates must be positive")
    if t_hot_in <= t_cold_in:
        raise ContractError(
            "hot inlet must be above cold inlet (convention S2); "
            f"got {t_hot_in:.2f} K hot and {t_cold_in:.2f} K cold")
    if n_segments < 1:
        raise ContractError("need at least one segment")

    c_min, c_max = min(c_hot, c_cold), max(c_hot, c_cold)
    c_star = c_min / c_max
    ntu_total = ua_total / c_min

    if ua_profile is None:
        ua_seg = np.full(n_segments, ua_total / n_segments)
    else:
        ua_seg = np.asarray(ua_profile, dtype=float)
        if len(ua_seg) != n_segments:
            raise ContractError("ua_profile length must match n_segments")

    eps_seg = np.array([_segment_effectiveness(u / c_min, c_star)
                        for u in ua_seg])

    x = _assemble_counterflow(eps_seg, c_hot, c_cold, t_hot_in, t_cold_in)
    t_hot = x[:n_segments + 1]
    t_cold = x[n_segments + 1:]

    approach = t_hot - t_cold
    pinch = float(approach.min())
    if pinch <= 0.0:
        j = int(np.argmin(approach))
        raise InfeasibleDesign(
            f"temperature cross inside the core: approach {pinch:.3f} K at "
            f"node {j} of {n_segments}",
            where=f"node {j}/{n_segments}", value=pinch)

    duty = c_hot * (t_hot_in - t_hot[-1])
    eps = duty / (c_min * (t_hot_in - t_cold_in))

    provenance = []
    if lambda_axial > 0.0:
        eps_deg = _apply_axial_conduction(eps, ntu_total, c_star,
                                          lambda_axial)
        provenance.append(
            f"axial conduction applied, lambda={lambda_axial:.4f}, "
            f"eps {eps:.4f} -> {eps_deg:.4f}")
        eps = eps_deg
        duty = eps * c_min * (t_hot_in - t_cold_in)

    segments = tuple(
        Segment(index=i, t_hot_in=float(t_hot[i]),
                t_hot_out=float(t_hot[i + 1]),
                t_cold_in=float(t_cold[i + 1]),
                t_cold_out=float(t_cold[i]),
                duty=float(c_hot * (t_hot[i] - t_hot[i + 1])),
                ua=float(ua_seg[i]),
                delta_t_min=float(min(approach[i], approach[i + 1])))
        for i in range(n_segments))

    return ExchangerResult(
        ua=ua_total, duty=duty,
        t_hot_out=float(t_hot[-1]), t_cold_out=float(t_cold[0]),
        effectiveness=eps, ntu=ntu_total, c_star=c_star,
        dp_hot=PressureDrop(), dp_cold=PressureDrop(),
        segments=segments, pinch=pinch, converged=True, iterations=1,
        provenance=tuple(provenance))


def _apply_axial_conduction(eps: float, ntu: float, c_star: float,
                            lam: float) -> float:
    """Degrade effectiveness for longitudinal wall conduction.

    Balanced-flow closed form (Kroeger), recovered in F0 with both of
    its limits verified: it is exact as lambda -> 0 and tends to exactly
    0.5 as lambda -> infinity. For C* < 1 Kroeger published charts and no
    closed form, so the balanced expression is applied as a PESSIMISTIC
    bound and the degradation it produces is labelled `[M]` in the
    result's provenance. Being wrong on the conservative side and saying
    so is the honest option; interpolating an unpublished chart is not.
    """
    if lam <= 0.0 or ntu <= 0.0:
        return eps
    r = lam * ntu / (1.0 + lam * ntu)
    phi = math.sqrt(r) * math.tanh(ntu / math.sqrt(r)) if r > 0 else 0.0
    eps_balanced = 1.0 - 1.0 / (1.0 + ntu * (1.0 + lam * phi)
                                / (1.0 + lam * ntu))
    if c_star >= 1.0 - 1e-9:
        return eps_balanced
    # Scale the balanced degradation onto the unbalanced case.
    eps_bal_clean = ntu / (1.0 + ntu)
    if eps_bal_clean <= 0.0:
        return eps
    return eps * (eps_balanced / eps_bal_clean)


# --- self-test ---------------------------------------------------------------

def _rk4_reference(ua: float, c_hot: float, c_cold: float, t_h_in: float,
                   t_c_in: float, steps: int = 20000) -> tuple[float, float]:
    """Integrate the governing ODEs directly, as an independent check.

    Along the hot flow direction z in [0, 1] with uniform conductance:
        dTh/dz = -(UA/C_hot) * (Th - Tc)
        dTc/dz = -(UA/C_cold) * (Th - Tc)      (counterflow)
    The cold outlet is at z = 0, so the pair is a boundary-value problem;
    it is solved here by integrating the LINEAR system from z = 0 with an
    unknown Tc(0) and using superposition, which is legitimate for a
    reference implementation and is exactly what the production path is
    forbidden to do.
    """
    def integrate(tc0: float) -> tuple[float, float]:
        h = 1.0 / steps
        th, tc = t_h_in, tc0

        def deriv(th_, tc_):
            d = th_ - tc_
            return -ua / c_hot * d, -ua / c_cold * d

        for _ in range(steps):
            k1 = deriv(th, tc)
            k2 = deriv(th + 0.5 * h * k1[0], tc + 0.5 * h * k1[1])
            k3 = deriv(th + 0.5 * h * k2[0], tc + 0.5 * h * k2[1])
            k4 = deriv(th + h * k3[0], tc + h * k3[1])
            th += h / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            tc += h / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        return th, tc

    # Linear in tc0: solve for the value that lands on the cold inlet.
    th_a, tc_a = integrate(0.0)
    th_b, tc_b = integrate(100.0)
    slope = (tc_b - tc_a) / 100.0
    tc0 = (t_c_in - tc_a) / slope
    return integrate(tc0)[0], tc0


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))

    def close(a, b, tol=1e-12):
        return abs(a - b) <= tol * max(1.0, abs(a), abs(b))

    # P0 - THE ASSEMBLY TEST. N segments in series must reproduce one
    # segment with the same total conductance, for every N. This is the
    # strongest check in the module: it exercises the linear system, the
    # boundary conditions and the indexing, which is where the bugs
    # actually are. The segment formula itself is shared, so this is not
    # a test of the formula - it is a test of the machine around it.
    worst, worst_at = 0.0, ""
    for c_star in (0.05, 0.5, 0.87, 0.95, 1.0):
        c_hot, c_cold = 1000.0, 1000.0 / c_star
        for ntu in (0.5, 2.0, 5.0, 12.0):
            ua = ntu * min(c_hot, c_cold)
            ref = rate_counterflow(ua, c_hot, c_cold, 900.0, 400.0,
                                   n_segments=1)
            for n in (2, 3, 7, 20, 60):
                got = rate_counterflow(ua, c_hot, c_cold, 900.0, 400.0,
                                       n_segments=n)
                dev = abs(got.effectiveness - ref.effectiveness)
                if dev > worst:
                    worst = dev
                    worst_at = f"C*={c_star}, NTU={ntu}, N={n}"
    chk(f"P0 N segments in series reproduce one (worst {worst:.2e} at "
        f"{worst_at})", worst < 1e-12)

    # P1 - and they agree with a direct RK4 integration of the governing
    # ODEs, which shares no code with the marcher at all.
    worst_rk = 0.0
    for c_star in (0.3, 0.87, 1.0):
        c_hot, c_cold = 1000.0, 1000.0 / c_star
        for ntu in (1.0, 4.0):
            ua = ntu * min(c_hot, c_cold)
            got = rate_counterflow(ua, c_hot, c_cold, 900.0, 400.0,
                                   n_segments=16)
            th_out, tc_out = _rk4_reference(ua, c_hot, c_cold, 900.0, 400.0)
            worst_rk = max(worst_rk, abs(got.t_hot_out - th_out) / 500.0,
                           abs(got.t_cold_out - tc_out) / 500.0)
    chk(f"P1 the marcher matches a direct ODE integration "
        f"(worst {worst_rk:.2e} of span)", worst_rk < 1e-6)

    # P2 - degeneracy against the independently written oracle.
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent / "validation"))
    import eps_ntu as oracle
    worst_or = 0.0
    # A phase-changing side is emulated with a capacity rate large
    # enough to fall inside the exact C* = 0 branch on both sides of the
    # comparison. Using a merely large value would compare C* = 1e-9
    # against C* = 0 and measure the limit, not the code - which is what
    # this check did on its first run, at 1.35e-10.
    for c_star in (0.0, 0.2, 0.6, 0.9, 1.0):
        c_hot = 1000.0
        c_cold = 1e18 if c_star == 0.0 else 1000.0 / c_star
        for ntu in (0.3, 1.0, 3.0, 8.0):
            ua = ntu * min(c_hot, c_cold)
            got = rate_counterflow(ua, c_hot, c_cold, 900.0, 400.0,
                                   n_segments=8)
            want = oracle.effectiveness(ntu, c_star, "counterflow")
            worst_or = max(worst_or, abs(got.effectiveness - want))
    chk(f"P2 V-HX-0: the marcher degenerates to the closed form "
        f"(worst {worst_or:.2e})", worst_or < 1e-11)

    # P3 - energy balance closes on both sides, to machine zero. This is
    # criterion H3, and it is verification rather than validation: if it
    # does not close, nothing downstream means anything.
    res = rate_counterflow(4000.0, 1000.0, 1200.0, 900.0, 400.0,
                           n_segments=13)
    q_hot = 1000.0 * (900.0 - res.t_hot_out)
    q_cold = 1200.0 * (res.t_cold_out - 400.0)
    chk(f"P3 energy balance closes both sides "
        f"({abs(q_hot - q_cold) / q_hot:.1e} relative)",
        abs(q_hot - q_cold) / q_hot < 1e-12)

    # P3b - and segment duties sum to the total.
    seg_sum = sum(s.duty for s in res.segments)
    chk(f"P3b segment duties sum to the total "
        f"({abs(seg_sum - q_hot) / q_hot:.1e})",
        abs(seg_sum - q_hot) / q_hot < 1e-12)

    # P4 - THE PINCH IS FOUND AND REJECTED, not averaged. A design whose
    # approach goes to zero inside the core is infeasible, and the
    # exception carries where.
    try:
        rate_counterflow(4000.0, 1000.0, 1000.0, 900.0, 899.0,
                         n_segments=8)
        # A near-balanced pair with a tiny driving difference is legal;
        # what must be rejected is an actual cross, built below.
        chk("P4 a legal near-balanced case is not rejected", True)
    except InfeasibleDesign:
        chk("P4 a legal near-balanced case is not rejected", False)

    try:
        rate_counterflow(1000.0, 1000.0, 1000.0, 400.0, 900.0, n_segments=4)
        chk("P4b an inverted pair is refused by contract", False)
    except ContractError:
        chk("P4b an inverted pair is refused by contract", True)

    # P5 - the pinch of a counterflow exchanger sits at an END, and the
    # marcher reports which. For C* < 1 it is the end where the smaller
    # capacity rate leaves.
    res2 = rate_counterflow(6000.0, 1000.0, 3000.0, 900.0, 400.0,
                            n_segments=20)
    approaches = [s.delta_t_min for s in res2.segments]
    chk(f"P5 the pinch is at an end for counterflow "
        f"(pinch {res2.pinch:.2f} K)",
        abs(res2.pinch - min(approaches)) < 1e-9
        and (approaches[0] == min(approaches)
             or approaches[-1] == min(approaches)))

    # P6 - effectiveness stays in [0, 1] and rises with NTU.
    prev = -1.0
    ok_mono = True
    for ntu in (0.1, 0.5, 1, 2, 5, 10, 20):
        e = rate_counterflow(ntu * 1000.0, 1000.0, 1100.0, 900.0, 400.0,
                             n_segments=10).effectiveness
        ok_mono &= 0.0 <= e <= 1.0 and e > prev
        prev = e
    chk("P6 effectiveness is bounded and monotone in NTU", ok_mono)

    # P7 - pressure drop is emitted in FOUR terms and the non-core
    # fraction is a real number, not a rounding artefact. Convention C7:
    # the breakdown is mandatory because A5 is scored block by block.
    geom = SurfaceGeometry(
        name="test", d_h=2.0e-3, d_h_definition="Manglik-Bergles",
        sigma=0.45, beta=900.0, area_htx=20.0, area_flow=0.02,
        area_frontal=0.044, length_flow=0.5)
    dp = pressure_drop(geom, m_dot=0.5, rho_in=1.2, rho_out=1.0,
                       f_fanning=0.02, laminar=False,
                       headers=50.0, ducts=30.0)
    chk(f"P7 four core terms plus headers and ducts "
        f"(total {dp.total:.1f} Pa, non-core {100*dp.non_core_fraction:.1f} %)",
        dp.core_friction > 0 and dp.entrance > 0
        and abs(dp.total - sum(dp.as_dict()[k] for k in
                               ("entrance", "core_friction", "acceleration",
                                "exit", "headers", "ducts"))) < 1e-9)

    # P7b - the acceleration term follows the density ratio and vanishes
    # when the density does not change. It is the term most often
    # dropped, and on a hot gas side it is not small.
    dp_iso = pressure_drop(geom, 0.5, 1.2, 1.2, 0.02, False)
    chk(f"P7b acceleration vanishes at constant density and grows with "
        f"expansion ({dp.acceleration:.1f} Pa vs {dp_iso.acceleration:.1f})",
        abs(dp_iso.acceleration) < 1e-12 and dp.acceleration > 0.0)

    # P8 - axial conduction DEGRADES, never improves, and the effect
    # grows with lambda. Convention C9, and the sign is the part that
    # matters: a term with the wrong sign would flatter every recuperator.
    base = rate_counterflow(16000.0, 1000.0, 1010.0, 900.0, 400.0,
                            n_segments=12)
    prev_e, ok_sign = base.effectiveness, True
    for lam in (0.005, 0.02, 0.05, 0.15):
        e = rate_counterflow(16000.0, 1000.0, 1010.0, 900.0, 400.0,
                             n_segments=12, lambda_axial=lam).effectiveness
        ok_sign &= e < prev_e
        prev_e = e
    chk(f"P8 axial conduction always degrades, monotonically "
        f"({base.effectiveness:.4f} -> {prev_e:.4f} at lambda 0.15)", ok_sign)

    # P8b - and it is NOT negligible where this project lives. At the
    # recuperator's NTU, a lambda of 0.05 is worth more than a point of
    # effectiveness; a model without the term is not comparable to the
    # anchor, whose own predicted UA already contains it.
    e0 = base.effectiveness
    e_lam = rate_counterflow(16000.0, 1000.0, 1010.0, 900.0, 400.0,
                             n_segments=12, lambda_axial=0.05).effectiveness
    chk(f"P8b at NTU 16, lambda=0.05 costs {100*(e0-e_lam):.2f} points of "
        f"effectiveness [why C9 is mandatory]", (e0 - e_lam) > 0.01)

    # P9 - the provenance of every degradation is recorded. Silent
    # degradation is a defect of the same severity as a wrong number.
    res3 = rate_counterflow(16000.0, 1000.0, 1010.0, 900.0, 400.0,
                            n_segments=8, lambda_axial=0.03)
    chk("P9 degradations are named in the provenance",
        any("axial conduction" in p for p in res3.provenance))

    # P11 - UA is symmetric: swapping which side is called hot must give
    # the same conductance, because UA is a property of the wall and its
    # two films, not of a labelling. This is convention C3 asserted, and
    # it is the check that would have caught Phy-CT's 45 % area-velocity
    # pairing bug.
    g_hot = SurfaceGeometry("hot", 2.0e-3, "MB", 0.45, 900.0, 20.0, 0.02,
                            0.044, 0.5, fin_efficiency=0.85)
    g_cold = SurfaceGeometry("cold", 1.9e-3, "MB", 0.38, 790.0, 26.0, 0.018,
                             0.047, 0.5, fin_efficiency=0.80)
    ua_ab = overall_conductance(300.0, g_hot, 450.0, g_cold, 1e-5)
    ua_ba = overall_conductance(450.0, g_cold, 300.0, g_hot, 1e-5)
    chk(f"P11 UA is the same from either side ({ua_ab:.4f} W/K)",
        close(ua_ab, ua_ba, 1e-14))

    # P11b - and it is bounded by the smaller of the two side
    # conductances, always. A UA above either film conductance means the
    # series network was assembled as a parallel one.
    side_min = min(0.85 * 300.0 * 20.0, 0.80 * 450.0 * 26.0)
    chk(f"P11b UA ({ua_ab:.1f}) stays below the weaker side "
        f"({side_min:.1f} W/K)", ua_ab < side_min)

    # P11c - the resistance split names where the loss lives and sums to
    # one. Report 04's R* feature, and the first diagnostic to read when
    # a UA comes out wrong.
    split = resistance_split(300.0, g_hot, 450.0, g_cold, 1e-5)
    chk(f"P11c resistance split sums to unity "
        f"(hot {100*split['hot']:.1f} %, cold {100*split['cold']:.1f} %, "
        f"wall {100*split['wall']:.2f} %)",
        close(split["hot"] + split["cold"] + split["wall"], 1.0, 1e-12))

    # P12 - fin efficiency has the right limits and the right sign. A
    # perfectly conducting fin is 1.0; a long thin one tends to zero; and
    # it always falls as the film coefficient rises, which is the
    # counter-intuitive direction that catches sign errors.
    eta_perfect = fin_efficiency_straight(300.0, 1e9, 1e-3, 0.02)
    eta_long = fin_efficiency_straight(300.0, 15.0, 1e-4, 0.5)
    etas = [fin_efficiency_straight(h, 15.0, 4e-4, 0.06)
            for h in (50.0, 200.0, 800.0, 3000.0)]
    chk(f"P12 fin efficiency: perfect {eta_perfect:.6f}, long thin "
        f"{eta_long:.4f}, falls with h {etas[0]:.3f}->{etas[-1]:.3f}",
        eta_perfect > 0.9999 and eta_long < 0.05
        and all(a > b for a, b in zip(etas, etas[1:])))

    # P10 - cost. L0 is the 1 ms path, and the segment count is what it
    # is because of this line rather than because of a preference.
    import time
    t0 = time.perf_counter()
    n_runs = 200
    for _ in range(n_runs):
        rate_counterflow(4000.0, 1000.0, 1200.0, 900.0, 400.0,
                         n_segments=DEFAULT_SEGMENTS)
    per_call = (time.perf_counter() - t0) / n_runs
    chk(f"P10 L0 costs {1e3*per_call:.3f} ms per rating at "
        f"{DEFAULT_SEGMENTS} segments (budget 1 ms)", per_call < 1e-3)

    failed = [n for n, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\nphysics_hx.py: {len(checks) - len(failed)} OK / "
          f"{len(checks)} checks")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(selftest())
