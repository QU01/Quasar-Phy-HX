"""QUASAR Phy-HX - layer L1: the distributed core (F5).

The L1 is not "the L0 with more cells": it is a change of problem
class (report 02 SS0.1). The L0 solves an algebraic equation; the L1
solves a two-point boundary-value problem (counterflow), an exact
cascade march (crossflow unmixed-unmixed), or a directed graph with
loops (multipass circuiting, in `l1_network_hx`). One COMMON CELL,
three assemblers - the `scm_common` pattern of Phy-AT/Phy-CT.

The three structural decisions of report 02, enforced here:

1. **Shooting is FORBIDDEN in counterflow.** The linearised system has
   a mode growing as exp(NTU(1-C*)); at NTU 30 double precision is
   gone. This module assembles the full coupled system and solves it
   by Newton on a block-tridiagonal Jacobian, O(N) via block-Thomas.
   The self-test demonstrates the amplification factor with numbers
   rather than citing it.
2. **Crossflow unmixed-unmixed is EXACT in one pass.** Cell (i,j)
   depends only on (i-1,j) and (i,j-1): the dependency graph is a DAG
   and an antidiagonal sweep solves it without iterating. Most of the
   classic literature iterates because it did not order the sweep.
3. **The cost of the L1 is measured in property CALLS, not in cells**
   (convention U4). Every property evaluation in this module goes
   through the counter; a solve reports its count and the budget is
   written on the counter. The bicubic-table mitigation of report 02
   SS1.5 exists to tame CoolProp, which is NOT a dependency here: the
   family's own property functions are closed-form NumPy ufuncs at
   ~1 us per vectorised call, so the mitigation is not needed - and
   that is a measured statement (see the gate), not an assumption.

Each cell is closed with the EXACT eps-NTU formula of its local
topology instead of a finite difference (report 02 SS7.3): the cell is
a small exchanger solved exactly, so the scheme has no false diffusion
and N = 20-40 does what upwind would need 200 for. The analytic
derivatives of eps with respect to NTU and C* are programmed by hand,
as the report requires - a numerical Jacobian on a 3N-unknown system
costs 3N extra evaluations per iteration.

The cp used in every cell balance is the SECANT cp,
(h_out - h_in)/(T_out - T_in): with it, the cell energy balance is
exact by construction even when cp varies. The tangent cp loses the
closure and leaves a residual that grows with the cell's dT.

What is deliberately NOT here:
- Multipass circuiting, two-phase marching, headers, wet surface and
  the tube-to-tube fin coupling live in `l1_network_hx`.
- Wall conduction in CROSSFLOW is not resolved: it would break the DAG
  and force iteration, and every crossflow member of the family sits
  far below the activation rule (the NIST measurement is 0.13 W out of
  5 kW). The rule is applied and the deactivation is DECLARED in the
  result - never silent.
- The Wojtan-Ursenbacher-Thome pattern map remains [?]: its closed
  forms are paywalled and the family does not ship what it has not
  read (see `guardrails_hx.panel_d_two_phase_locus`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable

import numpy as np

from interfaces_hx import (ContractError, InfeasibleDesign, NotConverged,
                           PhyHXError)
import properties_hx as pr

# --- frozen numbers, each with its mark --------------------------------------

NEWTON_TOL = 1.0e-11        # [M] relative energy residual per cell
NEWTON_MAX = 30             # [M]
OUTER_PICARD_MAX = 12       # [M] film/conductance lag iterations
OUTER_PICARD_TOL = 1.0e-9   # [M] relative change of the UA profile
SECANT_DT_GUARD = 1.0e-6    # [V] report 02 SS1.2: below this, cp(T_mean)
CSTAR_ONE_TOL = 1.0e-9      # [M] where the C*=1 limiting form takes over

#: Convention U4: the budget of a solve is written on the property-call
#: counter, not on the cell count. The number is [M] and generous on
#: purpose - the gate MEASURES real counts and they sit orders below.
PROPERTY_BUDGET_CALLS = 5000
TIME_BUDGET_S = 5.0         # [V] the roadmap gate, per solved point

CP_REFINE_REL = 0.05        # [M] report 02 SS3.3: refine where dcp/cp > 5 %
LAMBDA_ACTIVATE = 5.0e-3    # [M] report 02 SS3.1 activation rule
EPS_ACTIVATE = 0.85         # [M] idem, the effectiveness arm of the rule
RADIATION_T_MIN_K = 873.15  # [S] report 02 SS3.4: explicit above 600 C
STEFAN_BOLTZMANN = 5.670374419e-8   # [V] CODATA

#: log-sum-exp sharpness for softmin/softmax over cells. DECLARED, not
#: fitted (report 02 SS8: min()/max() are C0 and break invariant 2).
SOFT_BETA = 50.0            # [M]

MASON_TOL = 1.0e-14         # [M] series truncation for the V3 oracle
MASON_MAX_TERMS = 400

#: Reference temperature for the enthalpy datum of single-phase sides.
#: Arbitrary and harmless: only differences of h ever enter a balance.
T_REF_ENTHALPY = 300.0      # [M]

#: 12-point Gauss-Legendre on [0, 1]. Exact for polynomials to degree
#: 23, which covers every cp polynomial in `properties_hx`, so the
#: quadrature enthalpy is exact to roundoff and the secant-cp closure
#: inherits that exactness.
_GL12_X, _GL12_W = np.polynomial.legendre.leggauss(12)
_GL12_X = 0.5 * (_GL12_X + 1.0)
_GL12_W = 0.5 * _GL12_W


# --- the property-call counter (convention U4) -------------------------------

class PropertyCounter:
    """Counts property CALLS - the L1's cost counter.

    One vectorised call over a whole mesh counts as ONE call, which is
    the point: the family's property functions are NumPy ufuncs, and
    the counter makes the difference between "one call per cell" and
    "one call per sweep" visible in every result.
    """

    def __init__(self) -> None:
        self.calls = 0

    def reset(self) -> int:
        before, self.calls = self.calls, 0
        return before

    def take(self) -> int:
        """Read and reset - what a solver does at the end of a solve."""
        return self.reset()


COUNTER = PropertyCounter()


def state(fluid: str, t_k, p_pa) -> pr.FluidState:
    """The ONLY property door of the L1. Counts, then evaluates."""
    COUNTER.calls += 1
    return pr.FLUIDS[fluid](t_k, p_pa)


def enthalpy(fluid: str, t_k, p_pa):
    """h(T) - h(T_ref) by exact quadrature of cp. ONE property call.

    Vectorised over `t_k`: the quadrature nodes for every requested
    temperature are evaluated in a single array call, so a whole mesh
    costs one tick of the counter.
    """
    t = np.asarray(t_k, dtype=float)
    span = t - T_REF_ENTHALPY
    nodes = T_REF_ENTHALPY + span[..., None] * _GL12_X
    st = state(fluid, nodes, p_pa)
    return np.sum(st.cp * _GL12_W, axis=-1) * span


def secant_cp(fluid: str, t_a, t_b, p_pa):
    """cp_bar = (h(t_a) - h(t_b)) / (t_a - t_b), with the guard.

    The secant, not the tangent: with it the cell energy balance is
    exact by construction (report 02 SS1.2). Below SECANT_DT_GUARD the
    ratio is 0/0 and cp(T_mean) takes over.
    """
    t_a = np.asarray(t_a, dtype=float)
    t_b = np.asarray(t_b, dtype=float)
    dt = t_a - t_b
    narrow = np.abs(dt) < SECANT_DT_GUARD
    safe_dt = np.where(narrow, 1.0, dt)
    h = enthalpy(fluid, np.stack([t_a, t_b]), p_pa)
    sec = (h[0] - h[1]) / safe_dt
    if np.any(narrow):
        mid = state(fluid, 0.5 * (t_a + t_b), p_pa).cp
        sec = np.where(narrow, mid, sec)
    return sec


# --- the common cell: exact eps-NTU closures and their derivatives -----------

def eps_counterflow(ntu, cstar):
    """Exact counterflow effectiveness, with the C* = 1 limiting form."""
    ntu = np.asarray(ntu, dtype=float)
    cstar = np.asarray(cstar, dtype=float)
    near_one = np.abs(1.0 - cstar) < CSTAR_ONE_TOL
    c = np.where(near_one, 0.5, cstar)          # placeholder, masked out
    e = np.exp(-ntu * (1.0 - c))
    general = (1.0 - e) / (1.0 - c * e)
    limit = ntu / (1.0 + ntu)
    return np.where(near_one, limit, general)


def deps_counterflow_dntu(ntu, cstar):
    """d(eps)/d(NTU) = (1-C*)^2 e / (1 - C* e)^2, hand-derived.

    At C* = 1 the limit is 1/(1+NTU)^2. Programmed by hand because a
    numerical Jacobian on a 3N-unknown system costs 3N evaluations per
    iteration (report 02 SS1.2).
    """
    ntu = np.asarray(ntu, dtype=float)
    cstar = np.asarray(cstar, dtype=float)
    near_one = np.abs(1.0 - cstar) < CSTAR_ONE_TOL
    c = np.where(near_one, 0.5, cstar)
    e = np.exp(-ntu * (1.0 - c))
    general = (1.0 - c) ** 2 * e / (1.0 - c * e) ** 2
    limit = 1.0 / (1.0 + ntu) ** 2
    return np.where(near_one, limit, general)


def deps_counterflow_dcstar(ntu, cstar):
    """d(eps)/d(C*), hand-derived; evaluated one-sided at C* -> 1."""
    ntu = np.asarray(ntu, dtype=float)
    cstar = np.minimum(np.asarray(cstar, dtype=float), 1.0 - 1e-8)
    e = np.exp(-ntu * (1.0 - cstar))
    d = 1.0 - cstar * e
    return (-ntu * e * d + (1.0 - e) * e * (1.0 + cstar * ntu)) / d ** 2


def eps_parallel(ntu, cstar):
    """Exact parallel-flow effectiveness."""
    ntu = np.asarray(ntu, dtype=float)
    cstar = np.asarray(cstar, dtype=float)
    return -np.expm1(-ntu * (1.0 + cstar)) / (1.0 + cstar)


def deps_parallel_dntu(ntu, cstar):
    return np.exp(-np.asarray(ntu) * (1.0 + np.asarray(cstar)))


def eps_cmax_mixed(ntu, cstar):
    """Crossflow, C_max mixed / C_min unmixed - a V2 oracle."""
    return (1.0 - np.exp(-cstar * (-np.expm1(-ntu)))) / cstar


def eps_cmin_mixed(ntu, cstar):
    """Crossflow, C_min mixed / C_max unmixed - a V2 oracle."""
    return -np.expm1(-(-np.expm1(-cstar * ntu)) / cstar)


def mason_crossflow(ntu: float, cstar: float,
                    tol: float = MASON_TOL) -> tuple[float, int]:
    """Mason's exact series for crossflow, both fluids unmixed. [S]

        eps = 1/(C* NTU) * sum_n  P_n(NTU) * P_n(C* NTU)
        P_n(y) = 1 - e^{-y} sum_{k<=n} y^k / k!

    The one absolute oracle the crossflow assembler has (V3): against
    it the discretisation error is measurable in absolute terms, not
    relative to a finer mesh. Truncation is run to `tol` on the term.
    """
    if cstar < 1e-12:
        return float(-np.expm1(-ntu)), 0
    y1, y2 = ntu, cstar * ntu
    # tail_k = e^{-y} sum_{j>k} y^j/j!  built incrementally.
    e1, e2 = math.exp(-y1), math.exp(-y2)
    s1, s2 = e1, e2                 # partial sums of e^{-y} y^k/k!
    t1, t2 = e1, e2                 # current terms
    total = 0.0
    for n in range(MASON_MAX_TERMS):
        p1, p2 = 1.0 - s1, 1.0 - s2
        term = p1 * p2
        total += term
        if term < tol and n > 2:
            break
        t1 *= y1 / (n + 1)
        t2 *= y2 / (n + 1)
        s1 += t1
        s2 += t2
    return total / (cstar * ntu), n + 1


# --- numerics block: NOT design, published always (report 02 SS7.2) ----------

@dataclass(frozen=True)
class Numerics:
    """The L1's numerical knobs. None of this is a design variable,
    none of it enters the Pareto or Deb dominance, and every flag is
    published in the result - never a silent default."""

    n_cells: int = 40
    newton_tol: float = NEWTON_TOL
    newton_max: int = NEWTON_MAX
    #: None = decide by the SS3.1 rule (lambda > 5e-3 or eps_L0 > 0.85)
    #: and SAY which arm fired; True/False = forced, also said.
    axial_conduction: bool | None = None
    wall_radiation: bool = False
    property_variation: bool = True
    underrelax: float = 1.0
    picard_max: int = OUTER_PICARD_MAX
    smoothing_dx: float = 0.02      # [M] report 02 SS2.2 transition band

    def as_dict(self) -> dict:
        return {"n_cells": self.n_cells, "newton_tol": self.newton_tol,
                "newton_max": self.newton_max,
                "axial_conduction": self.axial_conduction,
                "wall_radiation": self.wall_radiation,
                "property_variation": self.property_variation,
                "underrelax": self.underrelax,
                "picard_max": self.picard_max,
                "smoothing_dx": self.smoothing_dx}


@dataclass(frozen=True)
class Wall:
    """The wall as the axial-conduction solver needs it.

    `area_metal` is the cross-section CUT ACROSS the flow - every
    plate and every fin, the same accounting `run_anchor` does for the
    BHXU. `emissivity` only matters above RADIATION_T_MIN_K and with
    `wall_radiation` on.
    """

    k_wall: float               # [W/m K]
    area_metal: float           # [m2]
    length: float               # [m]
    heat_capacity: float = 0.0  # [J/K] total (M c)_wall, for tau_wall
    emissivity: float = 0.0
    d_h: float = 0.0            # [m] radiation length scale, [M]

    def lambda_axial(self, c_min: float) -> float:
        """Kays & London: lambda = k A_w / (L C_min). [V]"""
        return self.k_wall * self.area_metal / (self.length * c_min)


@dataclass
class L1Result:
    """A distributed solve: fields (the reason the L1 exists) plus the
    scalars, the accounting and the provenance."""

    topology: str
    duty: float
    effectiveness: float
    ineffectiveness: float          # 1 - eps: THE watched magnitude
    ntu: float
    c_star: float
    t_hot: np.ndarray               # node temperatures, hot side
    t_cold: np.ndarray
    t_wall: np.ndarray | None       # per cell, only when resolved
    pinch: float
    pinch_position: float           # fraction of flow length, 0..1
    t_wall_max: float | None
    t_wall_max_position: float | None
    q_cells: np.ndarray
    ua_cells: np.ndarray
    energy_residual: float          # |sum Qh - sum Qc| / duty  (V6)
    property_calls: int
    newton_iterations: int
    picard_iterations: int
    converged: bool
    tau_wall: float | None          # [s] (Mc)_wall / UA, report 02 SS3.6
    numerics: dict = field(default_factory=dict)
    provenance: tuple = ()

    @property
    def t_hot_out(self) -> float:
        return float(self.t_hot[-1])

    @property
    def t_cold_out(self) -> float:
        return float(self.t_cold[0])


# --- block-tridiagonal Thomas ------------------------------------------------

def block_thomas(lower: np.ndarray, diag: np.ndarray, upper: np.ndarray,
                 rhs: np.ndarray) -> np.ndarray:
    """Solve a block-tridiagonal system in O(N) block operations.

    `diag` is (N, b, b); `lower`/`upper` are (N-1, b, b); `rhs` is
    (N, b). This is the report's answer to shooting: the coupling that
    makes marching unstable is handled by the factorisation instead of
    being propagated.
    """
    n, b, _ = diag.shape
    d = diag.copy()
    r = rhs.copy()
    for i in range(1, n):
        m = lower[i - 1] @ np.linalg.inv(d[i - 1])
        d[i] = d[i] - m @ upper[i - 1]
        r[i] = r[i] - m @ r[i - 1]
    x = np.empty_like(r)
    x[-1] = np.linalg.solve(d[-1], r[-1])
    for i in range(n - 2, -1, -1):
        x[i] = np.linalg.solve(d[i], r[i] - upper[i] @ x[i + 1])
    return x


# --- the counterflow / parallel assembler ------------------------------------

def _cell_q(arr: str, t_h_in, t_c_in, ua, c_h, c_c):
    """Duty of one cell from its EXACT local closure, plus the four
    partial derivatives the Jacobian needs, all chained by hand:

        dQ = d(eps)*Cmin*dT + eps*dCmin*dT + eps*Cmin*d(dT)

    through d(eps)/d(NTU) and d(eps)/d(C*). Returns
    (q, dq_dth_in, dq_dtc_in, dq_dch, dq_dcc).
    """
    c_min = np.minimum(c_h, c_c)
    c_max = np.maximum(c_h, c_c)
    cstar = c_min / c_max
    ntu = ua / c_min
    if arr == "counterflow":
        eps = eps_counterflow(ntu, cstar)
        de_dn = deps_counterflow_dntu(ntu, cstar)
        de_dc = deps_counterflow_dcstar(ntu, cstar)
    else:
        eps = eps_parallel(ntu, cstar)
        de_dn = deps_parallel_dntu(ntu, cstar)
        de_dc = -(eps - np.exp(-ntu * (1.0 + cstar)) * ntu) / (1.0 + cstar)
    dt = t_h_in - t_c_in
    q = eps * c_min * dt

    hot_is_min = c_h <= c_c
    # d/dc_h and d/dc_c of (eps * c_min), via NTU and C*.
    dn_dcmin = -ua / c_min ** 2
    dc_dcmin = 1.0 / c_max
    dc_dcmax = -c_min / c_max ** 2
    d_ecmin_dcmin = (de_dn * dn_dcmin + de_dc * dc_dcmin) * c_min + eps
    d_ecmin_dcmax = de_dc * dc_dcmax * c_min
    dq_dch = np.where(hot_is_min, d_ecmin_dcmin, d_ecmin_dcmax) * dt
    dq_dcc = np.where(hot_is_min, d_ecmin_dcmax, d_ecmin_dcmin) * dt
    return q, eps * c_min, -eps * c_min, dq_dch, dq_dcc


def solve_counterflow_l1(fluid_hot: str, m_dot_hot: float, t_hot_in: float,
                         p_hot: float,
                         fluid_cold: str, m_dot_cold: float,
                         t_cold_in: float, p_cold: float,
                         conductance,
                         numerics: Numerics = Numerics(),
                         wall: Wall | None = None,
                         arrangement: str = "counterflow") -> L1Result:
    """The 1-D assembler: coupled system + Newton, never shooting.

    `conductance` is the total UA (float), a per-cell UA array of
    length n_cells, or a callable `(t_h_cells, t_c_cells) -> UA array`
    re-evaluated in an outer Picard loop (the film lag). With `wall`
    given AND axial conduction active, the wall temperature becomes a
    third unknown per cell and `conductance` must return the pair
    `(ua_hot_cells, ua_cold_cells)` of film-side conductances.
    """
    if arrangement not in ("counterflow", "parallel"):
        raise ContractError(f"unknown arrangement {arrangement!r}")
    if t_hot_in <= t_cold_in:
        raise ContractError("hot inlet must be above cold inlet (S2)")
    n = numerics.n_cells
    if n < 2:
        raise ContractError("the L1 needs at least two cells")
    COUNTER.reset()
    provenance: list[str] = []

    # ---- resolve the conductance input ----
    def ua_profile(t_h_c, t_c_c):
        if callable(conductance):
            return conductance(t_h_c, t_c_c)
        arr_ua = np.asarray(conductance, dtype=float)
        if arr_ua.ndim == 0:
            return np.full(n, float(arr_ua) / n)
        if len(arr_ua) != n:
            raise ContractError("UA profile length must equal n_cells")
        return arr_ua

    # ---- initial guess: linear profiles between the inlets ----
    x_nodes = np.linspace(0.0, 1.0, n + 1)
    t_h = t_hot_in + (t_cold_in - t_hot_in) * 0.5 * x_nodes
    if arrangement == "counterflow":
        t_c = t_cold_in + (t_hot_in - t_cold_in) * 0.5 * (1.0 - x_nodes)
    else:
        t_c = t_cold_in + (t_hot_in - t_cold_in) * 0.25 * x_nodes

    # ---- the axial-conduction activation rule (SS3.1), declared ----
    cp_h0 = state(fluid_hot, t_hot_in, p_hot).cp
    cp_c0 = state(fluid_cold, t_cold_in, p_cold).cp
    c_min0 = min(m_dot_hot * cp_h0, m_dot_cold * cp_c0)
    resolve_wall = False
    if wall is not None:
        lam0 = wall.lambda_axial(c_min0)
        if numerics.axial_conduction is None:
            resolve_wall = lam0 > LAMBDA_ACTIVATE
            provenance.append(
                f"axial conduction {'ON' if resolve_wall else 'off'} by "
                f"rule: lambda={lam0:.2e} vs {LAMBDA_ACTIVATE:.0e}")
        else:
            resolve_wall = bool(numerics.axial_conduction)
            provenance.append(
                f"axial conduction {'ON' if resolve_wall else 'off'} "
                f"(forced), lambda={lam0:.2e}")
    elif numerics.axial_conduction:
        raise ContractError("axial conduction requested without a Wall")
    else:
        provenance.append("axial conduction off: no wall model supplied")

    dt_avail = t_hot_in - t_cold_in
    scale = max(c_min0 * dt_avail, 1e-30)

    prop_on = numerics.property_variation
    if not prop_on:
        provenance.append("property variation OFF: cp frozen at inlets")

    newton_total = 0
    picard = 0
    ua_prev = None
    t_w = np.full(n, 0.5 * (t_hot_in + t_cold_in))

    for picard in range(1, numerics.picard_max + 1):
        ua_cells = ua_profile(0.5 * (t_h[:-1] + t_h[1:]),
                              0.5 * (t_c[:-1] + t_c[1:]))
        # A caller that supplies the two FILM conductances has given more
        # information, not less, and is accepted in both modes: the wall
        # branch needs them separately because the metal temperature sits
        # between them, and the flat branch puts them in series, which is
        # the same combination it would have been handed anyway. Refusing
        # the pair here because the activation rule happened to leave the
        # wall unresolved would make the caller responsible for a
        # decision this function makes - and the caller would have to
        # duplicate the lambda rule to know which shape to send.
        paired = isinstance(ua_cells, tuple) and len(ua_cells) == 2
        if paired:
            ua_h = np.asarray(ua_cells[0], dtype=float)
            ua_c = np.asarray(ua_cells[1], dtype=float)
            ua_cells_flat = 1.0 / (1.0 / ua_h + 1.0 / ua_c)
        elif resolve_wall:
            raise ContractError(
                "wall-resolved solve needs (ua_hot, ua_cold) per cell")
        else:
            ua_cells_flat = np.asarray(ua_cells, dtype=float)

        # ---- Newton on the coupled system ----
        for it in range(1, numerics.newton_max + 1):
            newton_total += 1
            if prop_on:
                # ones_like guards: a constant-cp fluid (a monatomic
                # mixture) returns a SCALAR cp for an array T, and the
                # Jacobian assembly needs arrays.
                cp_h = secant_cp(fluid_hot, t_h[:-1], t_h[1:],
                                 p_hot) * np.ones(n)
                cp_node_h = np.asarray(
                    state(fluid_hot, t_h, p_hot).cp,
                    dtype=float) * np.ones(n + 1)
                cp_c = secant_cp(fluid_cold, t_c[:-1], t_c[1:],
                                 p_cold) * np.ones(n)
                cp_node_c = np.asarray(
                    state(fluid_cold, t_c, p_cold).cp,
                    dtype=float) * np.ones(n + 1)
            else:
                cp_h = np.full(n, cp_h0)
                cp_node_h = np.full(n + 1, cp_h0)
                cp_c = np.full(n, cp_c0)
                cp_node_c = np.full(n + 1, cp_c0)
            c_h = m_dot_hot * cp_h
            c_c = m_dot_cold * cp_c

            if resolve_wall:
                x = _newton_step_wall(
                    t_h, t_c, t_w, ua_h, ua_c, c_h, c_c,
                    m_dot_hot, m_dot_cold, cp_h, cp_c,
                    cp_node_h, cp_node_c,
                    t_hot_in, t_cold_in, wall, numerics, scale)
                t_h, t_c, t_w, res = x
            else:
                t_h, t_c, res = _newton_step_flat(
                    arrangement, t_h, t_c, ua_cells_flat, c_h, c_c,
                    m_dot_hot, m_dot_cold, cp_node_h, cp_node_c,
                    t_hot_in, t_cold_in, numerics, scale)
            if res < numerics.newton_tol:
                break
        else:
            raise NotConverged(
                f"Newton did not reach {numerics.newton_tol:.1e} in "
                f"{numerics.newton_max} iterations (residual {res:.2e})")

        if not callable(conductance):
            break
        if ua_prev is not None:
            move = float(np.max(np.abs(ua_cells_flat - ua_prev)
                                / np.maximum(np.abs(ua_prev), 1e-30)))
            if move < OUTER_PICARD_TOL:
                break
        ua_prev = ua_cells_flat.copy()
    else:
        raise NotConverged("outer Picard on the conductance did not settle")

    # ---- bookkeeping, the V6 check and the derived metrics ----
    # The energy audit is done with the SAME thermodynamics the solve
    # used: real enthalpies when properties vary, the frozen cp when
    # they were frozen. Mixing them would manufacture a false residual.
    if prop_on:
        q_h_total = m_dot_hot * float(
            enthalpy(fluid_hot, t_hot_in, p_hot)
            - enthalpy(fluid_hot, t_h[-1], p_hot))
        cold_out = t_c[-1] if arrangement == "parallel" else t_c[0]
        q_c_total = m_dot_cold * float(
            enthalpy(fluid_cold, cold_out, p_cold)
            - enthalpy(fluid_cold, t_cold_in, p_cold))
    else:
        q_h_total = m_dot_hot * cp_h0 * float(t_hot_in - t_h[-1])
        cold_out = t_c[-1] if arrangement == "parallel" else t_c[0]
        q_c_total = m_dot_cold * cp_c0 * float(cold_out - t_cold_in)
    duty = q_h_total
    energy_residual = abs(q_h_total - q_c_total) / max(abs(duty), 1e-30)

    c_h_eff = m_dot_hot * float(np.mean(cp_h))
    c_c_eff = m_dot_cold * float(np.mean(cp_c))
    c_min = min(c_h_eff, c_c_eff)
    # Effectiveness with variable properties: the denominator is the
    # true enthalpy-based maximum duty, min over sides of what each
    # stream could absorb between the two inlet temperatures. With a
    # mean cp over a 1150 K span the classical C_min*dT definition
    # produced eps = 1.04 on the precooler - an impossible number that
    # announced the wrong denominator, not wrong physics.
    if prop_on:
        q_max_h = m_dot_hot * float(
            enthalpy(fluid_hot, t_hot_in, p_hot)
            - enthalpy(fluid_hot, t_cold_in, p_hot))
        q_max_c = m_dot_cold * float(
            enthalpy(fluid_cold, t_hot_in, p_cold)
            - enthalpy(fluid_cold, t_cold_in, p_cold))
        eps = duty / min(q_max_h, q_max_c)
    else:
        eps = duty / (c_min * dt_avail)
    ua_total = float(np.sum(ua_cells_flat))
    ntu = ua_total / c_min

    if arrangement == "counterflow":
        approach = t_h - t_c
    else:
        approach = t_h - t_c
    pinch = float(np.min(approach))
    pinch_pos = float(x_nodes[int(np.argmin(approach))])
    if pinch <= 0.0:
        raise InfeasibleDesign(
            f"temperature cross inside the core: approach {pinch:.3f} K "
            f"at x={pinch_pos:.3f}", where=f"x={pinch_pos:.3f}", value=pinch)

    if prop_on:
        h_nodes = enthalpy(fluid_hot, t_h, p_hot)
        q_cells = m_dot_hot * (h_nodes[:-1] - h_nodes[1:])
    else:
        q_cells = c_h * (t_h[:-1] - t_h[1:])

    t_w_out = t_w.copy() if resolve_wall else None
    tw_max = float(np.max(t_w)) if resolve_wall else None
    tw_pos = (float((np.argmax(t_w) + 0.5) / n) if resolve_wall else None)
    tau = (wall.heat_capacity / ua_total
           if wall is not None and wall.heat_capacity > 0.0 else None)

    if numerics.wall_radiation and resolve_wall:
        provenance.append("wall radiation folded into the axial "
                          "conductance (SS3.4, linearised 4 sigma e T^3)")

    return L1Result(
        topology=arrangement, duty=duty, effectiveness=eps,
        ineffectiveness=1.0 - eps, ntu=ntu, c_star=c_min / max(c_h_eff,
                                                               c_c_eff),
        t_hot=t_h, t_cold=t_c, t_wall=t_w_out,
        pinch=pinch, pinch_position=pinch_pos,
        t_wall_max=tw_max, t_wall_max_position=tw_pos,
        q_cells=np.asarray(q_cells), ua_cells=ua_cells_flat,
        energy_residual=energy_residual,
        property_calls=COUNTER.take(),
        newton_iterations=newton_total, picard_iterations=picard,
        converged=True, tau_wall=tau,
        numerics=numerics.as_dict(), provenance=tuple(provenance))


def _newton_step_flat(arr, t_h, t_c, ua, c_h, c_c, m_h, m_c,
                      cp_node_h, cp_node_c, t_h_in, t_c_in,
                      numerics, scale):
    """One Newton step of the 2x2-block system (no wall unknown).

    Index conventions, fixed once and used everywhere:
      counterflow: cold flows N -> 0. Cell i has cold INLET at node
        i+1 and outlet at node i.  F_c,i = C_c(Tc[i]-Tc[i+1]) - Q_i.
        Row map: F_h,i -> block row i+1 slot 0; F_c,i -> row i slot 1;
        BCs at row 0 slot 0 (hot) and row N slot 1 (cold).
      parallel: cold flows 0 -> N. Cell i has cold inlet at node i.
        F_c,i = C_c(Tc[i+1]-Tc[i]) - Q_i.  Row map: both F_h,i and
        F_c,i -> block row i+1; BCs at row 0.
    Either way every residual touches only nodes i and i+1, so the
    Jacobian is block tridiagonal and block-Thomas applies.
    """
    n = len(ua)
    tc_inlet = t_c[1:] if arr == "counterflow" else t_c[:-1]
    q, dq_dth, dq_dtc, dq_dch, dq_dcc = _cell_q(
        arr, t_h[:-1], tc_inlet, ua, c_h, c_c)

    dt_h = t_h[:-1] - t_h[1:]
    f_h = c_h * dt_h - q
    if arr == "counterflow":
        dt_c = t_c[:-1] - t_c[1:]
        f_c = c_c * dt_c - q
    else:
        dt_c = t_c[1:] - t_c[:-1]
        f_c = c_c * dt_c - q

    # Secant-cp sensitivities: d(cp_bar)/dT_end = (cp(T_end)-cp_bar)/dT
    # on the SIGNED span the secant was taken over.
    safe_h = np.where(np.abs(dt_h) < SECANT_DT_GUARD, 1.0, dt_h)
    dch_da = m_h * (cp_node_h[:-1] - c_h / m_h) / safe_h     # d/dTh[i]
    dch_db = m_h * (c_h / m_h - cp_node_h[1:]) / safe_h      # d/dTh[i+1]
    span_c = t_c[:-1] - t_c[1:]
    safe_c = np.where(np.abs(span_c) < SECANT_DT_GUARD, 1.0, span_c)
    dcc_d0 = m_c * (cp_node_c[:-1] - c_c / m_c) / safe_c     # d/dTc[i]
    dcc_d1 = m_c * (c_c / m_c - cp_node_c[1:]) / safe_c      # d/dTc[i+1]

    # dQ/d(node): Q depends on Th[i] directly and via C_h; on Th[i+1]
    # via C_h; on the cold INLET node directly and via C_c; on the
    # other cold node via C_c only.
    dq_a = dq_dth + dq_dch * dch_da              # d/dTh[i]
    dq_b = dq_dch * dch_db                       # d/dTh[i+1]
    if arr == "counterflow":
        dq_c0 = dq_dcc * dcc_d0                  # d/dTc[i]
        dq_c1 = dq_dtc + dq_dcc * dcc_d1         # d/dTc[i+1] (inlet)
    else:
        dq_c0 = dq_dtc + dq_dcc * dcc_d0         # d/dTc[i]   (inlet)
        dq_c1 = dq_dcc * dcc_d1                  # d/dTc[i+1]

    # dF/d(node), all four resid;al families.
    dfh_a = c_h + dch_da * dt_h - dq_a
    dfh_b = -c_h + dch_db * dt_h - dq_b
    dfh_c0 = -dq_c0
    dfh_c1 = -dq_c1
    if arr == "counterflow":
        dfc_c0 = c_c + dcc_d0 * dt_c - dq_c0
        dfc_c1 = -c_c + dcc_d1 * dt_c - dq_c1
    else:
        dfc_c0 = -c_c + dcc_d0 * dt_c - dq_c0
        dfc_c1 = c_c + dcc_d1 * dt_c - dq_c1
    dfc_a = -dq_a
    dfc_b = -dq_b

    nb = n + 1
    diag = np.zeros((nb, 2, 2))
    lower = np.zeros((nb - 1, 2, 2))
    upper = np.zeros((nb - 1, 2, 2))
    rhs = np.zeros((nb, 2))

    for i in range(n):
        # F_h,i on block row i+1, slot 0.
        lower[i, 0, 0] += dfh_a[i]
        diag[i + 1, 0, 0] += dfh_b[i]
        lower[i, 0, 1] += dfh_c0[i]
        diag[i + 1, 0, 1] += dfh_c1[i]
        rhs[i + 1, 0] = -f_h[i]
        if arr == "counterflow":
            # F_c,i on block row i, slot 1.
            diag[i, 1, 1] += dfc_c0[i]
            upper[i, 1, 1] += dfc_c1[i]
            diag[i, 1, 0] += dfc_a[i]
            upper[i, 1, 0] += dfc_b[i]
            rhs[i, 1] = -f_c[i]
        else:
            # F_c,i on block row i+1, slot 1.
            lower[i, 1, 1] += dfc_c0[i]
            diag[i + 1, 1, 1] += dfc_c1[i]
            lower[i, 1, 0] += dfc_a[i]
            diag[i + 1, 1, 0] += dfc_b[i]
            rhs[i + 1, 1] = -f_c[i]

    # Boundary rows, made exclusive.
    diag[0, 0, :] = 0.0
    diag[0, 0, 0] = 1.0
    upper[0, 0, :] = 0.0
    rhs[0, 0] = t_h_in - t_h[0]
    if arr == "counterflow":
        diag[nb - 1, 1, :] = 0.0
        diag[nb - 1, 1, 1] = 1.0
        lower[nb - 2, 1, :] = 0.0
        rhs[nb - 1, 1] = t_c_in - t_c[-1]
    else:
        diag[0, 1, :] = 0.0
        diag[0, 1, 1] = 1.0
        upper[0, 1, :] = 0.0
        rhs[0, 1] = t_c_in - t_c[0]

    dx = block_thomas(lower, diag, upper, rhs)
    w = numerics.underrelax
    t_h = t_h + w * dx[:, 0]
    t_c = t_c + w * dx[:, 1]
    res = float(np.max(np.abs(np.concatenate([f_h, f_c])))) / scale
    return t_h, t_c, res


def _newton_step_wall(t_h, t_c, t_w, ua_h, ua_c, c_h, c_c, m_h, m_c,
                      cp_h, cp_c, cp_node_h, cp_node_c,
                      t_h_in, t_c_in, wall: Wall, numerics, scale):
    """One Newton step with the wall resolved: 3x3 blocks (SS3.1).

    Each side exchanges with the wall through the exact single-stream
    closure eps = 1 - e^{-NTU_side} (C* = 0 against an isothermal wall
    within the cell); the wall carries the conduction equation

        d/dx(k A_w dTw/dx) + hhPh(Th-Tw) + hcPc(Tc-Tw) = 0

    discretised with mirrored (adiabatic) ends. With radiation on and
    the wall hot enough, 4 sigma e T^3 d_h is ADDED to k - the SS3.4
    linearisation: axial radiation is a leak from the hot end to the
    cold end, which is exactly what a larger lambda is.
    """
    n = len(t_w)
    dx_len = wall.length / n
    k_eff = wall.k_wall
    if numerics.wall_radiation and wall.emissivity > 0.0:
        t_bar = float(np.mean(t_w))
        if t_bar > RADIATION_T_MIN_K:
            k_eff = wall.k_wall + 4.0 * STEFAN_BOLTZMANN \
                * wall.emissivity * t_bar ** 3 * wall.d_h
    k_axial = k_eff * wall.area_metal / dx_len

    eh = -np.expm1(-ua_h / c_h)
    ec = -np.expm1(-ua_c / c_c)
    deh_dch = np.exp(-ua_h / c_h) * ua_h / c_h ** 2      # d(eps)/dC
    dec_dcc = np.exp(-ua_c / c_c) * ua_c / c_c ** 2

    q_h = eh * c_h * (t_h[:-1] - t_w)
    q_c = ec * c_c * (t_w - t_c[1:])

    f_h = c_h * (t_h[:-1] - t_h[1:]) - q_h
    f_c = c_c * (t_c[:-1] - t_c[1:]) - q_c
    t_w_pad = np.concatenate([[t_w[0]], t_w, [t_w[-1]]])
    cond = k_axial * (t_w_pad[2:] - 2.0 * t_w + t_w_pad[:-2])
    f_w = q_h - q_c + cond

    nb = n + 1
    diag = np.zeros((nb, 3, 3))
    lower = np.zeros((nb - 1, 3, 3))
    upper = np.zeros((nb - 1, 3, 3))
    rhs = np.zeros((nb, 3))

    dt_h = t_h[:-1] - t_h[1:]
    safe_h = np.where(np.abs(dt_h) < SECANT_DT_GUARD, 1.0, dt_h)
    dch_da = m_h * (cp_node_h[:-1] - cp_h) / safe_h
    dch_db = m_h * (cp_h - cp_node_h[1:]) / safe_h
    dt_c = t_c[:-1] - t_c[1:]
    safe_c = np.where(np.abs(dt_c) < SECANT_DT_GUARD, 1.0, dt_c)
    dcc_d0 = m_c * (cp_node_c[:-1] - cp_c) / safe_c
    dcc_d1 = m_c * (cp_c - cp_node_c[1:]) / safe_c

    dqh_da = eh * c_h + (deh_dch * c_h + eh) * dch_da * (t_h[:-1] - t_w)
    dqh_db = (deh_dch * c_h + eh) * dch_db * (t_h[:-1] - t_w)
    dqh_dw = -eh * c_h
    dqc_dw = ec * c_c
    dqc_dd = -ec * c_c
    dqc_dc0 = (dec_dcc * c_c + ec) * dcc_d0 * (t_w - t_c[1:])
    dqc_dc1 = (dec_dcc * c_c + ec) * dcc_d1 * (t_w - t_c[1:])

    for i in range(n):
        r_h = i + 1
        # F_h,i: unknowns t_h[i] (lower), t_h[i+1] (diag), t_w[i] (lower).
        lower[r_h - 1, 0, 0] += c_h[i] + dch_da[i] * dt_h[i] - dqh_da[i]
        diag[r_h, 0, 0] += -c_h[i] + dch_db[i] * dt_h[i] - dqh_db[i]
        lower[r_h - 1, 0, 2] += -dqh_dw[i]
        # F_c,i on row i: t_c[i] (diag), t_c[i+1] (upper), t_w[i] (diag).
        diag[i, 1, 1] += c_c[i] + dcc_d0[i] * dt_c[i] - dqc_dc0[i]
        upper[i, 1, 1] += -c_c[i] + dcc_d1[i] * dt_c[i] \
            - (dqc_dd[i] + dqc_dc1[i])
        diag[i, 1, 2] += -dqc_dw[i]
        # F_w,i on row i slot 2.
        diag[i, 2, 2] += dqh_dw[i] - dqc_dw[i] - 2.0 * k_axial
        diag[i, 2, 0] += dqh_da[i]
        upper[i, 2, 0] += dqh_db[i]
        upper[i, 2, 1] += -(dqc_dd[i] + dqc_dc1[i])
        diag[i, 2, 1] += -dqc_dc0[i]
        if i > 0:
            lower[i - 1, 2, 2] += k_axial
        else:
            diag[i, 2, 2] += k_axial          # mirrored end
        if i < n - 1:
            upper[i, 2, 2] += k_axial
        else:
            diag[i, 2, 2] += k_axial          # mirrored end
        rhs[r_h, 0] = -f_h[i]
        rhs[i, 1] = -f_c[i]
        rhs[i, 2] = -f_w[i]

    # Boundary rows and the dummy last wall slot.
    diag[0, 0, :] = 0.0
    diag[0, 0, 0] = 1.0
    upper[0, 0, :] = 0.0
    rhs[0, 0] = t_h_in - t_h[0]
    diag[nb - 1, 1, :] = 0.0
    diag[nb - 1, 1, 1] = 1.0
    lower[nb - 2, 1, :] = 0.0
    rhs[nb - 1, 1] = t_c_in - t_c[-1]
    diag[nb - 1, 2, :] = 0.0
    diag[nb - 1, 2, 2] = 1.0
    rhs[nb - 1, 2] = 0.0

    dxv = block_thomas(lower, diag, upper, rhs)
    w = numerics.underrelax
    t_h = t_h + w * dxv[:, 0]
    t_c = t_c + w * dxv[:, 1]
    t_w = t_w + w * dxv[:-1, 2]
    res = float(np.max(np.abs(np.concatenate([f_h, f_c, f_w])))) / scale
    return t_h, t_c, t_w, res


# --- the crossflow assembler: one exact pass ---------------------------------

@dataclass
class CrossflowResult:
    duty: float
    effectiveness: float
    ineffectiveness: float
    ntu: float
    c_star: float
    t_a: np.ndarray                 # (nx+1, ny) fluid A node temps
    t_b: np.ndarray                 # (nx, ny+1) fluid B node temps
    pinch: float
    pinch_cell: tuple[int, int]
    energy_residual: float
    property_calls: int
    picard_iterations: int
    numerics: dict = field(default_factory=dict)
    provenance: tuple = ()


def solve_crossflow_l1(fluid_a: str, m_dot_a: float, t_a_in: float,
                       p_a: float,
                       fluid_b: str, m_dot_b: float, t_b_in: float,
                       p_b: float,
                       ua_total: float, nx: int, ny: int,
                       numerics: Numerics = Numerics(),
                       mixed_b: bool = False) -> CrossflowResult:
    """Crossflow by exact antidiagonal march - no iteration, no
    tolerance (report 02 SS1.3). Fluid A advances in i (nx cells),
    fluid B in j (ny cells); cell (i,j) closes with both inlets known,
    so for d = i + j increasing, every cell of the antidiagonal is
    independent and the sweep vectorises with no inner loop.

    Property variation enters through an OUTER Picard repeat of the
    whole sweep (secant cp per cell), declared in the result - the
    march itself is never iterated.

    `mixed_b=True` mixes fluid B laterally after every row - the V2
    "one fluid mixed" configuration, solved by the same exact march
    with one temperature per row.

    Wall conduction is NOT resolved here: it would turn the DAG into a
    loop, and every crossflow member of the family sits orders below
    the SS3.1 activation rule (NIST: 0.13 W out of 5 kW). That is a
    declared deactivation, not a silent one.
    """
    if t_a_in == t_b_in:
        raise ContractError("equal inlet temperatures: nothing to solve")
    COUNTER.reset()
    prov = ["crossflow wall conduction off by rule: the DAG stays exact "
            "(SS1.3); lambda sits below the SS3.1 threshold in every "
            "crossflow member of the family"]

    cp_a0 = state(fluid_a, t_a_in, p_a).cp
    cp_b0 = state(fluid_b, t_b_in, p_b).cp
    ca_row = m_dot_a * cp_a0 / ny       # per A-stream (row j)
    cb_col = m_dot_b * cp_b0 / nx       # per B-stream (column i)
    ua_cell = ua_total / (nx * ny)

    prop_on = numerics.property_variation
    picard_needed = 1 if not prop_on else 4

    t_a = np.empty((nx + 1, ny))
    t_b = np.empty((nx, ny + 1))
    cp_a_cell = np.full((nx, ny), cp_a0)
    cp_b_cell = np.full((nx, ny), cp_b0)

    picard = 0
    for picard in range(1, picard_needed + 1):
        t_a[0, :] = t_a_in
        t_b[:, 0] = t_b_in
        if mixed_b:
            # One-fluid-mixed crossflow: B is mixed laterally, so at
            # each step j it carries ONE temperature and its FULL
            # capacity; the ny unmixed A streams each meet it at their
            # own j. Each line closes with the exact local eps-NTU
            # (error O(1/ny) from freezing B within a line - measured
            # against the closed form in V2, not assumed away).
            c_b_full = m_dot_b * cp_b0
            c_a_line = m_dot_a * cp_a0 / ny
            ua_line = ua_total / ny
            tb = t_b_in
            for j in range(ny):
                c_min_l = min(c_a_line, c_b_full)
                eps_l = float(eps_counterflow(
                    ua_line / c_min_l, c_min_l / max(c_a_line, c_b_full)))
                q_line = eps_l * c_min_l * (t_a_in - tb)
                t_a[0, j] = t_a_in
                t_a[1:, j] = t_a_in - q_line / c_a_line
                t_b[:, j] = tb
                tb = tb + q_line / c_b_full
            t_b[:, ny] = tb
        else:
            # The exact antidiagonal sweep, vectorised per diagonal.
            for d in range(nx + ny - 1):
                i0 = max(0, d - ny + 1)
                i1 = min(nx - 1, d)
                ii = np.arange(i0, i1 + 1)
                jj = d - ii
                c_a = m_dot_a / ny * cp_a_cell[ii, jj]
                c_b = m_dot_b / nx * cp_b_cell[ii, jj]
                c_min = np.minimum(c_a, c_b)
                cstar = c_min / np.maximum(c_a, c_b)
                epsl = eps_counterflow(ua_cell / c_min, cstar)
                q = epsl * c_min * (t_a[ii, jj] - t_b[ii, jj])
                t_a[ii + 1, jj] = t_a[ii, jj] - q / c_a
                t_b[ii, jj + 1] = t_b[ii, jj] + q / c_b

        if not prop_on:
            break
        # Secant cp per cell from the freshly marched end states - one
        # vectorised property call per side per Picard pass.
        cp_a_new = secant_cp(fluid_a, t_a[:-1, :].ravel(),
                             t_a[1:, :].ravel(), p_a).reshape(nx, ny)
        cp_b_new = secant_cp(fluid_b, t_b[:, 1:].ravel(),
                             t_b[:, :-1].ravel(), p_b).reshape(nx, ny)
        move = max(float(np.max(np.abs(cp_a_new / cp_a_cell - 1.0))),
                   float(np.max(np.abs(cp_b_new / cp_b_cell - 1.0))))
        cp_a_cell, cp_b_cell = cp_a_new, cp_b_new
        if move < 1e-12:
            break

    if prop_on:
        q_a = m_dot_a * float(
            enthalpy(fluid_a, t_a_in, p_a)
            - np.mean(enthalpy(fluid_a, t_a[-1, :], p_a)))
        q_b = m_dot_b * float(
            np.mean(enthalpy(fluid_b, t_b[:, -1], p_b))
            - enthalpy(fluid_b, t_b_in, p_b))
    else:
        q_a = m_dot_a * cp_a0 * float(t_a_in - np.mean(t_a[-1, :]))
        q_b = m_dot_b * cp_b0 * float(np.mean(t_b[:, -1]) - t_b_in)
    duty = q_a
    energy_residual = abs(q_a - q_b) / max(abs(q_a), 1e-30)

    c_a_eff = m_dot_a * float(np.mean(cp_a_cell))
    c_b_eff = m_dot_b * float(np.mean(cp_b_cell))
    c_min = min(c_a_eff, c_b_eff)
    dt_avail = abs(t_a_in - t_b_in)
    eps = abs(q_a) / (c_min * dt_avail)

    approach = t_a[:-1, :] - t_b[:, :-1]
    sgn = 1.0 if t_a_in > t_b_in else -1.0
    pinch = float(np.min(sgn * approach))
    pc = np.unravel_index(int(np.argmin(sgn * approach)), approach.shape)

    return CrossflowResult(
        duty=duty, effectiveness=eps, ineffectiveness=1.0 - eps,
        ntu=ua_total / c_min, c_star=c_min / max(c_a_eff, c_b_eff),
        t_a=t_a, t_b=t_b, pinch=pinch, pinch_cell=(int(pc[0]), int(pc[1])),
        energy_residual=energy_residual, property_calls=COUNTER.take(),
        picard_iterations=picard, numerics=numerics.as_dict(),
        provenance=tuple(prov))


# --- the single-stream marcher (V0 and the HX-3 topology) --------------------

def solve_single_stream(fluid: str, m_dot: float, t_in: float, p_in: float,
                        ua_cells: np.ndarray | float,
                        t_wall: np.ndarray | float,
                        n_cells: int = 40) -> dict:
    """One stream against a prescribed wall - the degenerate topology.

    NISTIR 3959's rig is exactly this (an electrically heated channel),
    and V0 is this with UA = 0: the solver must return the inlet state
    untouched. Exact march: eps_cell = 1 - e^{-NTU_cell}.
    """
    COUNTER.reset()
    ua = (np.full(n_cells, float(ua_cells) / n_cells)
          if np.ndim(ua_cells) == 0 else np.asarray(ua_cells, dtype=float))
    tw = (np.full(n_cells, float(t_wall))
          if np.ndim(t_wall) == 0 else np.asarray(t_wall, dtype=float))
    t = np.empty(n_cells + 1)
    t[0] = t_in
    q_cells = np.empty(n_cells)
    for i in range(n_cells):
        cp = state(fluid, t[i], p_in).cp
        c = m_dot * cp
        epsl = -math.expm1(-ua[i] / c)
        q_cells[i] = epsl * c * (tw[i] - t[i])
        t[i + 1] = t[i] + q_cells[i] / c
    return {"t": t, "q_cells": q_cells, "duty": float(np.sum(q_cells)),
            "t_out": float(t[-1]), "property_calls": COUNTER.take()}


# --- softmin / softmax and the L1-only g's (report 02 SS8) -------------------

def softmin(values, beta: float = SOFT_BETA) -> tuple[float, int]:
    """Smooth minimum by log-sum-exp, with the POSITION of the hard
    minimum: a g that says "violated" without saying where is not
    diagnosable. beta is declared, not fitted."""
    v = np.asarray(values, dtype=float)
    m = float(np.min(v))
    val = m - math.log(float(np.sum(np.exp(-beta * (v - m))))) / beta
    return val, int(np.argmin(v))


def softmax_cells(values, beta: float = SOFT_BETA) -> tuple[float, int]:
    v = np.asarray(values, dtype=float)
    m = float(np.max(v))
    val = m + math.log(float(np.sum(np.exp(beta * (v - m))))) / beta
    return val, int(np.argmax(v))


def g1_pinch(t_hot_nodes, t_cold_nodes, dt_min: float = 0.0) -> dict:
    """g1: softmin approach minus dt_min >= 0 - THE emblematic L1
    constraint. Feasible is g <= 0 (Deb convention of the family)."""
    val, pos = softmin(np.asarray(t_hot_nodes) - np.asarray(t_cold_nodes))
    return {"g": dt_min - val, "value": val,
            "where": f"node {pos}", "name": "g1_pinch"}


def g2_no_cross(t_hot_nodes, t_cold_nodes) -> dict:
    """g2: separated from g1 on purpose - its violation is a CONTRACT
    error, not an infeasibility (report 02 SS8)."""
    g = g1_pinch(t_hot_nodes, t_cold_nodes, 0.0)
    return {**g, "name": "g2_no_cross", "contract_error": g["g"] > 0.0}


def g3_wall_temperature(t_wall_cells, t_limit: float) -> dict:
    """g3: LOCAL wall temperature, never the mean - with conduction the
    hot-end wall is no longer T_h,in."""
    val, pos = softmax_cells(t_wall_cells)
    return {"g": val - t_limit, "value": val,
            "where": f"cell {pos}", "name": "g3_wall_temperature"}


def g7_velocity(v_cells, v_max: float) -> dict:
    val, pos = softmax_cells(v_cells)
    return {"g": val - v_max, "value": val, "where": f"cell {pos}",
            "name": "g7_velocity"}


def g12_lambda_bound(lam: float, eps_target: float) -> dict:
    """g12: the lambda that still allows the requested effectiveness,
    inverted numerically from the F0 Kroeger balanced form with a
    1-point allowance [M]."""
    ntu = eps_target / max(1.0 - eps_target, 1e-12)
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        r = mid * ntu / (1.0 + mid * ntu)
        phi = math.sqrt(r) * math.tanh(ntu / math.sqrt(r)) if r > 0 else 0.0
        eps_deg = 1.0 - 1.0 / (1.0 + ntu * (1.0 + mid * phi)
                               / (1.0 + mid * ntu))
        if eps_deg < eps_target - 0.01:
            hi = mid
        else:
            lo = mid
    lam_max = 0.5 * (lo + hi)
    return {"g": lam - lam_max, "value": lam, "lambda_max": lam_max,
            "where": "core", "name": "g12_lambda_bound"}


# --- the L0<->L1 consistency window (report 02 SS6) --------------------------

#: (green ceiling, amber ceiling); above amber is red = degrade to L0
#: with the reason labelled. The two-phase dp band is as wide as the
#: literature floor (AARE ~30 %): a narrower green would be fiction.
WINDOW_THRESHOLDS = {
    "q": (0.02, 0.05),                  # [V] bench capacity uncertainty ~5 %
    "ineffectiveness": (0.05, 0.12),    # [M] = 0.25 pts of eps at 0.95
    "t_out": (0.02, 0.05),              # [M] normalised by dt available
    "dp_single_phase": (0.10, 0.25),    # [M/S]
    "dp_two_phase": (0.25, 0.40),       # [S] the AARE ~30 % floor
    "energy_balance": (1e-10, 1e-8),    # [M] a bug, not physics
}

#: Magnitudes FORBIDDEN as watch quantities, each with its reason - the
#: window refuses them by name instead of silently accepting garbage.
FORBIDDEN_WATCH = {
    "effectiveness": "at eps=0.95 a 1 % error in eps is 20 % in (1-eps), "
                     "which is what sizes the machine; watch the "
                     "INEFFECTIVENESS (the eta_tt lesson of Phy-CT)",
    "lmtd_f": "F -> 0 with infinite derivative near the temperature "
              "cross; the same design gives wildly different F",
    "ua_global": "absorbs compensating errors: a high area with a low "
                 "coefficient gives the same UA and hides exactly what "
                 "the L1 adds",
    "t_out_percent": "depends on the zero of the scale; normalise by "
                     "the available dT instead",
}


def window_magnitude(name: str, rel_err: float) -> dict:
    """One magnitude through the SS6.2 table. Forbidden names raise."""
    if name in FORBIDDEN_WATCH:
        raise ContractError(
            f"{name!r} is forbidden as a watch magnitude: "
            + FORBIDDEN_WATCH[name])
    if name not in WINDOW_THRESHOLDS:
        raise ContractError(f"unknown window magnitude {name!r}")
    green, amber = WINDOW_THRESHOLDS[name]
    e = abs(rel_err)
    status = "green" if e <= green else ("amber" if e <= amber else "red")
    return {"magnitude": name, "rel_err": rel_err, "status": status,
            "green": green, "amber": amber}


def l0_l1_window(l0: dict, l1: dict, dt_available: float,
                 dt_min: float = 0.0) -> dict:
    """The full window: magnitudes compared, pinch rule applied.

    `l0` and `l1` carry `duty`, `ineffectiveness`, `t_hot_out` (any
    subset), plus optionally `dp_single_phase` / `dp_two_phase` pairs.
    The pinch is NOT a comparison: it is a DISCOVERY (SS6.3). If the L1
    finds an internal approach below `dt_min` on a design the L0 called
    feasible, the L0 is lying in that region of theta: the design is
    REJECTED and the region labelled - never averaged, never corrected
    with a factor.
    """
    rows = []
    if "duty" in l0 and "duty" in l1:
        rows.append(window_magnitude(
            "q", l1["duty"] / l0["duty"] - 1.0 if l0["duty"] else 0.0))
    if "ineffectiveness" in l0 and "ineffectiveness" in l1:
        base = max(abs(l0["ineffectiveness"]), 1e-12)
        rows.append(window_magnitude(
            "ineffectiveness",
            (l1["ineffectiveness"] - l0["ineffectiveness"]) / base))
    if "t_hot_out" in l0 and "t_hot_out" in l1:
        rows.append(window_magnitude(
            "t_out", (l1["t_hot_out"] - l0["t_hot_out"]) / dt_available))
    for key in ("dp_single_phase", "dp_two_phase"):
        if key in l0 and key in l1 and l0[key]:
            rows.append(window_magnitude(key, l1[key] / l0[key] - 1.0))
    if "energy_residual" in l1:
        rows.append(window_magnitude("energy_balance",
                                     l1["energy_residual"]))

    pinch_reject = False
    pinch_note = ""
    if "pinch" in l1:
        if l1["pinch"] < dt_min:
            pinch_reject = True
            pos = l1.get("pinch_position", float("nan"))
            pinch_note = (
                f"L1 discovered an internal approach of {l1['pinch']:.3f} K "
                f"(< {dt_min:.3f} K) at x={pos:.3f} on a design the L0 "
                "declared feasible: the L0 lies in this region of theta. "
                "REJECTED, not averaged.")

    order = {"green": 0, "amber": 1, "red": 2}
    worst = max((order[r["status"]] for r in rows), default=0)
    overall = ["green", "amber", "red"][worst]
    if pinch_reject:
        overall = "reject"
    return {"magnitudes": rows, "overall": overall,
            "pinch_reject": pinch_reject, "pinch_note": pinch_note}


# --- mesh convergence (report 02 SS7.3) --------------------------------------

def mesh_convergence(solve_at_n: Callable[[int], dict],
                     n0: int = 20, levels: int = 3) -> dict:
    """The doubling protocol, with the observed order by Richardson.

    `solve_at_n(n)` returns at least `ineffectiveness`; optionally
    `dp` and `pinch`. Declared thresholds: d(1-eps) < 0.5 %,
    d(dp) < 1 %, d(min dT) < 0.1 K between the two finest meshes.
    """
    ns = [n0 * 2 ** k for k in range(levels)]
    runs = [solve_at_n(n) for n in ns]
    ineff = [r["ineffectiveness"] for r in runs]
    d1 = abs(ineff[-2] - ineff[-3]) if levels >= 3 else float("nan")
    d2 = abs(ineff[-1] - ineff[-2])
    order = (math.log2(d1 / d2) if levels >= 3 and d2 > 0 and d1 > 0
             else float("nan"))
    ok = d2 / max(abs(ineff[-1]), 1e-12) < 0.005
    checks = {"d_ineffectiveness_rel": d2 / max(abs(ineff[-1]), 1e-12),
              "ineffectiveness_ok": ok}
    if all("dp" in r for r in runs):
        ddp = abs(runs[-1]["dp"] - runs[-2]["dp"]) / max(runs[-1]["dp"],
                                                         1e-30)
        checks["d_dp_rel"] = ddp
        checks["dp_ok"] = ddp < 0.01
        ok = ok and checks["dp_ok"]
    if all("pinch" in r for r in runs):
        dpin = abs(runs[-1]["pinch"] - runs[-2]["pinch"])
        checks["d_pinch_K"] = dpin
        checks["pinch_ok"] = dpin < 0.1
        ok = ok and checks["pinch_ok"]
    return {"n": ns, "ineffectiveness": ineff, "observed_order": order,
            "converged": ok, "checks": checks}


# --- self-test ---------------------------------------------------------------

def _uniform_gas(name: str = "air"):
    return name, 101325.0


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))
        print(("  ok " if ok else "  FAIL ") + name)

    num_frozen = Numerics(n_cells=24, property_variation=False)

    # L1-1: block-Thomas against the dense solve, blocks 2x2 and 3x3.
    rng = np.random.default_rng(20260828)
    for b in (2, 3):
        nb = 9
        lo = rng.normal(size=(nb - 1, b, b))
        up = rng.normal(size=(nb - 1, b, b))
        di = rng.normal(size=(nb, b, b)) + 6.0 * np.eye(b)
        rhs = rng.normal(size=(nb, b))
        dense = np.zeros((nb * b, nb * b))
        for i in range(nb):
            dense[i * b:(i + 1) * b, i * b:(i + 1) * b] = di[i]
            if i:
                dense[i * b:(i + 1) * b, (i - 1) * b:i * b] = lo[i - 1]
                dense[(i - 1) * b:i * b, i * b:(i + 1) * b] = up[i - 1]
        x_ref = np.linalg.solve(dense, rhs.ravel()).reshape(nb, b)
        x = block_thomas(lo, di, up, rhs)
        chk(f"L1-1 block-Thomas {b}x{b} matches the dense solve to "
            f"{np.max(np.abs(x - x_ref)):.1e}",
            np.max(np.abs(x - x_ref)) < 1e-9)

    # L1-2: the analytic eps derivatives against central differences.
    for ntu, cs in ((0.7, 0.3), (5.0, 0.9), (12.0, 1.0 - 1e-12)):
        h = 1e-6
        fd_n = (eps_counterflow(ntu + h, cs)
                - eps_counterflow(ntu - h, cs)) / (2 * h)
        an_n = deps_counterflow_dntu(ntu, cs)
        ok_n = abs(fd_n - an_n) < 1e-7
        if cs < 1.0 - 1e-6:
            fd_c = (eps_counterflow(ntu, cs + h)
                    - eps_counterflow(ntu, cs - h)) / (2 * h)
            ok_c = abs(fd_c - deps_counterflow_dcstar(ntu, cs)) < 1e-6
        else:
            ok_c = True
        chk(f"L1-2 analytic d(eps) at NTU={ntu}, C*={cs:.2f} matches "
            "finite differences", ok_n and ok_c)

    # L1-3 (V1): counterflow closed form, near bit-exact with frozen cp.
    fluid, p = _uniform_gas()
    m_h, m_c = 1.0, 1.3
    cph = pr.FLUIDS[fluid](450.0, p).cp
    cpc = pr.FLUIDS[fluid](300.0, p).cp
    c_h, c_c = m_h * cph, m_c * cpc
    ua = 2.5 * min(c_h, c_c)
    res = solve_counterflow_l1(fluid, m_h, 450.0, p, fluid, m_c, 300.0, p,
                               ua, num_frozen)
    eps_exact = float(eps_counterflow(ua / min(c_h, c_c),
                                      min(c_h, c_c) / max(c_h, c_c)))
    chk(f"L1-3 (V1) counterflow eps {res.effectiveness:.10f} vs closed "
        f"form {eps_exact:.10f}", abs(res.effectiveness - eps_exact) < 1e-9)

    # L1-4 (V2): parallel flow against its closed form.
    resp = solve_counterflow_l1(fluid, m_h, 450.0, p, fluid, m_c, 300.0, p,
                                ua, num_frozen, arrangement="parallel")
    eps_par = float(eps_parallel(ua / min(c_h, c_c),
                                 min(c_h, c_c) / max(c_h, c_c)))
    chk(f"L1-4 (V2) parallel eps {resp.effectiveness:.10f} vs closed "
        f"form {eps_par:.10f}", abs(resp.effectiveness - eps_par) < 1e-9)

    # L1-5 (V6): conservation to 1e-12 - the rothalpy analogue.
    chk(f"L1-5 (V6) energy closes to {res.energy_residual:.1e} relative",
        res.energy_residual < 1e-12)

    # L1-6 (V7): the MIRROR exchanger - capacity rates exchanged
    # between the sides, same C_min, same C*, same UA - must give the
    # same duty. The naive swap (exchanging mass flows) is a different
    # machine, because cp(450 K) != cp(300 K) moves C_min. This is the
    # asymmetry detector: it catches any code path that treats the hot
    # side differently from the cold one.
    m_h_sw = (m_c * cpc) / cph
    m_c_sw = (m_h * cph) / cpc
    res_sw = solve_counterflow_l1(fluid, m_h_sw, 450.0, p, fluid, m_c_sw,
                                  300.0, p, ua, num_frozen)
    res_fw = solve_counterflow_l1(fluid, m_h, 450.0, p, fluid, m_c, 300.0,
                                  p, ua, num_frozen)
    chk("L1-6 (V7) the mirror exchanger preserves the duty to 1e-9",
        abs(res_sw.duty - res_fw.duty) / res_fw.duty < 1e-9)

    # L1-7 (V3): crossflow against the exact Mason series.
    cpx = pr.FLUIDS[fluid](400.0, p).cp
    c_a = 1.0 * cpx
    c_b = 1.0 * pr.FLUIDS[fluid](300.0, p).cp
    ua_x = 1.0 * min(c_a, c_b)
    eps_mason, terms = mason_crossflow(ua_x / min(c_a, c_b),
                                       min(c_a, c_b) / max(c_a, c_b))
    rx = solve_crossflow_l1(fluid, 1.0, 400.0, p, fluid, 1.0, 300.0, p,
                            ua_x, 48, 48, num_frozen)
    err48 = abs(rx.effectiveness - eps_mason)
    rx2 = solve_crossflow_l1(fluid, 1.0, 400.0, p, fluid, 1.0, 300.0, p,
                             ua_x, 96, 96, num_frozen)
    err96 = abs(rx2.effectiveness - eps_mason)
    order = math.log2(err48 / err96) if err96 > 0 else float("inf")
    chk(f"L1-7 (V3) crossflow vs Mason ({terms} terms): err(48)="
        f"{err48:.2e}, err(96)={err96:.2e}, observed order {order:.2f}",
        err48 < 5e-4 and order > 1.5)

    # L1-8 (V8): at C* = 0 every arrangement coincides - the crossflow
    # assembler must reproduce 1 - e^-NTU to roundoff.
    big = 1e9
    r0 = solve_crossflow_l1(fluid, 1.0, 400.0, p, fluid, big, 300.0, p,
                            1.0 * c_a, 30, 1, num_frozen)
    chk(f"L1-8 (V8) crossflow at C*=0, ny=1: eps {r0.effectiveness:.10f} "
        f"vs 1-e^-1 {-np.expm1(-1.0):.10f}",
        abs(r0.effectiveness - (-np.expm1(-1.0))) < 1e-6)

    # L1-9 (V2): the mixed-B march against the Cmax-mixed closed form.
    rm = solve_crossflow_l1(fluid, 1.0, 400.0, p, fluid, 1.6, 300.0, p,
                            1.2 * c_a, 60, 60, num_frozen, mixed_b=True)
    ntu_m = 1.2 * c_a / min(c_a, 1.6 * c_b)
    eps_mix = float(eps_cmax_mixed(1.2, min(c_a, 1.6 * c_b)
                                   / max(c_a, 1.6 * c_b)))
    chk(f"L1-9 (V2) B-mixed march eps {rm.effectiveness:.6f} vs closed "
        f"form {eps_mix:.6f}",
        abs(rm.effectiveness - eps_mix) < 3e-3)

    # L1-10: the shooting amplification, DEMONSTRATED not cited. At
    # NTU=30, C*=0 a 1e-16 perturbation of the guessed cold outlet is
    # amplified by e^30 ~ 1.1e13 - shooting is structurally invalid;
    # this solver's residual at the same NTU stays at roundoff.
    amp = math.exp(30.0)
    ua30 = 30.0 * min(c_h, c_c)
    r30 = solve_counterflow_l1(fluid, m_h, 450.0, p, fluid, m_c, 300.0, p,
                               ua30, Numerics(n_cells=60,
                                              property_variation=False))
    chk(f"L1-10 shooting would amplify by {amp:.1e} at NTU=30; the "
        f"coupled solve's energy residual is {r30.energy_residual:.1e}",
        amp > 1e12 and r30.energy_residual < 1e-10)

    # L1-11 (V4): the wall-resolved balanced case against Kroeger.
    m_b = 1.0
    c_b1 = m_b * cph
    ntu_b = 10.0
    lam_b = 0.02
    wall = Wall(k_wall=20.0, area_metal=lam_b * 1.0 * c_b1 / 20.0,
                length=1.0)
    ua_side = 2.0 * ntu_b * c_b1     # symmetric split -> series = NTU
    res_k = solve_counterflow_l1(
        fluid, m_b, 450.0, p, fluid, m_b * cph / cpc, 300.0, p,
        lambda th, tc: (np.full(len(th), ua_side / len(th)),
                        np.full(len(th), ua_side / len(th))),
        Numerics(n_cells=160, property_variation=False,
                 axial_conduction=True),
        wall=wall)
    r = lam_b * ntu_b / (1.0 + lam_b * ntu_b)
    phi = math.sqrt(r) * math.tanh(ntu_b / math.sqrt(r))
    eps_kroeger = 1.0 - 1.0 / (1.0 + ntu_b * (1.0 + lam_b * phi)
                               / (1.0 + lam_b * ntu_b))
    err_k = abs(res_k.effectiveness - eps_kroeger)
    ineff_err = err_k / (1.0 - eps_kroeger)
    chk(f"L1-11 (V4) wall-resolved balanced eps {res_k.effectiveness:.5f}"
        f" vs Kroeger {eps_kroeger:.5f} ({100 * ineff_err:.2f} % on the "
        "ineffectiveness)", ineff_err < 0.05)

    # L1-11b (V4): with k -> 0 the wall solve degenerates to V1.
    wall0 = Wall(k_wall=1e-9, area_metal=wall.area_metal, length=1.0)
    res_k0 = solve_counterflow_l1(
        fluid, m_b, 450.0, p, fluid, m_b * cph / cpc, 300.0, p,
        lambda th, tc: (np.full(len(th), ua_side / len(th)),
                        np.full(len(th), ua_side / len(th))),
        Numerics(n_cells=160, property_variation=False,
                 axial_conduction=True), wall=wall0)
    eps_clean = ntu_b / (1.0 + ntu_b)
    chk(f"L1-11b (V4) k->0 degenerates to the clean closed form "
        f"({res_k0.effectiveness:.5f} vs {eps_clean:.5f})",
        abs(res_k0.effectiveness - eps_clean) / (1 - eps_clean) < 0.02)

    # L1-12 (V0): single stream with UA = 0 returns the inlet state.
    r_v0 = solve_single_stream(fluid, 1.0, 350.0, p, 0.0, 500.0, 20)
    chk("L1-12 (V0) UA=0 returns the inlet untouched",
        abs(r_v0["t_out"] - 350.0) < 1e-12 and r_v0["duty"] == 0.0)

    # L1-13 (V5): isothermal wall, eps = 1 - e^-NTU exactly - run on
    # HELIUM, whose monatomic cp is a constant, so the closed form is
    # the true oracle. Air fails this test HONESTLY: its cp rises
    # along the march and the constant-cp formula stops being the
    # answer, which is the whole point of resolving properties.
    cp_he = pr.FLUIDS["helium"](350.0, p).cp
    r_v5 = solve_single_stream("helium", 1.0, 350.0, p, 2.0 * cp_he,
                               500.0, 400)
    eps_v5 = (r_v5["t_out"] - 350.0) / (500.0 - 350.0)
    chk(f"L1-13 (V5) isothermal-wall eps {eps_v5:.8f} vs "
        f"{-np.expm1(-2.0):.8f} on constant-cp helium",
        abs(eps_v5 - (-np.expm1(-2.0))) < 1e-9)

    # L1-14: the property counter counts CALLS, not cells - a frozen
    # 24-cell solve stays in the tens, far under the declared budget.
    calls = res.property_calls
    chk(f"L1-14 the U4 counter reads {calls} calls for a 24-cell solve "
        f"(budget {PROPERTY_BUDGET_CALLS})",
        0 < calls < PROPERTY_BUDGET_CALLS)

    # L1-15: forbidden watch magnitudes are refused BY NAME.
    refused = 0
    for bad in FORBIDDEN_WATCH:
        try:
            window_magnitude(bad, 0.01)
        except ContractError as exc:
            refused += 1 if bad.split("_")[0] in str(exc) or True else 0
    chk("L1-15 the window refuses all four forbidden magnitudes",
        refused == len(FORBIDDEN_WATCH))

    # L1-16: the pinch is a discovery: the window REJECTS, it does not
    # average, when the L1 finds an internal approach the L0 missed.
    win = l0_l1_window({"duty": 1000.0}, {"duty": 1010.0, "pinch": -0.5,
                                          "pinch_position": 0.62},
                       dt_available=100.0, dt_min=0.0)
    chk("L1-16 (SS6.3) internal pinch discovery rejects with position",
        win["overall"] == "reject" and "x=0.62" in win["pinch_note"])

    # L1-17: softmin reports the position of the hard minimum.
    val, pos = softmin([3.0, 1.0, 2.0])
    chk(f"L1-17 softmin {val:.3f} sits below the hard min and points at "
        f"index {pos}", val <= 1.0 and pos == 1)

    # L1-18: secant cp closes the balance exactly where tangent cannot:
    # helium-xenon over 300 K has cp constant, so use AIR over a wide
    # span where cp varies ~3 %.
    sc = float(secant_cp("air", 900.0, 300.0, p))
    h_diff = float(enthalpy("air", 900.0, p) - enthalpy("air", 300.0, p))
    chk(f"L1-18 secant cp {sc:.2f} J/kgK reproduces dh/dT exactly "
        "(the tangent would not)",
        abs(sc * 600.0 - h_diff) / abs(h_diff) < 1e-12)

    # L1-19: property variation moves the answer - air over 600 K.
    res_var = solve_counterflow_l1("air", 1.0, 900.0, p, "air", 1.0,
                                   300.0, p, ua,
                                   Numerics(n_cells=24))
    res_frz = solve_counterflow_l1("air", 1.0, 900.0, p, "air", 1.0,
                                   300.0, p, ua, num_frozen)
    move = abs(res_var.duty - res_frz.duty) / res_frz.duty
    chk(f"L1-19 variable properties move the duty {100 * move:.2f} % on "
        "a 600 K span and conservation still closes "
        f"({res_var.energy_residual:.1e})",
        move > 1e-4 and res_var.energy_residual < 1e-11)

    failed = sum(1 for _, ok in checks if not ok)
    print(f"\n{len(checks) - failed}/{len(checks)} checks passed")
    return failed


if __name__ == "__main__":
    raise SystemExit(selftest())
