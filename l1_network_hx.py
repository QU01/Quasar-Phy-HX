"""QUASAR Phy-HX - layer L1: the network (F5).

The third assembler of report 02 SS1.1: a real A/C evaporator or
condenser is a DIRECTED GRAPH of tubes - distributor, circuits, mixing
collector - not a mesh. The global unknowns are few (the circuit mass
flows and the mixing enthalpies) and they are solved by Newton on that
reduced vector, with the EXACT march inside every tube. This is also
where the thermal-hydraulic loop closes: the flow split depends on the
pressure drop, which depends on the heat absorbed, which depends on
the flow - and that loop is where the Ledinegg excursion lives.

Structural decisions, all from report 02 SS2:

1. **State variables are (p, h), never (p, T).** At saturation
   dT/dh|p = 0 and a Newton in T goes blind; in (p, h) the
   parametrisation is bijective and smooth through the phase change.
   Zone detection is BY ENTHALPY against the local h_f(p), h_g(p) -
   detecting by temperature fails as soon as there is pressure drop.
2. **Boundary INSERTED, not zone switched.** When h crosses h_f or
   h_g inside a cell, the cell is split in two and each piece closes
   with its own eps-NTU; the boundary position is an OUTPUT. This is
   the ACHP pattern: moving-boundary architecture was rejected for
   v0.1 because its advantage (few dynamic states) does not exist in
   steady state while its pathology (zone switching at exactly the
   degenerate thetas where the optimizer lives) remains.
3. **Quality clamps declared at x in [-0.05, 1.05]** so g(theta)
   stays finite on degenerate designs instead of throwing - which is
   what breaks a 10^4-point LHS. Clamped cells are LABELLED.
4. **Sub-relaxation on the flow loop, declared.** The continuity
   residual with phase change is non-monotone (more flow -> more
   single-phase dp but possibly less two-phase dp): that is the
   Ledinegg signature and it is treated as physics, not as a solver
   bug. g10 measures the branch slope and reports its sign.

The wet surface has its OWN GATE (H8): the enthalpy-potential closure
runs only if the declared Lewis factor sits in the measured
0.92-1.62 band and the psychrometrics stay inside their range. A wet
evaporator that fails its gate comes out in DECLARED DRY MODE - the
family invariant is "not pretending", so the failure is printed in
the provenance, never absorbed.

What stays [?] and is refused by name:
- The Wojtan-Ursenbacher-Thome dryout boundaries (x_di, x_de) are
  paywalled; `g6_dryout_fraction` REFUSES to produce a number rather
  than inventing one (the panel-D decision of F3, kept here).
- The two-phase distribution in headers is a local flow-pattern
  phenomenon that a 1-D balance cannot see: the header network is
  single-phase, and the two-phase split is declared uncertainty plus
  a design constraint, not a model (report 02 SS3.2).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from interfaces_hx import ContractError, InfeasibleDesign, NotConverged
import closures_hx as cl
import l1_hx as l1
import refrigerants_hx as rf
import twophase_hx as tp
import wet_surface_hx as ws

# --- frozen numbers ----------------------------------------------------------

QUALITY_CLAMP = (-0.05, 1.05)   # [M] report 02 SS2.4 recipe 4, declared
SUBRELAX_FLOW = 0.5             # [M] SS2.4 recipe 5, declared
CIRCUIT_NEWTON_MAX = 40         # [M]
CIRCUIT_TOL = 1.0e-9            # [M] relative dp imbalance
BOUNDARY_BISECT = 30            # [M] iterations for the inserted boundary
WALL_PASSES = 2                 # [M] wall-temperature refinement passes
FIN_COUPLING_MAX = 5            # [M] outer passes of the fin loop
FIN_COUPLING_RELAX = 0.5        # [M]
HEADER_MAX = 200                # [M]
HEADER_TOL = 1.0e-12
HEADER_DP_OUT_LIMIT = 0.30      # [S] the published rule: below this the
#                                 capacity loss stays under 3 % (g9)
G8_DELTA_DEFAULT = 0.15         # [M] allowed flow non-uniformity
DT_SUPERHEAT_SEED = 2.0         # [M] first guess for the Chen nucleate arm

#: h = 0 at saturated liquid at the DATUM pressure (the circuit inlet).
#: Differences of h are all that ever enters a balance; h_f(p) away
#: from the datum is integrated with the local liquid cp. [M]
DATUM_NOTE = ("enthalpy datum: h=0 at saturated liquid at the circuit "
              "inlet pressure; h_f(p) via local liquid cp [M]")


def _smoothstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)


# --- the (p, h) refrigerant state --------------------------------------------

@dataclass(frozen=True)
class RefState:
    pressure: float
    enthalpy: float
    t_sat: float
    temperature: float
    quality: float              # clamped, see `clamped`
    quality_raw: float
    zone: str                   # "subcooled" | "two_phase" | "superheated"
    h_f: float
    h_g: float
    clamped: bool
    sat: rf.SaturationState


def ref_state(fluid, p_pa: float, h: float, p_datum: float) -> RefState:
    """The (p, h) -> state map, zone detected BY ENTHALPY (recipe 2)."""
    l1.COUNTER.calls += 1
    t_sat = float(rf.t_sat(p_pa, fluid))
    t_sat_datum = float(rf.t_sat(p_datum, fluid))
    sat = rf.saturation(t_sat, fluid)
    cp_l = sat.liquid.cp
    cp_v = sat.vapour.cp
    h_f = cp_l * (t_sat - t_sat_datum)
    h_g = h_f + sat.h_fg
    x_raw = (h - h_f) / sat.h_fg
    x = min(max(x_raw, QUALITY_CLAMP[0]), QUALITY_CLAMP[1])
    clamped = x != x_raw
    if h < h_f:
        zone = "subcooled"
        t = t_sat - (h_f - h) / cp_l
    elif h > h_g:
        zone = "superheated"
        t = t_sat + (h - h_g) / cp_v
    else:
        zone = "two_phase"
        t = t_sat
    return RefState(p_pa, h, t_sat, t, x, x_raw, zone, h_f, h_g,
                    clamped, sat)


def _two_phase_state(rs: RefState, g_flux: float, d: float,
                     heat_flux: float = 0.0,
                     dt_superheat: float = DT_SUPERHEAT_SEED
                     ) -> tp.TwoPhaseState:
    s = rs.sat
    x = min(max(rs.quality, 0.0), 1.0)
    return tp.TwoPhaseState(
        quality=x, mass_flux=g_flux, diameter=d,
        rho_l=s.liquid.rho, rho_v=s.vapour.rho,
        mu_l=s.liquid.mu, mu_v=s.vapour.mu,
        k_l=s.liquid.k, cp_l=s.liquid.cp, pr_l=s.liquid.prandtl,
        h_fg=s.h_fg, sigma=s.surface_tension, p_reduced=s.p_reduced,
        heat_flux=heat_flux, dt_superheat=max(dt_superheat, 0.0))


def _h_refrigerant(rs: RefState, g_flux: float, d: float,
                   boiling: bool, dt_superheat: float,
                   smoothing_dx: float) -> tuple[float, str]:
    """Local refrigerant-side coefficient by zone, C1-blended.

    Two-phase: Chen (boiling) or Shah (condensation). Single phase:
    Gnielinski with the family's laminar blend. Across the zone
    boundaries the coefficient is blended over +-smoothing_dx in
    quality (report 02 SS2.2): a stepped h(x) gives Q(theta) corners
    and breaks invariant 2.
    """
    s = rs.sat

    def single(ph: pr_like, x_side: str) -> float:
        st = s.liquid if x_side == "liquid" else s.vapour
        re = g_flux * d / st.mu
        nu = cl.nusselt_internal(re, st.prandtl)
        return float(nu) * st.k / d

    def two(xq: float) -> tuple[float, str]:
        rs2 = rs if 0.0 <= rs.quality <= 1.0 else rs
        st2 = _two_phase_state(rs2, g_flux, d,
                               dt_superheat=dt_superheat)
        st2 = tp.TwoPhaseState(**{**st2.__dict__,
                                  "quality": min(max(xq, 1e-6), 1 - 1e-6)})
        if boiling:
            r = tp.chen_boiling(st2)
        else:
            r = tp.shah_condensation(st2)
        return r.h_conv, r.source

    x = rs.quality_raw
    dx = smoothing_dx
    if x <= -dx:
        return single(None, "liquid"), "Gnielinski (liquid)"
    if x >= 1.0 + dx:
        return single(None, "vapour"), "Gnielinski (vapour)"
    if x < dx:                       # liquid <-> two-phase band
        w = _smoothstep((x + dx) / (2 * dx))
        h2, src = two(max(x, 1e-6))
        h1 = single(None, "liquid")
        return (1 - w) * h1 + w * h2, f"blend liquid/{src}"
    if x > 1.0 - dx:                 # two-phase <-> vapour band
        w = _smoothstep((x - (1.0 - dx)) / (2 * dx))
        h2, src = two(min(x, 1 - 1e-6))
        h1 = single(None, "vapour")
        return (1 - w) * h1 + w * h2, f"blend {src}/vapour"
    return two(x)


pr_like = object     # (typing placeholder; the closures take no state here)


def _dpdz(rs: RefState, g_flux: float, d: float) -> tuple[float, str]:
    """Frictional gradient: MSH in two-phase (exact at both ends, the
    cheapest correctness check there is), Fanning single-phase."""
    x = rs.quality_raw
    if 0.0 < x < 1.0:
        r = tp.muller_steinhagen_heck(_two_phase_state(rs, g_flux, d))
        return r.dpdz, r.source
    st = rs.sat.liquid if x <= 0.0 else rs.sat.vapour
    re = g_flux * d / st.mu
    f = cl.fanning_internal(re)
    return 4.0 * f * g_flux ** 2 / (2.0 * st.rho * d), "Fanning"


def _rho_momentum(rs: RefState) -> float:
    """Homogeneous density for the acceleration term. [M]"""
    x = min(max(rs.quality_raw, 0.0), 1.0)
    s = rs.sat
    return 1.0 / (x / s.vapour.rho + (1.0 - x) / s.liquid.rho)


# --- the wet-surface gate (H8) -----------------------------------------------

@dataclass(frozen=True)
class WetGate:
    passed: bool
    mode: str                   # "wet" | "dry_declared"
    reasons: tuple[str, ...]
    lewis: float


def wet_gate(t_air_in: float, w_humidity: float, t_cold_min: float,
             lewis: float = 1.0) -> WetGate:
    """The gate of report 02 architecture item 3: enthalpy-potential
    machinery runs ONLY when its own assumptions hold. A wet solve
    that fails the gate comes out in DECLARED dry mode - "no
    fingiendo" (family invariant 3)."""
    reasons: list[str] = []
    ok_le, notes = ws.check_lewis_factor(lewis)
    if not ok_le:
        reasons.extend(notes)
    if w_humidity < 0.0:
        reasons.append(f"humidity ratio {w_humidity} < 0")
    for t in (t_air_in, t_cold_min):
        if not ws.saturation_pressure_in_range(t):
            reasons.append(f"psychrometrics out of range at {t:.1f} K")
    if w_humidity > 0.0 and t_air_in > 273.15:
        dew = ws.dew_point(t_air_in, w_humidity)
        if t_cold_min >= dew:
            reasons.append(
                f"surface never reaches the dew point ({t_cold_min:.1f} K "
                f">= {dew:.1f} K): the coil is dry, wet mode is moot")
    passed = not reasons
    return WetGate(passed, "wet" if passed else "dry_declared",
                   tuple(reasons), lewis)


# --- the tube march ----------------------------------------------------------

@dataclass(frozen=True)
class TubeSpec:
    """One tube (or one straight run) with its slice of air."""

    fluid: str                  # refrigerant name
    d_inner: float              # [m]
    length: float               # [m]
    n_cells: int
    area_inner: float           # [m2] refrigerant-side surface
    ua_air: float               # [W/K] eta_o*h*A of the air side, whole tube
    m_dot_air: float            # [kg/s] air crossing this tube
    t_air_in: float             # [K]
    w_humidity: float = 0.0     # [kg/kg] humidity ratio of the air
    wall_resistance: float = 0.0    # [K/W] whole tube
    lewis: float = 1.0


@dataclass
class TubeResult:
    duty_air: float             # [W] heat REMOVED FROM (or given to) air
    duty_ref: float             # [W] refrigerant enthalpy change * m_dot
    p_out: float
    h_out: float
    state_out: RefState
    superheat_out: float        # [K], 0 if not superheated
    subcool_out: float
    dp_friction: float
    dp_acceleration: float
    boundaries: tuple           # ((kind, position_m), ...)
    clamped_cells: int
    latent_duty: float          # [W] latent part (wet cells only)
    condensate_kg_s: float
    wet_cells: int
    t_wall_mean: float
    gate: WetGate | None
    cells: list = field(default_factory=list)
    provenance: tuple = ()


def _cell_exchange(rs: RefState, spec: TubeSpec, m_dot_ref: float,
                   frac: float, t_air: float, m_air: float,
                   gate: WetGate | None, boiling: bool,
                   smoothing_dx: float,
                   q_extra_per_len: float = 0.0) -> dict:
    """One cell (a FRACTION `frac` of the tube), exactly closed.

    Wall temperature refined in WALL_PASSES fixed-point passes: the
    Chen nucleate arm and the wet switch both need it, and both are
    re-evaluated after the first estimate rather than trusted."""
    g_flux = m_dot_ref / (math.pi * spec.d_inner ** 2 / 4.0)
    a_i = spec.area_inner * frac
    ua_o = spec.ua_air * frac
    r_w = (spec.wall_resistance / frac) if spec.wall_resistance else 0.0
    cp_air = ws.moist_air_cp(spec.w_humidity) \
        if spec.w_humidity > 0 else 1006.0
    c_air = m_air * cp_air

    t_wall = 0.5 * (rs.temperature + t_air)
    q = 0.0
    wet = False
    latent = 0.0
    h_src = ""
    for _ in range(WALL_PASSES):
        dt_sh = abs(t_wall - rs.t_sat)
        h_ref, h_src = _h_refrigerant(rs, g_flux, spec.d_inner, boiling,
                                      dt_sh, smoothing_dx)
        ua_i = h_ref * a_i
        wet = (gate is not None and gate.passed
               and t_wall < ws.dew_point(t_air, spec.w_humidity)
               and spec.w_humidity > 0.0)
        if wet:
            # Enthalpy potential (report 01 SS6): the air-side driving
            # force is h_air - h_sat(T_wall); the air-side conductance
            # converts through cp_m and the Lewis correction.
            h_air_in = ws.moist_air_enthalpy(t_air, spec.w_humidity)
            h_s_wall = ws.h_sat_air(t_wall)
            ntu_h = ua_o / (cp_air * m_air)
            eps_h = -math.expm1(-ntu_h)
            q_air_max = m_air * (h_air_in - h_s_wall)
            f_le = ws.lewis_correction_factor(0.3, gate.lewis)
            q_o = eps_h * q_air_max * f_le
            # couple to the refrigerant side through the wall:
            # q = (t_wall - t_ref)/(r_wall + 1/ua_i) must equal q_o.
            r_i = 1.0 / ua_i + r_w
            q = q_o
            t_wall_new = rs.temperature + q * r_i
            sensible = eps_h * c_air * (t_air - t_wall)
            latent = max(q - max(sensible, 0.0), 0.0)
        else:
            ua = 1.0 / (1.0 / ua_i + r_w + 1.0 / ua_o)
            if rs.zone == "two_phase":
                epsl = -math.expm1(-ua / c_air)      # C* = 0
                q = epsl * c_air * (t_air - rs.temperature)
            else:
                cp_ref = (rs.sat.liquid.cp if rs.zone == "subcooled"
                          else rs.sat.vapour.cp)
                c_ref = m_dot_ref * cp_ref
                c_min = min(c_air, c_ref)
                epsl = float(l1.eps_counterflow(
                    ua / c_min, c_min / max(c_air, c_ref)))
                q = epsl * c_min * (t_air - rs.temperature)
            latent = 0.0
            t_wall_new = rs.temperature + q * (1.0 / ua_i + r_w)
        t_wall = 0.5 * (t_wall + t_wall_new)

    q_ref = q + q_extra_per_len * frac * spec.length
    dpdz, dp_src = _dpdz(rs, g_flux, spec.d_inner)
    return {"q_air": q, "q_ref": q_ref, "latent": latent, "wet": wet,
            "t_wall": t_wall, "h_source": h_src, "dpdz": dpdz,
            "dp_source": dp_src, "g_flux": g_flux}


def march_tube(spec: TubeSpec, m_dot_ref: float, p_in: float, h_in: float,
               p_datum: float | None = None,
               gate: WetGate | None = None,
               smoothing_dx: float = 0.02,
               q_extra: float = 0.0) -> TubeResult:
    """March one tube in (p, h), inserting zone boundaries.

    The refrigerant state is known at the inlet and the air is fresh
    at every cell: the dependency graph is a DAG, so this is a MARCH,
    not a boundary-value problem - marching is legitimate here and
    forbidden in counterflow, and the difference is structural, not
    stylistic. `q_extra` [W] is the tube-to-tube fin conduction source
    (positive = heat INTO this tube's refrigerant), distributed along
    the length by the coupling loop.
    """
    if p_datum is None:
        p_datum = p_in
    p, h = p_in, h_in
    m_air_cell = spec.m_dot_air / spec.n_cells
    frac0 = 1.0 / spec.n_cells
    q_extra_per_len = q_extra / spec.length

    duty_air = duty_ref = latent_total = 0.0
    dp_fric = dp_acc = 0.0
    clamped = 0
    wet_cells = 0
    boundaries: list[tuple[str, float]] = []
    cells: list[dict] = []
    t_wall_acc = 0.0
    z = 0.0

    for i in range(spec.n_cells):
        remaining = frac0
        while remaining > 1e-12:
            rs = ref_state(spec.fluid, p, h, p_datum)
            if rs.clamped:
                clamped += 1
            boiling = spec.t_air_in > rs.temperature
            ex = _cell_exchange(rs, spec, m_dot_ref, remaining,
                                spec.t_air_in, m_air_cell
                                * (remaining / frac0),
                                gate, boiling, smoothing_dx,
                                q_extra_per_len)
            h_trial = h + ex["q_ref"] / m_dot_ref
            # ---- boundary insertion (recipe 3) ----
            crossed = None
            for h_b, kind in ((rs.h_f, "x=0"), (rs.h_g, "x=1")):
                lo, hi = sorted((h, h_trial))
                if lo < h_b < hi:
                    crossed = (h_b, kind)
                    break
            if crossed is None:
                frac_used = remaining
                ex_used = ex
                h_new = h_trial
            else:
                h_b, kind = crossed
                # h is nearly linear in the area fraction (the cell is
                # small), so a secant from the linear estimate lands in
                # a few steps; the loop is capped, not trusted.
                frac_used = remaining * (h_b - h) / (h_trial - h)
                ex_used = ex
                for _ in range(12):
                    frac_used = min(max(frac_used, 1e-9), remaining)
                    ex_used = _cell_exchange(
                        rs, spec, m_dot_ref, frac_used, spec.t_air_in,
                        m_air_cell * (frac_used / frac0), gate, boiling,
                        smoothing_dx, q_extra_per_len)
                    h_mid = h + ex_used["q_ref"] / m_dot_ref
                    if abs(h_mid - h_b) < 1e-9 * abs(rs.sat.h_fg):
                        break
                    frac_used *= (h_b - h) / max(h_mid - h, 1e-30)
                h_new = h_b
                boundaries.append(
                    (kind, z + frac_used / frac0 * spec.length / spec.n_cells))

            length_used = frac_used * spec.length
            dp_f = ex_used["dpdz"] * length_used
            rho_in_m = _rho_momentum(rs)
            rs_out = ref_state(spec.fluid, p, h_new, p_datum)
            rho_out_m = _rho_momentum(rs_out)
            dp_a = ex_used["g_flux"] ** 2 * (1.0 / rho_out_m
                                             - 1.0 / rho_in_m)
            duty_air += ex_used["q_air"]
            duty_ref += ex_used["q_ref"]
            latent_total += ex_used["latent"]
            wet_cells += 1 if ex_used["wet"] else 0
            t_wall_acc += ex_used["t_wall"] * frac_used
            dp_fric += dp_f
            dp_acc += dp_a
            p -= dp_f + dp_a
            if p <= 0.0:
                raise InfeasibleDesign(
                    "pressure ran out inside the tube",
                    where=f"z={z:.3f} m", value=p)
            h = h_new
            z += length_used
            cells.append({"z": z, "p": p, "h": h, "x": rs_out.quality,
                          "zone": rs_out.zone, "t_ref": rs_out.temperature,
                          "t_wall": ex_used["t_wall"],
                          "h_source": ex_used["h_source"],
                          "dp_source": ex_used["dp_source"],
                          "clamped": rs_out.clamped,
                          "wet": ex_used["wet"]})
            remaining -= frac_used

    out = ref_state(spec.fluid, p, h, p_datum)
    superheat = max(out.temperature - out.t_sat, 0.0) \
        if out.zone == "superheated" else 0.0
    subcool = max(out.t_sat - out.temperature, 0.0) \
        if out.zone == "subcooled" else 0.0
    condensate = latent_total / ws.H_G0_WATER if latent_total > 0 else 0.0
    prov = [DATUM_NOTE]
    if gate is not None and not gate.passed:
        prov.append("wet gate FAILED -> DECLARED DRY MODE: "
                    + "; ".join(gate.reasons))
    return TubeResult(
        duty_air=duty_air, duty_ref=duty_ref, p_out=p, h_out=h,
        state_out=out, superheat_out=superheat, subcool_out=subcool,
        dp_friction=dp_fric, dp_acceleration=dp_acc,
        boundaries=tuple(boundaries), clamped_cells=clamped,
        latent_duty=latent_total, condensate_kg_s=condensate,
        wet_cells=wet_cells,
        t_wall_mean=t_wall_acc / max(z / spec.length, 1e-12) if z else 0.0,
        gate=gate, cells=cells, provenance=tuple(prov))


# --- the circuit graph -------------------------------------------------------

@dataclass
class CircuitResult:
    m_dots: np.ndarray
    dp: np.ndarray
    tubes: list                 # list of lists of TubeResult
    duty_air: float
    h_mix_out: float            # mixing-collector enthalpy
    mass_residual: float
    ledinegg_slopes: np.ndarray
    iterations: int
    converged: bool
    provenance: tuple = ()


def solve_circuits(circuits: list[list[TubeSpec]], m_dot_total: float,
                   p_in: float, h_in: float,
                   gate: WetGate | None = None,
                   q_extra: np.ndarray | None = None) -> CircuitResult:
    """Newton on the COUPLING vector (report 02 SS1.4): the circuit
    mass flows, with the exact march inside each tube. Residuals: the
    parallel circuits must share one pressure drop; the flows must
    sum to the total. Sub-relaxed (SUBRELAX_FLOW, declared) because
    the residual is non-monotone with phase change - the Ledinegg
    signature, treated as physics."""
    j = len(circuits)
    if j < 1:
        raise ContractError("need at least one circuit")
    qx = np.zeros(j) if q_extra is None else np.asarray(q_extra, float)
    m = np.full(j, m_dot_total / j)

    def dp_of(jc: int, m_j: float) -> tuple[float, list]:
        p, h = p_in, h_in
        results = []
        for spec in circuits[jc]:
            r = march_tube(spec, m_j, p, h, p_datum=p_in, gate=gate,
                           q_extra=qx[jc] / len(circuits[jc]))
            results.append(r)
            p, h = r.p_out, r.h_out
        return p_in - p, results

    it = 0
    converged = False
    slopes = np.zeros(j)
    dps = np.zeros(j)
    tube_results: list = [None] * j
    for it in range(1, CIRCUIT_NEWTON_MAX + 1):
        for jc in range(j):
            dps[jc], tube_results[jc] = dp_of(jc, m[jc])
        if j == 1:
            converged = True
            break
        imb = float(np.max(np.abs(dps - np.mean(dps)))
                    / max(np.mean(dps), 1e-30))
        if imb < CIRCUIT_TOL:
            converged = True
            break
        # Inside the loop the slope is the turbulent estimate
        # 1.8*dp/m - cheap and always the right sign, so the
        # sub-relaxed step converges; the TRUE branch slopes (the
        # Ledinegg diagnostic) are measured once, on the converged
        # split, by finite difference.
        slope_est = 1.8 * dps / m
        target = float(np.mean(dps))
        dm = np.where(np.abs(slope_est) > 1e-30,
                      (target - dps) / slope_est, 0.0)
        dm -= np.mean(dm)               # keep the total exactly
        m = m + SUBRELAX_FLOW * dm
        m = np.maximum(m, 1e-6 * m_dot_total)
        m *= m_dot_total / np.sum(m)

    # The Ledinegg diagnostic: true branch slopes, finite difference,
    # measured once on the converged split.
    for jc in range(j):
        dpp, _ = dp_of(jc, m[jc] * (1.0 + 1e-4))
        slopes[jc] = (dpp - dps[jc]) / (1e-4 * m[jc])

    h_mix = float(np.sum(m * np.array([tr[-1].h_out
                                       for tr in tube_results]))
                  / m_dot_total)
    duty_air = float(np.sum([sum(t.duty_air for t in tr)
                             for tr in tube_results]))
    mass_res = abs(float(np.sum(m)) - m_dot_total) / m_dot_total
    return CircuitResult(
        m_dots=m, dp=dps, tubes=tube_results, duty_air=duty_air,
        h_mix_out=h_mix, mass_residual=mass_res,
        ledinegg_slopes=slopes, iterations=it, converged=converged,
        provenance=(f"flow loop sub-relaxed at {SUBRELAX_FLOW} "
                    "(declared, SS2.4 recipe 5)",))


# --- tube-to-tube fin conduction (the 23 % effect) ---------------------------

def fin_coupled_capacity(circuits: list[list[TubeSpec]],
                         m_dot_total: float, p_in: float, h_in: float,
                         k_fin: float, fin_cross_area: float,
                         tube_pitch: float, fin_cut: bool,
                         gate: WetGate | None = None) -> dict:
    """The NIST finding (report 02 SS3.1 [V]): what degrades a
    finned-tube evaporator is not longitudinal conduction along the
    tube (0.13 W out of 5 kW) but TUBE-TO-TUBE conduction through the
    shared fin - 23 % of capacity between two evaporators identical
    except for a fin cut, at 16.7 K of unequal superheat.

    Model [M]: one conductance K = k_fin * A_cross / pitch between
    adjacent circuits' mean wall temperatures, applied as an enthalpy
    source on the receiving refrigerant and a sink on the giving one,
    re-marched in a relaxed outer loop. `fin_cut=True` sets K = 0 -
    the cut is a design parameter, exactly as the report asks.
    No standard code models this (report 02 gap 12); this one carries
    it as a first-order estimate and says so.
    """
    j = len(circuits)
    k_coupling = 0.0 if fin_cut else k_fin * fin_cross_area / tube_pitch
    q_extra = np.zeros(j)
    result = None
    for _ in range(FIN_COUPLING_MAX):
        result = solve_circuits(circuits, m_dot_total, p_in, h_in,
                                gate=gate, q_extra=q_extra)
        t_wall = np.array([np.mean([t.t_wall_mean for t in tr])
                           for tr in result.tubes])
        q_new = np.zeros(j)
        for a in range(j - 1):
            q_ab = k_coupling * (t_wall[a + 1] - t_wall[a])
            q_new[a] += q_ab
            q_new[a + 1] -= q_ab
        if np.max(np.abs(q_new - q_extra)) < 1e-3:
            q_extra = q_new
            break
        q_extra = (1 - FIN_COUPLING_RELAX) * q_extra \
            + FIN_COUPLING_RELAX * q_new
    return {"result": result, "q_fin": q_extra,
            "coupling_W_per_K": k_coupling,
            "note": "tube-to-tube fin conduction, first-order model [M] "
                    "over the NIST measurement [V]; no standard code "
                    "carries it (report 02 gap 12)"}


# --- the header network (report 02 SS3.2) ------------------------------------

def solve_header_network(n_lateral: int, m_dot: float, rho: float,
                         d_header_in: float, d_header_out: float,
                         r_lateral: float,
                         arrangement: str = "U",
                         k_recovery: float = 0.6,
                         f_darcy: float = 0.02,
                         pitch: float = 0.02) -> dict:
    """Dividing + combining header as a hydraulic NETWORK, not an
    empirical factor: in inverse design the maldistribution must come
    out as a CONSEQUENCE of the geometry the optimizer is moving - a
    fudge factor would hide exactly the design variable being
    explored (the header diameter).

    Bajura & Jones is the canonical model [S]; its full equations
    remain [?] (report 02 gap 6), so the momentum-recovery coefficient
    `k_recovery` and the friction factor are [M] and printed with the
    result. Single-phase ONLY: the two-phase split is a flow-pattern
    phenomenon a 1-D balance cannot see - declared, not modelled.
    """
    if arrangement not in ("U", "Z"):
        raise ContractError("arrangement must be 'U' or 'Z'")
    a_in = math.pi * d_header_in ** 2 / 4.0
    a_out = math.pi * d_header_out ** 2 / 4.0
    frac = np.full(n_lateral, 1.0 / n_lateral)
    for it in range(HEADER_MAX):
        m_lat = m_dot * frac
        # flow remaining in the supply header AFTER lateral k.
        m_sup = m_dot - np.cumsum(m_lat)
        m_sup_in = np.concatenate([[m_dot], m_sup[:-1]])
        v_in = m_sup_in / (rho * a_in)
        v_out_next = m_sup / (rho * a_in)
        # static-pressure regain in the dividing header [M] minus
        # friction along the pitch.
        dp_seg_sup = k_recovery * 0.5 * rho * (v_in ** 2
                                               - v_out_next ** 2) \
            - f_darcy * (pitch / d_header_in) * 0.5 * rho * v_in ** 2
        p_sup = np.concatenate([[0.0], np.cumsum(dp_seg_sup)])[:-1]
        # combining header: flow accumulates towards the outlet.
        m_com = np.cumsum(m_lat[::-1])[::-1] if arrangement == "Z" \
            else np.cumsum(m_lat)
        v_com = m_com / (rho * a_out)
        dp_seg_com = (k_recovery * 0.5 * rho * v_com ** 2 * 0.0
                      + f_darcy * (pitch / d_header_out)
                      * 0.5 * rho * v_com ** 2
                      + 0.5 * rho * np.gradient(v_com) * v_com)
        if arrangement == "Z":
            p_com = -(np.concatenate([[0.0],
                                      np.cumsum(dp_seg_com)])[:-1])
        else:
            p_com = -(np.cumsum(dp_seg_com[::-1])[::-1] - dp_seg_com)
        dp_lat = p_sup - p_com
        dp_lat = dp_lat - np.min(dp_lat) \
            + r_lateral * (m_dot / n_lateral) ** 2
        m_new = np.sqrt(np.maximum(dp_lat, 1e-30) / r_lateral)
        frac_new = m_new / np.sum(m_new)
        move = float(np.max(np.abs(frac_new - frac)))
        frac = (1 - SUBRELAX_FLOW) * frac + SUBRELAX_FLOW * frac_new
        if move < HEADER_TOL:
            break
    m_lat = m_dot * frac
    uniformity = float(np.min(m_lat) / np.mean(m_lat))
    dp_total = float(np.mean(dp_lat) + np.sum(np.abs(dp_seg_com)))
    dp_out_frac = float(np.sum(np.abs(dp_seg_com)) / max(dp_total, 1e-30))
    return {"m_lateral": m_lat, "uniformity_min_over_mean": uniformity,
            "dp_outlet_header_fraction": dp_out_frac,
            "iterations": it + 1,
            "note": "k_recovery and f are [M]; Bajura-Jones full "
                    "equations remain [?] (gap 6). Single-phase only: "
                    "the two-phase split is declared uncertainty, "
                    "not a model (SS3.2)."}


# --- the L1-only constraints of the network ----------------------------------

def g4_superheat(superheat_out: float, sh_min: float) -> dict:
    return {"g": sh_min - superheat_out, "value": superheat_out,
            "where": "circuit outlet", "name": "g4_superheat"}


def g5_subcool(subcool_out: float, sc_min: float) -> dict:
    return {"g": sc_min - subcool_out, "value": subcool_out,
            "where": "condenser outlet", "name": "g5_subcool"}


def g6_dryout_fraction(*_args, **_kw):
    """REFUSED, with the reason: the Wojtan x_di/x_de boundaries are
    paywalled [?] and the family does not ship what it has not read.
    Publishing a dryout fraction from an invented boundary would be a
    number wearing a lab coat."""
    raise ContractError(
        "g6 (dryout fraction) cannot be evaluated: the Wojtan-"
        "Ursenbacher-Thome transition boundaries (x_di, x_de) are [?] "
        "- paywalled, not read - and the family does not invent "
        "boundaries. See guardrails_hx.panel_d_two_phase_locus, which "
        "records the same refusal.")


def g8_uniformity(m_dots, delta: float = G8_DELTA_DEFAULT) -> dict:
    m = np.asarray(m_dots, dtype=float)
    val, pos = l1.softmin(m / np.mean(m))
    return {"g": (1.0 - delta) - val, "value": val,
            "where": f"branch {pos}", "name": "g8_uniformity"}


def g9_header_dp(dp_outlet_fraction: float) -> dict:
    """The PUBLISHED rule [S]: outlet-header dp under 30 % of the
    total keeps the capacity loss under 3 %."""
    return {"g": dp_outlet_fraction - HEADER_DP_OUT_LIMIT,
            "value": dp_outlet_fraction, "where": "outlet header",
            "name": "g9_header_dp"}


def g10_ledinegg(slopes) -> dict:
    """Feasible when every branch has d(dp)/d(m) > 0. Needs the
    closed thermal-hydraulic loop: this is the constraint that
    justifies the network's cost (report 02 SS8)."""
    val, pos = l1.softmin(slopes)
    return {"g": -val, "value": val, "where": f"branch {pos}",
            "name": "g10_ledinegg"}


def g11_frost(t_wall_cells) -> dict:
    val, pos = l1.softmin(np.asarray(t_wall_cells) - ws.T_FREEZE)
    return {"g": -val, "value": val, "where": f"cell {pos}",
            "name": "g11_frost"}


# --- self-test ---------------------------------------------------------------

def _evap_spec(n_cells: int = 12, ua_air: float = 90.0,
               t_air: float = 300.0, w: float = 0.0) -> TubeSpec:
    return TubeSpec(fluid="R134a", d_inner=7.0e-3, length=6.0,
                    n_cells=n_cells, area_inner=math.pi * 7.0e-3 * 6.0,
                    ua_air=ua_air, m_dot_air=0.25, t_air_in=t_air,
                    w_humidity=w)


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))
        print(("  ok " if ok else "  FAIL ") + name)

    p_evap = float(rf.p_sat(278.15, "R134a"))       # ~5 degC

    # N1: zone detection by ENTHALPY, and the declared clamp.
    st = ref_state("R134a", p_evap, 0.5 * 1.9e5, p_evap)
    chk(f"N1 (p,h) state: zone {st.zone}, x {st.quality:.3f}, T = T_sat",
        st.zone == "two_phase" and abs(st.temperature - st.t_sat) < 1e-9)
    st_lo = ref_state("R134a", p_evap, -1.0e5, p_evap)
    chk(f"N1b a degenerate h clamps to x={st_lo.quality:.2f} and is "
        "LABELLED, not thrown",
        st_lo.clamped and st_lo.quality == QUALITY_CLAMP[0])

    # N2: the march conserves energy and drops pressure.
    l1.COUNTER.reset()
    spec = _evap_spec()
    m_ref = 0.010
    r = march_tube(spec, m_ref, p_evap, 0.3 * st.sat.h_fg)
    bal = abs(r.duty_ref - m_ref * (r.h_out - 0.3 * st.sat.h_fg)) \
        / max(abs(r.duty_ref), 1e-30)
    chk(f"N2 the march closes its energy balance to {bal:.1e} and "
        f"drops {r.dp_friction + r.dp_acceleration:.0f} Pa",
        bal < 1e-12 and r.dp_friction > 0.0)
    calls = l1.COUNTER.take()
    chk(f"N2b the U4 counter reads {calls} property calls for the tube",
        0 < calls < l1.PROPERTY_BUDGET_CALLS)

    # N3: the x = 1 boundary is INSERTED and its position published.
    spec_long = _evap_spec(n_cells=16, ua_air=400.0)
    r3 = march_tube(spec_long, 0.004, p_evap, 0.7 * st.sat.h_fg)
    kinds = [k for k, _ in r3.boundaries]
    chk(f"N3 boundary insertion: {r3.boundaries} with superheat "
        f"{r3.superheat_out:.2f} K",
        "x=1" in kinds and r3.superheat_out > 0.0
        and r3.state_out.zone == "superheated")

    # N4: C1 continuity - sweep h_in across the x=1 boundary and the
    # duty must have no steps in its slope (invariant 2; the smoothing
    # band of SS2.2 is doing the work).
    hs = np.linspace(0.88, 1.12, 15) * st.sat.h_fg
    qs = np.array([march_tube(_evap_spec(n_cells=8), 0.008, p_evap,
                              float(hh)).duty_air for hh in hs])
    slopes = np.diff(qs) / np.diff(hs)
    jump = float(np.max(np.abs(np.diff(slopes)))
                 / max(np.max(np.abs(slopes)), 1e-30))
    chk(f"N4 dQ/dh has no steps across the zone boundary (max relative "
        f"slope jump {jump:.2f})", jump < 0.35)

    # N5: three identical circuits split evenly to 1e-9; a throttled
    # one starves and g8 sees it, with the branch named.
    circuits = [[_evap_spec(n_cells=8)] for _ in range(3)]
    cr = solve_circuits(circuits, 0.024, p_evap, 0.3 * st.sat.h_fg)
    spread = float(np.max(np.abs(cr.m_dots / np.mean(cr.m_dots) - 1.0)))
    chk(f"N5 identical circuits split evenly (spread {spread:.1e}, "
        f"dp balanced in {cr.iterations} its)",
        spread < 1e-6 and cr.converged)
    throttled = [[_evap_spec(n_cells=8)],
                 [TubeSpec(**{**_evap_spec(n_cells=8).__dict__,
                              "d_inner": 5.0e-3,
                              "area_inner": math.pi * 5e-3 * 6.0})],
                 [_evap_spec(n_cells=8)]]
    cr2 = solve_circuits(throttled, 0.024, p_evap, 0.3 * st.sat.h_fg)
    g8 = g8_uniformity(cr2.m_dots)
    chk(f"N5b the throttled branch starves ({cr2.m_dots[1] / np.mean(cr2.m_dots):.2f} of the mean) "
        f"and g8 points at it ({g8['where']})",
        cr2.m_dots[1] < np.min(cr2.m_dots[[0, 2]])
        and g8["where"] == "branch 1")

    # N6: mass conserves in the graph (V6, second half) and the
    # Ledinegg slopes are measured and positive here.
    g10 = g10_ledinegg(cr.ledinegg_slopes)
    chk(f"N6 mass residual {cr.mass_residual:.1e}; branch slopes all "
        f"positive (softmin {g10['value']:.2e} Pa s/kg at {g10['where']})",
        cr.mass_residual < 1e-12 and g10["g"] < 0.0)

    # N7: the header network - even split with fat headers, and
    # narrowing the OUTLET header degrades uniformity (the g9 physics).
    fat = solve_header_network(12, 0.05, 1200.0, 0.05, 0.05, 5.0e8)
    thin = solve_header_network(12, 0.05, 1200.0, 0.05, 0.008, 5.0e8)
    chk(f"N7 headers: fat uniformity {fat['uniformity_min_over_mean']:.4f}"
        f" -> thin outlet {thin['uniformity_min_over_mean']:.4f}, g9 "
        f"fraction {thin['dp_outlet_header_fraction']:.2f}",
        fat["uniformity_min_over_mean"] > 0.999
        and thin["uniformity_min_over_mean"]
        < fat["uniformity_min_over_mean"])

    # N8: the wet gate. A valid humid case runs WET with latent duty;
    # an out-of-band Lewis factor fails the gate and the solve comes
    # out in DECLARED dry mode - printed, not silent.
    gate_ok = wet_gate(300.0, 0.012, 278.0, lewis=1.0)
    r_wet = march_tube(_evap_spec(w=0.012), 0.010, p_evap,
                       0.3 * st.sat.h_fg, gate=gate_ok)
    chk(f"N8 wet gate PASSED: {r_wet.wet_cells} wet cells, latent "
        f"{r_wet.latent_duty:.0f} W of {r_wet.duty_air:.0f} W, "
        f"condensate {3600 * r_wet.condensate_kg_s:.2f} kg/h",
        gate_ok.passed and r_wet.wet_cells > 0
        and 0 < r_wet.latent_duty < r_wet.duty_air)
    gate_bad = wet_gate(300.0, 0.012, 278.0, lewis=2.5)
    r_dry = march_tube(_evap_spec(w=0.012), 0.010, p_evap,
                       0.3 * st.sat.h_fg, gate=gate_bad)
    declared = any("DECLARED DRY MODE" in p for p in r_dry.provenance)
    chk("N8b Lewis 2.5 fails the gate -> declared dry mode, zero wet "
        "cells, reason printed",
        not gate_bad.passed and r_dry.wet_cells == 0 and declared)

    # N9: the tube-to-tube fin mechanism, run the way NIST ran the
    # bench. At FIXED mass flow the model shows a near-wash (+1.3 %
    # measured here first): the giving tube's two-phase length grows
    # as fast as the receiving tube's shrinks. The 23 % loss appears
    # under the TEST PROTOCOL - a TXV holds the exit superheat and the
    # mass flow is the free variable. Fin conduction drains the
    # superheating tube's wall, so holding 10 K of superheat forces
    # its flow DOWN, and capacity follows. The receiving tube, kept
    # two-phase, shows the published diagnostic signature: its
    # refrigerant dp RISES (higher quality) [V].
    tube_a = TubeSpec(fluid="R134a", d_inner=9.5e-3, length=4.0,
                      n_cells=10,
                      area_inner=math.pi * 9.5e-3 * 4.0, ua_air=400.0,
                      m_dot_air=0.25, t_air_in=300.0)  # the superheater
    tube_b = _evap_spec(n_cells=10, ua_air=70.0)    # stays two-phase
    m_b = 0.012
    k_coup = 200.0 * 1.1e-3 / 0.025                 # k A_cross / pitch

    def pair(cut: bool, m_a: float):
        q = 0.0
        ra = rb = None
        for _ in range(5):
            ra = march_tube(tube_a, m_a, p_evap, 0.3 * st.sat.h_fg,
                            q_extra=-q)
            rb = march_tube(tube_b, m_b, p_evap, 0.3 * st.sat.h_fg,
                            q_extra=+q)
            k_eff = 0.0 if cut else k_coup
            q_new = k_eff * (ra.t_wall_mean - rb.t_wall_mean)
            if abs(q_new - q) < 1e-3:
                q = q_new
                break
            q = 0.5 * (q + q_new)
        return ra, rb, q

    def m_for_superheat(cut: bool, target: float = 10.0):
        lo, hi = 0.006, 0.024
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            try:
                sh = pair(cut, mid)[0].superheat_out
            except InfeasibleDesign:
                sh = 0.0        # flow so high the pressure ran out
            if sh > target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    m_cut = m_for_superheat(True)
    m_unc = m_for_superheat(False)
    ra_c, rb_c, _ = pair(True, m_cut)
    ra_u, rb_u, q_fin = pair(False, m_unc)
    cap_cut = ra_c.duty_air + rb_c.duty_air
    cap_unc = ra_u.duty_air + rb_u.duty_air
    d_cap = cap_unc / cap_cut - 1.0
    chk(f"N9 at fixed 10 K superheat (the TXV protocol) the fin "
        f"conduction ({q_fin:.0f} W) forces the flow down "
        f"({1000 * m_cut:.2f} -> {1000 * m_unc:.2f} g/s) and capacity "
        f"follows: {100 * d_cap:+.2f} % (NIST sign: uncut loses)",
        q_fin > 0.0 and m_unc < m_cut and d_cap < -0.005)
    dp_b_c = rb_c.dp_friction + rb_c.dp_acceleration
    dp_b_u = rb_u.dp_friction + rb_u.dp_acceleration
    chk(f"N9b the diagnostic signature [V]: the receiving tube stays "
        f"two-phase (x {rb_c.state_out.quality:.2f} -> "
        f"{rb_u.state_out.quality:.2f}) and its dp RISES "
        f"({dp_b_c:.0f} -> {dp_b_u:.0f} Pa)",
        rb_u.state_out.quality > rb_c.state_out.quality
        and dp_b_u > dp_b_c)

    # N10: g6 is REFUSED with the Wojtan reason, not faked.
    try:
        g6_dryout_fraction()
        refused = False
    except ContractError as exc:
        refused = "Wojtan" in str(exc) and "[?]" in str(exc)
    chk("N10 the dryout fraction refuses to exist without the Wojtan "
        "boundaries (declared [?])", refused)

    # N11: g4/g5/g11 report value AND position.
    g4 = g4_superheat(r3.superheat_out, 5.0)
    g11 = g11_frost([275.0, 271.0, 278.0])
    chk(f"N11 g4 {'feasible' if g4['g'] <= 0 else 'violated'} "
        f"({g4['value']:.1f} K); g11 names {g11['where']}",
        "where" in g4 and g11["where"] == "cell 1" and g11["g"] > 0.0)

    failed = sum(1 for _, ok in checks if not ok)
    print(f"\n{len(checks) - failed}/{len(checks)} checks passed")
    return failed


if __name__ == "__main__":
    raise SystemExit(selftest())
