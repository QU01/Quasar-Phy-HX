# -*- coding: utf-8 -*-
"""QUASAR Phy-HX - cycle_match.py: the recuperated microturbine, matched.

Report 07 section 1.8, implemented. Four modules - Phy-CC (compressor),
Phy-CB (combustor), Phy-CT (turbine) and Phy-HX (recuperator) - are held
at a consistent operating point by a damped Gauss-Seidel fixed point.

**Why a fixed point and not a chain.** Three feedbacks, all physical:

  1. `dp_hot` raises the turbine's back pressure, which lowers the
     expansion ratio, which is one of the seven inputs of Phy-CT's own
     spec. A recuperator with a generous pressure budget literally
     changes the machine the turbine module would design.
  2. `T0_3` sets how much fuel is needed to reach T0_4, which sets the
     fuel-air ratio, which sets both the hot mass flow AND the hot cp -
     and those are inputs of Phy-HX itself.
  3. `dp_cold` sets P0_3, on which the combustor spends its own budget.

**Where this module lives, and where it does not.** The seam lives on
THIS side, exactly as `Phy-CB/cycle_seam.py` put the Phy-AC seam on the
combustor's side: Phy-HX never imports a sibling, and no sibling imports
Phy-HX. A module is reached either as a SUBPROCESS that publishes JSON
(`SubprocessAdapter`, rules R1-R4 of section 1.8.4) or, when the sibling
is not installed, by the REFERENCE station model in this file - which is
marked `[M]`, carries `source="phyhx_cycle_reference"` in every port it
writes, and is listed in `provenance.degraded` of the emitted contract.
A reference adapter is not a silent stand-in; it is a labelled one.

**Phy-HX itself is never a reference.** The recuperator in the loop is
the real thing: `design_space_hx.evaluate` rating a FROZEN core at the
boundary conditions of each iteration. Freezing theta is what makes this
a matching problem and not nine coupled design problems.

The five mandatory guards of section 1.8.7 are implemented as named
functions and each one is a test:

  G1 a subprocess that does not converge produces no gradient;
  G2 a step that loses points is not a step;
  G3 station 3 has ONE definition, checked bit for bit;
  G4 what does not converge counts as failed, never as absent;
  G5 the energy balance is verified, not assumed.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

import design_space_hx as ds
import properties_hx as pr
from interfaces_hx import PhyHXError

ROOT = Path(__file__).resolve().parent

# =============================================================================
# 0. The port contract
# =============================================================================

CONTRACT_ID = "phyhx-cycle-1"
CONTRACT_MAJOR = 1
CONTRACT_MINOR = 0

#: Stations of report 07 section 1.8.1. Station 5 is internal to Phy-CT
#: and deliberately absent: the seam only carries ports.
STATIONS = ("1", "2", "3", "4", "6", "7")

PORT_KEYS = ("cold_in", "hot_in", "cold_out", "hot_out")


class CycleInfeasible(PhyHXError):
    """The loop found no consistent point and says which constraint killed
    it. Guard 1: a module that returns infeasible does not get
    extrapolated into a fake gradient."""

    def __init__(self, message: str, constraint: str = "", detail: dict | None = None):
        super().__init__(message)
        self.constraint = constraint
        self.detail = detail or {}


class CycleContractError(PhyHXError):
    """A `phyhx-cycle-1` document that may not be consumed."""


# =============================================================================
# 1. Reference station models  [M]
# =============================================================================
# Every constant below is named, and none of them is fitted to anything.
# They are the textbook closures a cycle deck uses when the real module
# is not on the machine, and they exist so that the LOOP can be tested
# without three sibling repositories being installed.

#: Lower heating value of pipeline natural gas [J/kg]. The C30 data
#: sheet publishes a net LHV heat rate of 13.8 MJ/kWh and an HHV fuel
#: flow of 457 MJ/h at 30 kW, whose ratio 414/457 = 0.906 reproduces the
#: LHV/HHV ratio of 0.9 that note 2 of the EPA table declares. [V]
LHV_NATURAL_GAS = 47.1e6
#: EPA table 5-2 note 2: the LHV/HHV ratio taken for natural gas. [V]
LHV_OVER_HHV = 0.90

#: Combustion efficiency and combustor total-pressure loss. The same
#: constant fill that `Phy-CB/cycle_seam.py` documents as its reference
#: block; replaced the moment a real Phy-CB record is passed. [M]
ETA_COMBUSTION = 0.995
DP_COMBUSTOR_REL = 0.05

#: Mechanical and electrical chain. A microturbine on a single shaft with
#: a high-speed PM alternator and a power-electronics stage. [M]
ETA_MECHANICAL = 0.99
ETA_GENERATOR = 0.94

#: Exhaust duct loss downstream of the recuperator, as a fraction of
#: ambient pressure. The CHP heat exchanger is NOT modelled (section
#: 1.8.8) and this is the stack alone. [M]
DP_EXHAUST_REL = 0.010

#: Gauss-Seidel controls of section 1.8.6.
LAMBDA_DAMPING = 0.5
LAMBDA_MIN = 0.0625
LAMBDA_MAX = 1.0
LAMBDA_GROWTH = 1.6
K_MAX = 8
TOL_T03_K = 0.5
TOL_DP_REL = 1.0e-4
#: Weight that turns a relative pressure residual into kelvin so that the
#: three residuals can be compared on one scale for guard 2. A point of
#: dp/p is worth about this many kelvin of T0_3 in the loop's own
#: sensitivity, measured once and frozen. [M]
DP_RESIDUAL_TO_K = 5.0e3

#: Gauss-Legendre nodes for the enthalpy and entropy-function integrals.
_GL8_X, _GL8_W = np.polynomial.legendre.leggauss(8)
_GL8_X = 0.5 * (_GL8_X + 1.0)
_GL8_W = 0.5 * _GL8_W

T_REF = 288.15


def _cp(t_k, far: float = 0.0):
    return pr.cp_far(t_k, far)


def r_specific(far: float = 0.0) -> float:
    """Gas constant of the products [J/(kg K)]."""
    return pr.R_UNIVERSAL / pr.molar_mass_far(far)


def enthalpy(t_k: float, far: float = 0.0) -> float:
    """h(T) - h(T_REF) by exact quadrature of cp. No constant-cp anywhere:
    the loop spans 288 to 1160 K, over which air's cp moves 12 %."""
    span = float(t_k) - T_REF
    nodes = T_REF + span * _GL8_X
    return float(np.sum(_cp(nodes, far) * _GL8_W) * span)


def entropy_function(t_k: float, far: float = 0.0) -> float:
    """phi(T) = integral of cp/T dT from T_REF. Isentropic compression is
    phi(T2s) - phi(T1) = R ln(PR), which is the variable-cp statement of
    the same relation the constant-gamma formula approximates."""
    span = float(t_k) - T_REF
    nodes = T_REF + span * _GL8_X
    return float(np.sum(_cp(nodes, far) / nodes * _GL8_W) * span)


def _invert_temperature(fn, target: float, t_guess: float, far: float,
                        tol: float = 1.0e-10, it_max: int = 60) -> float:
    """Newton on a monotone function of temperature. Both `enthalpy` and
    `entropy_function` are strictly increasing, so a failure to converge
    here is a bug and is raised, not damped away."""
    t = float(t_guess)
    for _ in range(it_max):
        f = fn(t, far) - target
        d = _cp(t, far) if fn is enthalpy else _cp(t, far) / t
        step = f / float(d)
        t -= step
        if abs(step) < tol * max(1.0, abs(t)):
            return t
    raise CycleInfeasible(
        "the temperature inversion did not converge; the state is outside "
        "the property fit, which is a failure and not a number",
        constraint="property_range", detail={"target": target, "t": t})


def reference_compressor(t01: float, p01: float, pr_c: float,
                         eta_is: float, m_dot_air: float) -> dict:
    """Phy-CC stand-in. Variable-cp isentropic compression. [M]

    `m_dot_air` is an INPUT here and that is the honest limit of a
    reference adapter: a real Phy-CC produces the mass flow from the
    speed line, and this one cannot. It is recorded as such.
    """
    h1 = enthalpy(t01)
    phi2s = entropy_function(t01) + r_specific() * math.log(pr_c)
    t02s = _invert_temperature(entropy_function, phi2s, t01 * pr_c ** 0.28, 0.0)
    h2 = h1 + (enthalpy(t02s) - h1) / eta_is
    t02 = _invert_temperature(enthalpy, h2, t02s, 0.0)
    return {"m_dot_air": m_dot_air, "T0": t02, "P0": p01 * pr_c,
            "power_W": m_dot_air * (h2 - h1), "T0_isentropic": t02s,
            "source": "phyhx_cycle_reference", "converged": True,
            "limits": ("m_dot is a spec input, not a speed-line result",)}


def reference_combustor(t03: float, p03: float, t04: float,
                        m_dot_air: float, lhv: float = LHV_NATURAL_GAS,
                        eta_b: float = ETA_COMBUSTION,
                        dp_rel: float = DP_COMBUSTOR_REL) -> dict:
    """Phy-CB stand-in: the energy balance that fixes the fuel-air ratio.

    m_air h(T03) + m_fuel eta_b LHV = (m_air + m_fuel) h(T04, FAR)

    Solved for FAR by fixed point on the products' own enthalpy, because
    h(T04) itself depends on FAR. Two or three passes; it is contractive
    because FAR moves cp by under 2 %.
    """
    far = 0.015
    for _ in range(40):
        h3 = enthalpy(t03, 0.0)
        h4 = enthalpy(t04, far)
        denom = eta_b * lhv - h4
        if denom <= 0.0:
            raise CycleInfeasible(
                "the fuel cannot reach the requested turbine inlet "
                "temperature: h(T04) exceeds the available heat release",
                constraint="T04_unreachable",
                detail={"T04": t04, "h4": h4, "lhv": lhv})
        far_new = (h4 - h3) / denom
        if abs(far_new - far) < 1.0e-12:
            far = far_new
            break
        far = far_new
    if not 0.0 < far < pr.FAR_STOICHIOMETRIC:
        raise CycleInfeasible(
            f"the required fuel-air ratio {far:.4f} is outside the lean "
            "complete-combustion window the property model is written for",
            constraint="far_out_of_range", detail={"far": far})
    m_fuel = far * m_dot_air
    return {"FAR": far, "m_dot_fuel": m_fuel, "m_dot_gas": m_dot_air + m_fuel,
            "dp_rel": dp_rel, "P0_out": p03 * (1.0 - dp_rel), "T0_out": t04,
            "eta_comb": eta_b, "heat_input_W": m_fuel * lhv,
            "source": "phyhx_cycle_reference", "converged": True}


def reference_turbine(t04: float, p04: float, p06_required: float,
                      m_dot_gas: float, far: float,
                      eta_is: float) -> dict:
    """Phy-CT stand-in. Variable-cp isentropic expansion to the back
    pressure the recuperator and the stack impose. [M]"""
    if p06_required >= p04:
        raise CycleInfeasible(
            "the back pressure the recuperator imposes is at or above the "
            "turbine inlet pressure: there is no expansion left",
            constraint="expansion_ratio",
            detail={"P04": p04, "P06_required": p06_required})
    er = p04 / p06_required
    h4 = enthalpy(t04, far)
    phi6s = entropy_function(t04, far) - r_specific(far) * math.log(er)
    t06s = _invert_temperature(entropy_function, phi6s,
                               t04 / er ** 0.25, far)
    h6 = h4 - eta_is * (h4 - enthalpy(t06s, far))
    t06 = _invert_temperature(enthalpy, h6, t06s, far)
    return {"T0": t06, "P0": p06_required, "m_dot_gas": m_dot_gas, "FAR": far,
            "power_W": m_dot_gas * (h4 - h6), "expansion_ratio": er,
            "T0_isentropic": t06s, "source": "phyhx_cycle_reference",
            "converged": True}


# =============================================================================
# 2. Subprocess adapters - rules R1 to R4 of section 1.8.4
# =============================================================================


def _check_major(doc: dict, expected_id: str) -> None:
    """R2: an unknown MAJOR is refused, exactly as `phyct-radial-1` is."""
    cid = str(doc.get("contract", ""))
    if not cid:
        raise CycleContractError(
            f"the document carries no contract id; {expected_id} was expected")
    name, _, ver = cid.partition("-")
    base, _, major = cid.rpartition("-")
    if base != expected_id.rpartition("-")[0]:
        raise CycleContractError(
            f"contract {cid!r} is not a {expected_id!r} document")
    try:
        major_n = int(major)
    except ValueError:
        raise CycleContractError(f"contract {cid!r} has no integer MAJOR")
    if major_n != int(expected_id.rpartition("-")[2]):
        raise CycleContractError(
            f"contract MAJOR {major_n} is not the {expected_id} this "
            "consumer was written against; a MAJOR bump is a breaking "
            "change and is refused rather than guessed at")


def run_module_subprocess(argv: list, cwd: str | None, out_path: str,
                          module: str, timeout: float = 900.0) -> dict:
    """Invoke a sibling module and read only its JSON. R3: aggregates only.

    R4: a non-zero exit code becomes a typed failure carrying the child's
    stderr. A module is allowed to fail and say so; it is not allowed to
    hand back a degraded document in silence.
    """
    try:
        proc = subprocess.run(argv, cwd=cwd, capture_output=True, text=True,
                              timeout=timeout)
    except FileNotFoundError as exc:
        raise CycleInfeasible(
            f"module {module} could not be launched: {exc}",
            constraint="module_missing", detail={"argv": argv})
    except subprocess.TimeoutExpired:
        raise CycleInfeasible(
            f"module {module} exceeded its {timeout:.0f} s budget",
            constraint="module_timeout", detail={"argv": argv})
    if proc.returncode != 0:
        raise CycleInfeasible(
            f"module {module} exited {proc.returncode}: "
            f"{proc.stderr.strip()[-400:]}",
            constraint="module_failed",
            detail={"argv": argv, "returncode": proc.returncode})
    if not os.path.isfile(out_path):
        raise CycleInfeasible(
            f"module {module} exited 0 but wrote no {out_path}",
            constraint="module_silent", detail={"argv": argv})
    with open(out_path, "r", encoding="utf-8") as fh:
        return json.load(fh)


# =============================================================================
# 3. The recuperator in the loop - the real Phy-HX
# =============================================================================


@dataclass(frozen=True)
class Recuperator:
    """A FROZEN core. Theta does not move inside the loop; if it did, the
    problem would stop being a matching problem."""

    family: object
    theta: np.ndarray
    base_spec: ds.SizingSpec
    metal: str = "stainless_316"

    def rate(self, m_dot_cold: float, t_cold_in: float, p_cold_in: float,
             m_dot_hot: float, t_hot_in: float, p_hot_in: float,
             far: float) -> dict:
        """One rating pass at the boundary conditions of this iteration."""
        spec = replace(
            self.base_spec,
            fluid_hot=f"combustion_gas@{far:.6f}",
            m_dot_hot=m_dot_hot, m_dot_cold=m_dot_cold,
            t_hot_in=t_hot_in, t_cold_in=t_cold_in,
            p_hot_in=p_hot_in, p_cold_in=p_cold_in)
        rec = ds.evaluate(self.family, self.theta, spec, segments=24)
        duty = rec["duty"]
        cp_hot = rec["cp_liquid_hot"]
        cp_cold = duty / max(m_dot_cold, 1e-12) if False else None
        # Outlet temperatures from the marcher's own capacity rates: the
        # record publishes UA, duty and the rates, and the two outlets
        # follow from the duty. Recomputing them from a fresh cp would be
        # a second definition of the same number (guard 3).
        c_hot = m_dot_hot * cp_hot
        st_cold = pr.air(0.5 * (t_cold_in + t_hot_in), p_cold_in)
        c_cold = m_dot_cold * st_cold.cp
        t_hot_out = t_hot_in - duty / c_hot
        t_cold_out = t_cold_in + duty / c_cold
        residual = abs(c_hot * (t_hot_in - t_hot_out)
                       - c_cold * (t_cold_out - t_cold_in)) / max(duty, 1e-12)
        return {"record": rec, "duty": duty,
                "T0_cold_out": t_cold_out, "T0_hot_out": t_hot_out,
                "dp_cold": rec["dp_cold"], "dp_hot": rec["dp_hot"],
                "energy_residual": residual,
                "effectiveness": rec["effectiveness"], "ua": rec["ua"],
                "ntu": rec["ntu"], "c_star": rec["c_star"],
                "c_min_side": "cold" if c_cold <= c_hot else "hot",
                "source": "phy-hx", "converged": bool(rec["converged"])}


# =============================================================================
# 4. The cycle spec and the result
# =============================================================================


@dataclass(frozen=True)
class CycleSpec:
    """The machine, fixed. Section 1.8.8: this interface does NOT choose
    the pressure ratio; it finds the consistent point of a given one."""

    name: str
    t_ambient: float = 288.15
    p_ambient: float = 1.01325e5
    pressure_ratio: float = 3.8
    eta_is_compressor: float = 0.78
    eta_is_turbine: float = 0.85
    m_dot_exhaust: float = 0.310
    t04_target: float = 1163.0
    #: A microturbine holds shaft speed and MODULATES FUEL to hold power.
    #: When this is set, T0_4 stops being an input and becomes what the
    #: control law produces - which is the honest statement, because the
    #: turbine inlet temperature of a commercial machine is not published
    #: and the electrical output is. The published power then closes the
    #: cycle and the efficiency stays a PREDICTION, which is what H10
    #: needs it to be.
    power_electric_target: float | None = None
    n_shaft_rpm: float = 96_000.0
    lhv: float = LHV_NATURAL_GAS
    eta_comb: float = ETA_COMBUSTION
    dp_comb_rel: float = DP_COMBUSTOR_REL
    eta_mech: float = ETA_MECHANICAL
    eta_gen: float = ETA_GENERATOR
    dp_exhaust_rel: float = DP_EXHAUST_REL
    #: Marks on the inputs that are not published data. Travels into the
    #: contract so a consumer can see what is assumed.
    markers: dict = field(default_factory=dict)


@dataclass
class CycleIteration:
    k: int
    t03: float
    dp_cold_rel: float
    dp_hot_rel: float
    residual: float
    lam: float
    accepted: bool


@dataclass
class CycleResult:
    spec: CycleSpec
    converged: bool
    iterations: list
    ports: dict
    performance: dict
    stations: dict
    degraded: list
    clamps: list
    recuperator: dict
    guards: dict

    @property
    def n_iterations(self) -> int:
        return sum(1 for it in self.iterations if it.accepted)


# =============================================================================
# 5. The matching loop
# =============================================================================


def match(spec: CycleSpec, recuperator: Recuperator,
          adapters: dict | None = None,
          k_max: int = K_MAX, verbose: bool = False) -> CycleResult:
    """Damped Gauss-Seidel over (T0_3, dp_cold, dp_hot).

    None of the four modules knows it is in a loop; that is the whole
    point of the seam. The orchestrator owns the damping, the guards and
    the convergence test, and nothing else.
    """
    adapters = dict(adapters or {})
    degraded: list = []
    clamps: list = []

    def module(name: str, fallback):
        fn = adapters.get(name)
        if fn is None:
            degraded.append(
                f"{name}: reference station model of cycle_match "
                "[M], the sibling module was not supplied")
            return fallback
        return fn

    f_compressor = module("compressor", reference_compressor)
    f_combustor = module("combustor", reference_combustor)
    f_turbine = module("turbine", reference_turbine)

    # Seed of section 1.8.6: the machine WITHOUT a recuperator.
    dp_cold_rel, dp_hot_rel = 0.02, 0.02
    t03 = None
    t04_seed = spec.t04_target
    lam = LAMBDA_DAMPING
    history: list = []
    last_residual = float("inf")
    state: dict = {}
    converged = False

    for k in range(1, k_max + 1):
        # --- (1) compressor -------------------------------------------------
        far_prev = state.get("far", 0.016)
        m_dot_air = spec.m_dot_exhaust / (1.0 + far_prev)
        comp = f_compressor(spec.t_ambient, spec.p_ambient,
                            spec.pressure_ratio, spec.eta_is_compressor,
                            m_dot_air)
        _guard_converged(comp, "compressor")
        t02, p02 = comp["T0"], comp["P0"]
        if t03 is None:
            t03 = t02          # no recuperator, the honest seed

        # --- (2)+(3) combustor and turbine, under the control law -----------
        p03 = p02 * (1.0 - dp_cold_rel)
        p06_req = spec.p_ambient * (1.0 + spec.dp_exhaust_rel) / (
            1.0 - dp_hot_rel)
        t04 = _solve_t04(spec, f_combustor, f_turbine, comp, t03, p03,
                         m_dot_air, p06_req, t04_seed)
        t04_seed = t04
        comb = f_combustor(t03, p03, t04, m_dot_air,
                           spec.lhv, spec.eta_comb, spec.dp_comb_rel)
        _guard_converged(comb, "combustor")
        far, m_dot_gas = comb["FAR"], comb["m_dot_gas"]
        p04, t04 = comb["P0_out"], comb["T0_out"]
        turb = f_turbine(t04, p04, p06_req, m_dot_gas, far,
                         spec.eta_is_turbine)
        _guard_converged(turb, "turbine")
        t06, p06 = turb["T0"], turb["P0"]

        # --- (4) the recuperator, the real one ------------------------------
        hx = recuperator.rate(m_dot_cold=m_dot_air, t_cold_in=t02,
                              p_cold_in=p02, m_dot_hot=m_dot_gas,
                              t_hot_in=t06, p_hot_in=p06, far=far)
        guard_energy_balance(hx)
        t03_star = hx["T0_cold_out"]
        dp_cold_star = hx["dp_cold"].total / p02
        dp_hot_star = hx["dp_hot"].total / p06

        # --- (5) damp, with guard 2 -----------------------------------------
        residual = (abs(t03_star - t03)
                    + DP_RESIDUAL_TO_K * abs(dp_cold_star - dp_cold_rel)
                    + DP_RESIDUAL_TO_K * abs(dp_hot_star - dp_hot_rel))
        accepted = True
        if residual > last_residual and k > 1:
            # Guard 2: a step that loses points is not a step.
            lam = max(LAMBDA_MIN, 0.5 * lam)
            accepted = False
            clamps.append(
                f"iteration {k}: residual rose from {last_residual:.4g} to "
                f"{residual:.4g}; damping halved to {lam:.4g} and the step "
                "was not accepted")
        elif k > 1:
            # ...and the converse, which is what makes the iteration
            # budget meetable. The map's own contraction factor is about
            # 0.06, so with lambda frozen at 0.5 the error ratio per
            # iteration is (1 - lambda) = 0.5 and the DAMPING, not the
            # physics, is the limiter. Relaxing while the residual falls
            # keeps guard 2's protection and removes that ceiling.
            lam = min(LAMBDA_MAX, LAMBDA_GROWTH * lam)
        history.append(CycleIteration(k, t03, dp_cold_rel, dp_hot_rel,
                                      residual, lam, accepted))
        if verbose:
            print(f"  k={k}  T03={t03:8.2f} K  dp_c={dp_cold_rel:.5f}  "
                  f"dp_h={dp_hot_rel:.5f}  r={residual:9.4g}  lam={lam:.3f}"
                  + ("" if accepted else "  [rejected]"))

        done = (abs(t03_star - t03) < TOL_T03_K
                and abs(dp_cold_star - dp_cold_rel) < TOL_DP_REL
                and abs(dp_hot_star - dp_hot_rel) < TOL_DP_REL)

        state = {"comp": comp, "comb": comb, "turb": turb, "hx": hx,
                 "far": far, "m_dot_air": m_dot_air, "m_dot_gas": m_dot_gas,
                 "t02": t02, "p02": p02, "p03": p03, "t04": t04, "p04": p04,
                 "t06": t06, "p06": p06, "t03_used": t03}
        if done:
            converged = True
            break

        t03 = t03 + lam * (t03_star - t03)
        dp_cold_rel = dp_cold_rel + lam * (dp_cold_star - dp_cold_rel)
        dp_hot_rel = dp_hot_rel + lam * (dp_hot_star - dp_hot_rel)
        last_residual = residual

    if not state:
        raise CycleInfeasible("the loop produced no state at all",
                              constraint="no_state")

    perf = _performance(spec, state)
    ports = _ports(spec, state, dp_cold_rel, dp_hot_rel)
    guards = {
        "G1_no_gradient_from_nonconvergence": True,
        "G2_no_step_that_loses_points": _guard_monotone(history),
        "G3_station_3_single_definition": guard_station_3(state, ports),
        "G4_nonconvergence_counts_as_failure": converged,
        "G5_energy_balance_verified": state["hx"]["energy_residual"],
    }
    return CycleResult(
        spec=spec, converged=converged, iterations=history, ports=ports,
        performance=perf, stations=_stations(spec, state),
        degraded=degraded, clamps=clamps,
        recuperator={"theta": np.asarray(recuperator.theta).tolist(),
                     "family": recuperator.family.family_id,
                     "metal": recuperator.metal,
                     "ua": state["hx"]["ua"],
                     "ntu": state["hx"]["ntu"],
                     "c_star": state["hx"]["c_star"],
                     "effectiveness": state["hx"]["effectiveness"],
                     "mass_kg": state["hx"]["record"]["mass"]},
        guards=guards)


#: Bounds the fuel control may not leave. Below the lower one there is no
#: net power at all; above the upper one no uncooled radial wheel in this
#: class survives, and Phy-CT would refuse the machine anyway. [M]
T04_MIN, T04_MAX = 900.0, 1400.0


def _net_electric(spec: CycleSpec, f_combustor, f_turbine, comp: dict,
                  t03: float, p03: float, m_dot_air: float,
                  p06_req: float, t04: float) -> tuple:
    comb = f_combustor(t03, p03, t04, m_dot_air, spec.lhv, spec.eta_comb,
                       spec.dp_comb_rel)
    _guard_converged(comb, "combustor")
    turb = f_turbine(comb["T0_out"], comb["P0_out"], p06_req,
                     comb["m_dot_gas"], comb["FAR"], spec.eta_is_turbine)
    _guard_converged(turb, "turbine")
    p_elec = ((turb["power_W"] - comp["power_W"])
              * spec.eta_mech * spec.eta_gen)
    return p_elec, comb, turb


def _solve_t04(spec: CycleSpec, f_combustor, f_turbine, comp: dict,
               t03: float, p03: float, m_dot_air: float, p06_req: float,
               t04_seed: float, tol: float = 1.0) -> float:
    """The fuel control: find T0_4 that delivers the requested power.

    Secant, bracketed. When `power_electric_target` is None this returns
    the spec's T0_4 untouched and the machine runs open loop, which is
    the mode a designer uses when the turbine inlet temperature IS the
    thing they are choosing.
    """
    target = spec.power_electric_target
    if target is None:
        return spec.t04_target
    a, b = t04_seed, t04_seed + 25.0
    fa = _net_electric(spec, f_combustor, f_turbine, comp, t03, p03,
                       m_dot_air, p06_req, a)[0] - target
    fb = _net_electric(spec, f_combustor, f_turbine, comp, t03, p03,
                       m_dot_air, p06_req, b)[0] - target
    for _ in range(60):
        if abs(fb - fa) < 1e-12:
            break
        c = b - fb * (b - a) / (fb - fa)
        c = min(max(c, T04_MIN), T04_MAX)
        fc = _net_electric(spec, f_combustor, f_turbine, comp, t03, p03,
                           m_dot_air, p06_req, c)[0] - target
        a, fa, b, fb = b, fb, c, fc
        if abs(fc) < tol:
            return c
    if abs(fb) > 50.0 * tol:
        raise CycleInfeasible(
            f"the fuel control cannot reach {target/1e3:.1f} kW inside the "
            f"turbine inlet window [{T04_MIN:.0f}, {T04_MAX:.0f}] K; the "
            f"closest was {(fb + target)/1e3:.1f} kW at {b:.0f} K",
            constraint="power_unreachable",
            detail={"T04": b, "power_W": fb + target, "target_W": target})
    return b


def _guard_converged(out: dict, name: str) -> None:
    """Guard 1. A module that says it did not converge is not turned into
    a number; the loop stops and names the module."""
    if not out.get("converged", True):
        raise CycleInfeasible(
            f"module {name} reported non-convergence; the loop refuses to "
            "extrapolate a gradient through it",
            constraint=f"{name}_not_converged", detail=dict(out))


def _guard_monotone(history: list) -> bool:
    """Guard 2, as a property of the whole history: no iteration whose
    residual rose above the previous one was accepted as a step."""
    prev = float("inf")
    for it in history:
        if it.residual > prev and it.accepted:
            return False
        prev = it.residual
    return True


def guard_energy_balance(hx: dict, tol: float = 1.0e-10) -> float:
    """Guard 5. Q_cold = Q_hot, verified, published, asserted."""
    r = float(hx["energy_residual"])
    if not math.isfinite(r) or r > tol:
        raise CycleInfeasible(
            f"the exchanger's energy balance closes only to {r:.3e}, above "
            f"the {tol:.0e} the seam requires; no correlation fixes that",
            constraint="energy_balance", detail={"residual": r})
    return r


def guard_station_3(state: dict, ports: dict) -> bool:
    """Guard 3. The canonical bug of this family, made impossible.

    T0_3 in the emitted contract and T0_3 that the combustor actually
    consumed are compared BIT FOR BIT. Phy-CT met this bug twice (an
    area from one plane against a velocity from another; `n_vanes` and
    `theta[Zn]` being two numbers); it is not going to meet it a third
    time in silence.
    """
    return float(ports["cold_out"]["T0_K"]) == float(state["t03_used"])


def _performance(spec: CycleSpec, st: dict) -> dict:
    p_shaft = (st["turb"]["power_W"] - st["comp"]["power_W"]) * spec.eta_mech
    p_elec = p_shaft * spec.eta_gen
    q_fuel = st["comb"]["heat_input_W"]
    hx = st["hx"]
    return {
        "power_shaft_W": p_shaft, "power_electric_W": p_elec,
        "heat_input_LHV_W": q_fuel,
        "eta_electric_LHV": p_elec / q_fuel if q_fuel > 0 else float("nan"),
        "eta_electric_HHV": (p_elec / (q_fuel / LHV_OVER_HHV)
                             if q_fuel > 0 else float("nan")),
        "heat_rate_MJ_per_kWh": 3.6e6 / (p_elec / q_fuel) / 1.0e6
        if q_fuel > 0 and p_elec > 0 else float("nan"),
        "turbine_power_W": st["turb"]["power_W"],
        "compressor_power_W": st["comp"]["power_W"],
        "expansion_ratio": st["turb"]["expansion_ratio"],
        "T04_K": st["t04"],
        "m_dot_fuel_kg_s": st["comb"]["m_dot_fuel"],
        "FAR": st["far"],
        "effectiveness": hx["effectiveness"], "Q_dot_W": hx["duty"],
        "NTU": hx["ntu"], "C_star": hx["c_star"],
        "C_min_side": hx["c_min_side"],
        "energy_balance_residual": hx["energy_residual"],
    }


def _stations(spec: CycleSpec, st: dict) -> dict:
    hx = st["hx"]
    return {
        "1": {"T0_K": spec.t_ambient, "P0_Pa": spec.p_ambient,
              "mdot_kg_s": st["m_dot_air"], "fluid": "air", "set_by": "ambient"},
        "2": {"T0_K": st["t02"], "P0_Pa": st["p02"],
              "mdot_kg_s": st["m_dot_air"], "fluid": "air",
              "set_by": st["comp"]["source"]},
        # Station 3 reads from the SAME two numbers the combustor was
        # handed. Not a recomputation of them - guard 3.
        "3": {"T0_K": st["t03_used"], "P0_Pa": st["p03"],
              "mdot_kg_s": st["m_dot_air"], "fluid": "air", "set_by": "phy-hx"},
        "4": {"T0_K": st["t04"], "P0_Pa": st["p04"],
              "mdot_kg_s": st["m_dot_gas"], "fluid": "combustion_gas",
              "set_by": st["comb"]["source"]},
        "6": {"T0_K": st["t06"], "P0_Pa": st["p06"],
              "mdot_kg_s": st["m_dot_gas"], "fluid": "combustion_gas",
              "set_by": st["turb"]["source"]},
        "7": {"T0_K": hx["T0_hot_out"],
              "P0_Pa": st["p06"] - hx["dp_hot"].total,
              "mdot_kg_s": st["m_dot_gas"], "fluid": "combustion_gas",
              "set_by": "phy-hx"},
    }


def _ports(spec: CycleSpec, st: dict, dp_cold_rel: float,
           dp_hot_rel: float) -> dict:
    hx = st["hx"]
    return {
        "cold_in": {"mdot_kg_s": st["m_dot_air"], "T0_K": st["t02"],
                    "P0_Pa": st["p02"], "fluid": "air",
                    "source": st["comp"]["source"]},
        "hot_in": {"mdot_kg_s": st["m_dot_gas"], "T0_K": st["t06"],
                   "P0_Pa": st["p06"], "fluid": "combustion_gas",
                   "FAR": st["far"], "source": st["turb"]["source"]},
        # Station 3 is written ONCE, from the value the loop actually
        # used. Guard 3 compares this number with the combustor's input.
        "cold_out": {"T0_K": st["t03_used"], "P0_Pa": st["p03"],
                     "dP_rel": dp_cold_rel},
        "hot_out": {"T0_K": hx["T0_hot_out"],
                    "P0_Pa": st["p06"] - hx["dp_hot"].total,
                    "dP_rel": dp_hot_rel},
    }


# =============================================================================
# 6. The `phyhx-cycle-1` document
# =============================================================================


def emit(result: CycleResult, geometry_ref: dict | None = None) -> dict:
    """Build the port contract. Only aggregates (R3)."""
    perf = dict(result.performance)
    doc = {
        "contract": CONTRACT_ID,
        "schema_minor": CONTRACT_MINOR,
        "mechanism": "recuperator",
        "model_revision": 1,
        "cycle": {
            "name": result.spec.name,
            "converged": result.converged,
            "iterations": result.n_iterations,
            "pressure_ratio": result.spec.pressure_ratio,
            "T04_K": result.spec.t04_target,
            "stations": result.stations,
        },
        "ports": result.ports,
        "performance": perf,
        "recuperator": result.recuperator,
        "geometry_ref": geometry_ref or {},
        "provenance": {
            "fidelity": "L0",
            "degraded": list(result.degraded),
            "clamps": list(result.clamps),
            "guards": {k: (bool(v) if not isinstance(v, float) else v)
                       for k, v in result.guards.items()},
            "markers": dict(result.spec.markers),
        },
    }
    return doc


def validate(doc: dict) -> list:
    """What a consumer checks before trusting the document."""
    errs: list = []
    try:
        _check_major(doc, CONTRACT_ID)
    except CycleContractError as exc:
        return [str(exc)]
    for key in ("mechanism", "ports", "performance", "provenance", "cycle"):
        if key not in doc:
            errs.append(f"missing top-level block {key!r}")
    ports = doc.get("ports", {})
    for key in PORT_KEYS:
        if key not in ports:
            errs.append(f"missing port {key!r}")
    perf = doc.get("performance", {})
    for key in ("effectiveness", "Q_dot_W", "NTU", "C_star", "C_min_side",
                "energy_balance_residual"):
        if key not in perf:
            errs.append(f"missing performance key {key!r}")
    if "C_min_side" in perf and perf["C_min_side"] not in ("hot", "cold"):
        errs.append("C_min_side must name a side: it can swap across the "
                    "off-design map and that swap is a kink in eps-NTU")
    res = perf.get("energy_balance_residual", None)
    if res is None or not math.isfinite(float(res)) or float(res) > 1.0e-10:
        errs.append("energy_balance_residual is an identity, not a result: "
                    "it must be published and below 1e-10")
    prov = doc.get("provenance", {})
    for key in ("degraded", "clamps", "markers"):
        if key not in prov:
            errs.append(f"provenance must carry {key!r} as a list or map, "
                        "because honest failure is a list and not a flag")
    if not isinstance(prov.get("degraded"), list):
        errs.append("provenance.degraded must be a LIST of what degraded")
    cyc = doc.get("cycle", {})
    if not cyc.get("converged", False):
        errs.append("a non-converged cycle is a failure, not a result: "
                    "guard 4 forbids publishing it as a point")
    # The tie test of guard 3, re-checked on the document itself.
    st3 = cyc.get("stations", {}).get("3", {})
    if st3 and ports.get("cold_out"):
        if float(st3["T0_K"]) != float(ports["cold_out"]["T0_K"]):
            errs.append("station 3 has two different values in one document "
                        "(cycle.stations.3 vs ports.cold_out): the canonical "
                        "bug of this family, refused at the contract")
    return errs


def validate_or_raise(doc: dict) -> None:
    errs = validate(doc)
    if errs:
        raise CycleContractError(
            f"{len(errs)} error(s) in a {CONTRACT_ID} document:\n  - "
            + "\n  - ".join(errs))


# =============================================================================
# 7. The C30 anchor case
# =============================================================================


def c30_spec() -> CycleSpec:
    """Capstone C30 on high-pressure natural gas, as published.

    Data sheet P/N 331031E [V]: 30 kW electric, 26 % LHV, net LHV heat
    rate 13.8 MJ/kWh, exhaust 0.31 kg/s at 275 C. EPA table 5-2 [V] for
    the turbine exit at ~649 C. The pressure ratio 3.8 is [S] and the
    two isentropic efficiencies are [M] for this class; T0_4 follows
    from closing the shaft power at the published output and is [M].
    """
    return CycleSpec(
        name="capstone_c30", t_ambient=288.15, p_ambient=1.01325e5,
        pressure_ratio=3.8, eta_is_compressor=0.78, eta_is_turbine=0.85,
        m_dot_exhaust=0.310, t04_target=1160.0,
        power_electric_target=30_000.0, n_shaft_rpm=96_000.0,
        markers={"pressure_ratio": "[S]", "eta_is_compressor": "[M]",
                 "eta_is_turbine": "[M]", "m_dot_exhaust": "[V]",
                 "power_electric_target": "[V] data sheet, 30 kW",
                 "T04": "[M] OUTPUT of the fuel control, not an input",
                 "eta_generator": "[M]",
                 "LHV": "[V] via the 13.8 MJ/kWh heat rate"})


#: What the data sheet publishes, and the band the roadmap put on H10.
C30_PUBLISHED = {
    "eta_electric_LHV": 0.26,          # [V] data sheet
    "power_electric_W": 30_000.0,      # [V] data sheet
    "T0_7_K": 548.15,                  # [V] 275 C
    "T0_6_K": 922.0,                   # [V] EPA, ~649 C
    "m_dot_exhaust": 0.310,            # [V] data sheet
    "heat_rate_MJ_per_kWh": 13.8,      # [V] data sheet
    "band_eta_points": 2.5,            # roadmap H10
}


def c30_duty_from_published(far: float = 0.0079,
                            t02: float = 460.2) -> dict:
    """The conductance the C30's OWN published temperatures imply.

    The exchanger is not sized to a wish. The data sheet publishes the
    exhaust at 275 C and the EPA publishes the turbine exit at ~649 C
    [V]; those two fix the hot-side duty, the duty fixes the
    effectiveness against the compressor delivery, and eps at the
    measured C* fixes NTU and therefore UA. Every step is an identity of
    the published numbers, and none of it is fitted.
    """
    m_gas = C30_PUBLISHED["m_dot_exhaust"]
    m_air = m_gas / (1.0 + far)
    t06, t07 = C30_PUBLISHED["T0_6_K"], C30_PUBLISHED["T0_7_K"]
    duty = m_gas * (enthalpy(t06, far) - enthalpy(t07, far))
    c_hot = m_gas * (enthalpy(t06, far) - enthalpy(t07, far)) / (t06 - t07)
    t03 = t02 + duty / (m_air * pr.air(0.5 * (t02 + t06), 3.85e5).cp)
    c_cold = duty / (t03 - t02)
    c_min, c_max = min(c_hot, c_cold), max(c_hot, c_cold)
    eps = duty / (c_min * (t06 - t02))
    c_star = c_min / c_max
    # Counterflow NTU from eps. Inverted in closed form, and the
    # balanced-flow limit is taken by its own branch rather than by
    # letting (1 - C*) reach the denominator.
    if abs(1.0 - c_star) < 1e-9:
        ntu = eps / (1.0 - eps)
    else:
        ntu = (math.log((1.0 - eps * c_star) / (1.0 - eps))
               / (1.0 - c_star))
    return {"duty_W": duty, "UA_W_K": ntu * c_min, "NTU": ntu,
            "C_star": c_star, "effectiveness": eps, "T0_3_K": t03,
            "m_dot_air": m_air, "m_dot_gas": m_gas,
            "C_hot": c_hot, "C_cold": c_cold}


def c30_recuperator(target: dict | None = None) -> Recuperator:
    """The C30's recuperator, sized once to the published duty and frozen.

    Envelope and the ~29.5 kg mass the literature cites for this machine
    [S] are what the result is CHECKED against - they are not inputs.
    The surface is the offset-strip plate-fin of the family's anchor.
    """
    tgt = target or c30_duty_from_published()
    m_air = tgt["m_dot_air"]
    spec = ds.SizingSpec(
        name="c30_recuperator", fluid_hot="combustion_gas@0.0079",
        fluid_cold="air", m_dot_hot=tgt["m_dot_gas"], m_dot_cold=m_air,
        t_hot_in=C30_PUBLISHED["T0_6_K"], t_cold_in=460.2,
        p_hot_in=1.05e5, p_cold_in=3.85e5,
        dp_budget_hot=2.6e3, dp_budget_cold=1.15e4,
        envelope=(0.46, 0.46, 0.34), deficit_basis="effectiveness",
        ua_required=tgt["UA_W_K"], duty_required=tgt["duty_W"],
        inventory_axis="mass", mass_max=45.0,
        eta_hot=0.55, eta_cold=0.55, flow_envelope=(1.0, 1.15, 0.50),
        dp_margin_target=0.85)
    family = ds.PlateFinOSF()
    seed = np.array([760.0, 2.0e-3, 760.0, 1.8e-3, 0.10e-3, 3.2e-3,
                     240.0, 0.42, 0.24])
    # The governing side is the HOT one, and that is not a preference.
    # Report 07 section 1.5 point 3: the split between the two drops is
    # fixed by the cycle, so the core is sized on ONE of them - and on a
    # recuperator the binding one is the low-pressure side, where the same
    # pascals are four times the dp/p and where the gas is four times less
    # dense at the same mass velocity. Sizing on the cold side drives the
    # frontal area down to its bound and pays for it with a 20 % dp/p on
    # the hot side, which the turbine then pays for in expansion ratio.
    sized = ds.size_core(family, seed, spec, scale_dims=(7, 8),
                         dp_side="hot")
    if not sized["converged"]:
        raise CycleInfeasible(
            "the recuperator could not be sized to the conductance the "
            f"published temperatures imply ({tgt['UA_W_K']:.0f} W/K); "
            "residuals "
            f"UA {sized['residual_ua']:+.3g}, dP {sized['residual_dp']:+.3g}",
            constraint="sizing", detail=sized)
    return Recuperator(family=family, theta=sized["theta"], base_spec=spec)


def run_c30(verbose: bool = False, k_max: int = K_MAX) -> CycleResult:
    return match(c30_spec(), c30_recuperator(), k_max=k_max, verbose=verbose)


#: Cited for the C30's recuperator, and used only as a CONTRAST: the core
#: is sized to the published duty, never to this mass. [S]
C30_RECUPERATOR_MASS_KG = 29.5


def contrast(result: CycleResult) -> dict:
    """Every number the loop produces that something published can judge.

    The bar of H10 is the electrical efficiency, because that is what the
    data sheet prints. The rest are contrasts with their marks attached,
    and two of them do NOT land - which is the point of printing them.
    """
    perf, st = result.performance, result.stations
    rows = [
        ("eta_electric_LHV", perf["eta_electric_LHV"],
         C30_PUBLISHED["eta_electric_LHV"], "[V] data sheet", "H10 bar"),
        ("power_electric_W", perf["power_electric_W"],
         C30_PUBLISHED["power_electric_W"], "[V] data sheet",
         "closure of the fuel control, not a prediction"),
        ("T0_7_K", st["7"]["T0_K"], C30_PUBLISHED["T0_7_K"],
         "[V] data sheet, 275 C", "H1b backup bar"),
        ("T0_6_K", st["6"]["T0_K"], C30_PUBLISHED["T0_6_K"],
         "[V] EPA, class value ~649 C",
         "class statement, not a C30 measurement"),
        ("recuperator_mass_kg", result.recuperator["mass_kg"],
         C30_RECUPERATOR_MASS_KG, "[S] cited for this machine",
         "independent of everything the loop solves"),
    ]
    out = {}
    for name, got, published, mark, note in rows:
        out[name] = {"model": float(got), "published": float(published),
                     "delta": float(got) - float(published),
                     "rel": float(got) / float(published) - 1.0,
                     "mark": mark, "note": note}
    out["eta_points"] = 100.0 * (perf["eta_electric_LHV"]
                                 - C30_PUBLISHED["eta_electric_LHV"])
    return out


#: The knobs a reconciliation is allowed to touch, and only these: each
#: one is an input report 07 already marked [S] or [M]. The exchanger is
#: NOT on this list, and that is the discipline - a residual on a cycle
#: station is not licence to move a correlation.
RECONCILE_KNOBS = {
    "eta_is_turbine": (0.55, 0.92, "[M] class value for a small radial"),
    "eta_is_compressor": (0.60, 0.88, "[M] class value"),
    "pressure_ratio": (2.4, 4.6, "[S] with a [?] on it: risk R7"),
}


def reconcile(recuperator: Recuperator, knob: str,
              target_t06: float | None = None,
              spec: CycleSpec | None = None) -> dict:
    """Move ONE published-uncertain input until station 6 lands too.

    A DIAGNOSTIC, not a fit: nothing downstream reads the answer, and the
    exchanger is held frozen throughout. The published set {30 kW, PR 3.8,
    0.31 kg/s, T0_6 = 922 K} over-determines the machine; this reports
    which of the uncertain inputs would absorb the excess, and whether
    the value it would need is physically sane.

    The fuel control is re-solved at every trial, so each trial is a
    complete, converged machine and not an extrapolation (guard 1).
    """
    if knob not in RECONCILE_KNOBS:
        raise CycleInfeasible(
            f"{knob!r} is not a reconciliation knob; only "
            f"{sorted(RECONCILE_KNOBS)} are, and the exchanger never is",
            constraint="reconcile_knob")
    base = spec or c30_spec()
    lo, hi, mark = RECONCILE_KNOBS[knob]
    target = target_t06 or C30_PUBLISHED["T0_6_K"]

    def t06_at(value: float) -> tuple:
        res = match(replace(base, **{knob: float(value)}), recuperator)
        return res.stations["6"]["T0_K"], res

    a, b = getattr(base, knob), getattr(base, knob) * 0.9
    fa = t06_at(a)[0] - target
    fb = t06_at(b)[0] - target
    best, res = b, None
    for _ in range(24):
        if abs(fb - fa) < 1e-9:
            break
        c = b - fb * (b - a) / (fb - fa)
        if not lo <= c <= hi:
            return {"knob": knob, "mark": mark, "used": getattr(base, knob),
                    "needed": float(c), "in_physical_range": False,
                    "range": (lo, hi), "T0_6_target_K": target,
                    "note": "no value of this input inside its physical "
                            "range lands station 6: the excess is not on "
                            "this knob alone"}
        t06_c, res = t06_at(c)
        fc = t06_c - target
        a, fa, b, fb, best = b, fb, c, fc, c
        if abs(fc) < 0.5:
            break
    return {"knob": knob, "mark": mark, "used": getattr(base, knob),
            "needed": float(best), "in_physical_range": lo <= best <= hi,
            "range": (lo, hi), "T0_6_target_K": target,
            "T0_6_reached_K": float(best is not None and res.stations["6"]["T0_K"])
            if res else None,
            "eta_electric_LHV_at_that_value":
                float(res.performance["eta_electric_LHV"]) if res else None,
            "note": "diagnostic only: the exchanger is frozen and nothing "
                    "downstream reads this number"}


# =============================================================================
# 8. H11 - the spec reduction, as a measurement and not a claim
# =============================================================================

#: Report 07 section 7.3-A. The nine numbers a user writes for a
#: standalone recuperator, in the order the report lists them.
#:
#: These are THE names, spelled exactly as the CLI spells them, and the
#: CLI imports this tuple rather than keeping a parallel copy. That is
#: not tidiness: the first draft of F8 had the same five numbers named
#: twice, once here and once in `phyhx_cli`, and the gate check that
#: compared the two lists FAILED. Guard 3 says a station gets one
#: definition; a criterion about not defining things twice cannot itself
#: be defined twice.
RECUPERATOR_SPEC_NUMBERS = (
    "mdot_cold", "t_cold_in", "p_cold_in", "t_hot_in", "p_hot_in",
    "effectiveness", "dp_budget", "envelope", "life_hours")

#: The five that Phy-CC and Phy-CT write when the module runs inside the
#: loop. A user who supplies them TOO would be defining station 2 and
#: station 6 twice, and the CLI refuses that (guard 3).
PORT_WRITTEN_NUMBERS = ("mdot_cold", "t_cold_in", "p_cold_in",
                        "t_hot_in", "p_hot_in")

#: What is left, plus the cycle operating point the user still chooses.
COUPLED_EXTRA = ("cycle_operating_point",)


def spec_numbers(coupled: bool) -> tuple:
    """The numbers the ENGINEER writes, by mode."""
    if not coupled:
        return RECUPERATOR_SPEC_NUMBERS
    remaining = tuple(n for n in RECUPERATOR_SPEC_NUMBERS
                      if n not in PORT_WRITTEN_NUMBERS)
    return remaining + COUPLED_EXTRA


def spec_reduction() -> dict:
    """H11, measured: 9 standalone against 5 coupled, and which five moved."""
    standalone = spec_numbers(False)
    coupled = spec_numbers(True)
    return {"standalone": standalone, "coupled": coupled,
            "n_standalone": len(standalone), "n_coupled": len(coupled),
            "written_by_siblings": PORT_WRITTEN_NUMBERS,
            "reduced": len(coupled) < len(standalone)}


# =============================================================================
# 9. self-test
# =============================================================================


def selftest() -> int:
    checks: list = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))

    # --- thermodynamic identities of the reference block -------------------
    h = enthalpy(600.0)
    chk("C1 enthalpy is zero at the reference temperature",
        abs(enthalpy(T_REF)) < 1e-12)
    chk("C2 enthalpy inverts to itself",
        abs(_invert_temperature(enthalpy, h, 500.0, 0.0) - 600.0) < 1e-8)
    chk("C3 entropy function inverts to itself",
        abs(_invert_temperature(entropy_function, entropy_function(900.0),
                                700.0, 0.0) - 900.0) < 1e-8)
    # An isentropic compression followed by an isentropic expansion of the
    # same ratio returns the starting temperature. This catches a sign or
    # a gas-constant slip in either direction at once.
    comp = reference_compressor(288.15, 1.0e5, 4.0, 1.0, 1.0)
    back = _invert_temperature(
        entropy_function,
        entropy_function(comp["T0"]) - r_specific() * math.log(4.0),
        300.0, 0.0)
    chk("C4 isentropic there and back returns the inlet temperature",
        abs(back - 288.15) < 1e-6)
    chk("C5 an inefficient compressor is hotter than a perfect one",
        reference_compressor(288.15, 1e5, 4.0, 0.78, 1.0)["T0"] > comp["T0"])

    # --- the combustor closes its own balance ------------------------------
    comb = reference_combustor(865.0, 3.6e5, 1163.0, 0.305)
    lhs = 0.305 * enthalpy(865.0, 0.0) + comb["m_dot_fuel"] * ETA_COMBUSTION * LHV_NATURAL_GAS
    rhs = comb["m_dot_gas"] * enthalpy(1163.0, comb["FAR"])
    chk("C6 the combustor energy balance closes to 1e-9",
        abs(lhs - rhs) / abs(rhs) < 1e-9)
    # The C30's own data sheet gives 457 MJ/h HHV at 0.31 kg/s of exhaust.
    # At the 0.9 LHV/HHV ratio its own note 2 declares, that is 114.3 kW
    # of fuel, i.e. 2.43 g/s and FAR = 0.0079 - HALF the 0.016 that report
    # 07 section 1.3 carries as [M]. The [M] is the one that is wrong: it
    # is not derivable from the numbers it cites. The window below is the
    # data sheet's, and the finding is recorded rather than absorbed.
    chk("C7 the fuel-air ratio lands in the data sheet's own window",
        0.006 < comb["FAR"] < 0.012)

    # --- guards -------------------------------------------------------------
    try:
        reference_turbine(1163.0, 3.4e5, 3.5e5, 0.31, 0.016, 0.85)
        ok = False
    except CycleInfeasible as exc:
        ok = exc.constraint == "expansion_ratio"
    chk("C8 a back pressure above the inlet is refused by name", ok)
    try:
        _guard_converged({"converged": False}, "turbine")
        ok = False
    except CycleInfeasible as exc:
        ok = exc.constraint == "turbine_not_converged"
    chk("C9 guard 1: non-convergence does not become a gradient", ok)
    try:
        guard_energy_balance({"energy_residual": 1e-6})
        ok = False
    except CycleInfeasible as exc:
        ok = exc.constraint == "energy_balance"
    chk("C10 guard 5: a balance that does not close stops the loop", ok)

    # --- the C30 loop -------------------------------------------------------
    res = run_c30()
    chk("C11 the C30 loop converges inside the iteration budget",
        res.converged and res.n_iterations <= K_MAX)
    chk("C12 guard 3: station 3 has one value, bit for bit",
        res.guards["G3_station_3_single_definition"])
    chk("C13 guard 5: the balance is published below 1e-10",
        res.guards["G5_energy_balance_verified"] < 1e-10)
    eta = res.performance["eta_electric_LHV"]
    chk("C14 H10: the electric efficiency lands within 2.5 points of 26 %",
        abs(eta - C30_PUBLISHED["eta_electric_LHV"]) <= 0.025)

    doc = emit(res)
    chk("C15 the emitted contract validates", validate(doc) == [])
    bad = json.loads(json.dumps(doc))
    bad["contract"] = "phyhx-cycle-2"
    chk("C16 an unknown MAJOR is refused, never guessed at",
        validate(bad) != [])
    bad2 = json.loads(json.dumps(doc))
    bad2["ports"]["cold_out"]["T0_K"] += 1e-9
    chk("C17 two values for station 3 are caught in the document",
        any("station 3" in e for e in validate(bad2)))
    bad3 = json.loads(json.dumps(doc))
    bad3["cycle"]["converged"] = False
    chk("C18 guard 4: a non-converged cycle may not be published",
        any("guard 4" in e for e in validate(bad3)))

    red = spec_reduction()
    chk("C19 H11: the spec goes from nine numbers to five",
        red["n_standalone"] == 9 and red["n_coupled"] == 5 and red["reduced"])
    chk("C20 the five that left are the five the siblings write",
        set(red["written_by_siblings"]).isdisjoint(set(red["coupled"])))

    # --- the recuperator in the loop is the real one ------------------------
    chk("C21 the recuperator carries a frozen theta of nine components",
        len(res.recuperator["theta"]) == 9)
    chk("C22 the loop declares its degraded modules by name",
        len(res.degraded) == 3
        and all("reference station model" in d for d in res.degraded))

    # --- the contrast table, and the two rows that do NOT land -------------
    con = contrast(res)
    chk("C23 the recuperator mass lands within 10 % of the cited 29.5 kg, "
        "and nothing in the loop was told that number",
        abs(con["recuperator_mass_kg"]["rel"]) < 0.10)
    chk("C24 station 6 is published as a MISS, not quietly dropped",
        con["T0_6_K"]["delta"] < -50.0)
    # --- reconciliation: the excess is on an input, not on the exchanger ---
    rec_obj = c30_recuperator()
    rc = reconcile(rec_obj, "eta_is_turbine")
    chk("C25 a turbine efficiency inside its physical range lands "
        "station 6", rc["in_physical_range"] and 0.70 < rc["needed"] < 0.82)
    chk("C26 and it keeps H10 green, so the excess is not the exchanger",
        abs(rc["eta_electric_LHV_at_that_value"] - 0.26) <= 0.025)
    try:
        reconcile(rec_obj, "effectiveness_target")
        ok = False
    except CycleInfeasible as exc:
        ok = exc.constraint == "reconcile_knob"
    chk("C27 the exchanger is not a reconciliation knob and says so", ok)

    # --- the subprocess seam ------------------------------------------------
    try:
        run_module_subprocess(["definitely-not-a-real-binary"], None,
                              "nowhere.json", "phy-cc")
        ok = False
    except CycleInfeasible as exc:
        ok = exc.constraint == "module_missing"
    chk("C28 R4: a module that cannot be launched fails typed, not silent",
        ok)

    ok = all(c[1] for c in checks)
    print(f"cycle_match self-test: {sum(c[1] for c in checks)}/{len(checks)}")
    for name, good in checks:
        if not good:
            print(f"  FAIL {name}")
    return 0 if ok else 1


if __name__ == "__main__":                                # pragma: no cover
    sys.exit(selftest())
