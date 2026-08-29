"""QUASAR Phy-HX - the three-zone L0 for phase change.

Convention P1 is categorical: L0 phase change is **three zones** -
subcooled, saturated integrated over quality by quadrature, superheated
- and the single "equivalent zone" evaluated at a mean quality is
FORBIDDEN. The reason is measurable rather than aesthetic: the two-phase
heat-transfer coefficient varies by a factor of three to five along the
quality, so a mean quality is a mean of something nobody cares about
linearly.

**The averaging is the whole content of this module, and it is not the
obvious one.** Inside the saturated zone the local duty is
``dQ = m_ref * h_fg * dx``, and the area it consumes is
``dA = dQ / (U(x) * dT)``. So

    A_zone = (m_ref * h_fg / dT) * INTEGRAL dx / U(x)

and the effective conductance that reproduces that area satisfies

    1 / U_eff = INTEGRAL dx / U(x)

which is the **harmonic** mean of U over quality, weighted by duty - not
the arithmetic mean. The two differ in a fixed direction: the harmonic
mean is always the smaller, so **using the arithmetic mean overstates
the conductance and undersizes the exchanger**, always, and by more the
more U varies. Since U varying by 3-5x is exactly the situation this
module exists for, the error is not academic. It is asserted in the
self-test with the gap measured.

Scope, declared rather than assumed. The air side is treated as
**parallel**: every zone sees the same air inlet temperature. That is
the standard face-split assumption for a crossflow coil and it is what
keeps this an L0 - each zone becomes independent once its area is
fixed, so the allocation is a sequence of one-dimensional bisections
with nothing coupled to solve. Air traversing the zones in series and
picking up temperature as it goes is L1, and is not pretended here.

Usage:
    python zones_hx.py          # self-test
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable

import numpy as np

from interfaces_hx import ContractError, InfeasibleDesign

#: Quadrature nodes across the saturated zone. Convention P1 asks for
#: 5-7; Gauss-Legendre with 7 integrates a smooth 1/U well past the
#: accuracy of any two-phase correlation, and the node count is exposed
#: so convergence can be shown rather than claimed.
DEFAULT_QUALITY_NODES = 7

#: Bisection tolerance on a zone's area, as a fraction of the total.
AREA_TOL = 1e-10

#: How negative an approach must be before it counts as a temperature
#: CROSS rather than the saturated limit. An exchanger driven to
#: effectiveness 1 has an approach of exactly zero; that is the limit of
#: infinite area, not an impossible design, and refusing it would refuse
#: the asymptote.
CROSS_TOL = 1e-9


# --- the averaging that matters ---------------------------------------------

def gauss_legendre(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Nodes and weights on [0, 1]. NumPy only (invariant U3)."""
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def two_phase_effective_conductance(u_of_x: Callable[[float], float],
                                    x_in: float, x_out: float,
                                    n_nodes: int = DEFAULT_QUALITY_NODES
                                    ) -> dict:
    """Duty-weighted effective U across a quality interval.

    Returns both means so the caller - and the report - can see the gap.
    ``harmonic`` is the physically correct one; ``arithmetic`` is
    included only because it is what a careless implementation would
    use, and naming it is cheaper than discovering it later.
    """
    if n_nodes < 2:
        raise ContractError("need at least two quadrature nodes")
    lo, hi = min(x_in, x_out), max(x_in, x_out)
    if hi - lo <= 0.0:
        raise ContractError("quality interval has zero width")

    t, w = gauss_legendre(n_nodes)
    xs = lo + (hi - lo) * t
    us = np.array([float(u_of_x(float(x))) for x in xs])
    if np.any(us <= 0.0):
        raise ContractError("conductance must be positive everywhere")

    inv_mean = float(np.sum(w * (1.0 / us)))
    return {"harmonic": 1.0 / inv_mean,
            "arithmetic": float(np.sum(w * us)),
            "u_min": float(us.min()), "u_max": float(us.max()),
            "variation": float(us.max() / us.min()),
            "nodes": n_nodes, "x_range": (lo, hi)}


# --- zones -------------------------------------------------------------------

@dataclass
class Zone:
    """One thermodynamic zone of a phase-changing side.

    ``duty_required`` is the enthalpy change the refrigerant must undergo
    to leave this zone; the LAST zone of a pass carries ``math.inf``,
    meaning it simply takes whatever area is left.
    """

    name: str
    kind: str                       # "single_phase" | "two_phase"
    duty_required: float            # [W], math.inf for the terminal zone
    t_ref_in: float                 # [K]
    c_ref: float                    # [W/K], math.inf for two_phase
    u_mean: float                   # [W/m2 K], already duty-averaged
    detail: dict = field(default_factory=dict)


@dataclass
class ZoneResult:
    zone: Zone
    area: float
    duty: float
    t_ref_out: float
    t_air_out: float
    ntu: float
    effectiveness: float
    approach: float
    saturated: bool                 # True if the zone completed its duty


def _zone_duty(zone: Zone, area: float, c_air: float,
               t_air_in: float) -> tuple[float, float, float]:
    """Duty of one zone given its area. Monotone increasing in area."""
    ua = zone.u_mean * area
    if zone.kind == "two_phase":
        # C* = 0: one relation for every arrangement.
        ntu = ua / c_air
        eps = -math.expm1(-ntu)
        c_min = c_air
    else:
        c_min = min(c_air, zone.c_ref)
        c_max = max(c_air, zone.c_ref)
        c_star = c_min / c_max
        ntu = ua / c_min
        if abs(1.0 - c_star) < 1e-10:
            eps = ntu / (1.0 + ntu)
        else:
            d = ntu * (1.0 - c_star)
            eps = -math.expm1(-d) / (1.0 - c_star * math.exp(-d))
    duty = eps * c_min * abs(zone.t_ref_in - t_air_in)
    return duty, ntu, eps


def solve_zones(zones: list[Zone], area_total: float, c_air: float,
                t_air_in: float) -> dict:
    """Allocate area to zones in refrigerant flow order.

    Each zone is given exactly the area it needs to complete its duty,
    found by bisection: the duty is monotone in area, so bisection
    cannot miss and, unlike a Newton step, cannot leave its bracket. The
    first zone that cannot finish within the remaining area consumes all
    of it and the pass ends there - the honest answer for an undersized
    coil, rather than an extrapolation past the refrigerant available.
    """
    if area_total <= 0.0:
        raise ContractError("total area must be positive")
    if c_air <= 0.0:
        raise ContractError("air capacity rate must be positive")

    remaining = area_total
    results: list[ZoneResult] = []

    for zone in zones:
        if remaining <= 0.0:
            results.append(ZoneResult(zone, 0.0, 0.0, zone.t_ref_in,
                                      t_air_in, 0.0, 0.0,
                                      abs(zone.t_ref_in - t_air_in), False))
            continue

        # THE CEILING THAT AREA CANNOT BUY, stated as a design fact.
        # A zone's duty is capped at eps = 1, i.e. c_min * |dT_in|, no
        # matter how much surface it is given. Asking for more is not an
        # undersized coil - it is a thermodynamically impossible request,
        # and the two failures deserve different answers: running out of
        # area is a sizing problem, exceeding this is a physics one.
        c_min_zone = (c_air if zone.kind == "two_phase"
                      else min(c_air, zone.c_ref))
        ceiling = c_min_zone * abs(zone.t_ref_in - t_air_in)
        if (not math.isinf(zone.duty_required)
                and zone.duty_required > ceiling):
            raise InfeasibleDesign(
                f"zone {zone.name!r} asks for {zone.duty_required:.0f} W "
                f"but effectiveness 1 caps it at {ceiling:.0f} W; no area "
                f"can deliver the difference",
                where=zone.name, value=zone.duty_required - ceiling)

        duty_full, ntu_full, eps_full = _zone_duty(zone, remaining, c_air,
                                                   t_air_in)
        if math.isinf(zone.duty_required) or duty_full <= zone.duty_required:
            area = remaining
            duty, ntu, eps = duty_full, ntu_full, eps_full
            saturated = math.isinf(zone.duty_required)
        else:
            lo, hi = 0.0, remaining
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                d, _, _ = _zone_duty(zone, mid, c_air, t_air_in)
                if d < zone.duty_required:
                    lo = mid
                else:
                    hi = mid
                if (hi - lo) < AREA_TOL * area_total:
                    break
            area = 0.5 * (lo + hi)
            duty, ntu, eps = _zone_duty(zone, area, c_air, t_air_in)
            saturated = True

        if zone.kind == "two_phase":
            t_ref_out = zone.t_ref_in
        else:
            t_ref_out = zone.t_ref_in - math.copysign(
                duty / zone.c_ref, zone.t_ref_in - t_air_in)
        t_air_out = t_air_in + math.copysign(duty / c_air,
                                             zone.t_ref_in - t_air_in)

        # SIGNED approach: a genuine cross is NEGATIVE. Zero is the
        # asymptotic limit of an infinitely large exchanger, where the
        # air leaves at exactly the refrigerant temperature - saturated,
        # not impossible. Rejecting zero would refuse the limit itself,
        # which the first version of this guard did.
        sign = 1.0 if zone.t_ref_in > t_air_in else -1.0
        approach = min(sign * (zone.t_ref_in - t_air_out),
                       sign * (t_ref_out - t_air_in))
        if approach < -CROSS_TOL:
            raise InfeasibleDesign(
                f"temperature cross inside zone {zone.name!r}: approach "
                f"{approach:.3f} K", where=zone.name, value=approach)
        approach = max(approach, 0.0)

        results.append(ZoneResult(zone, area, duty, t_ref_out, t_air_out,
                                  ntu, eps, approach, saturated))
        remaining -= area

    total_duty = sum(r.duty for r in results)
    completed = [r for r in results if r.saturated]
    return {"zones": results, "duty": total_duty,
            "area_used": area_total - remaining,
            "area_unused": remaining,
            "zones_completed": len(completed),
            "pinch": min((r.approach for r in results if r.area > 0.0),
                         default=float("nan"))}


# --- self-test ---------------------------------------------------------------

def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    # A realistic condensing profile: the coefficient is high at the
    # vapour end and falls as liquid accumulates, varying about 4x.
    def u_condense(x):
        return 500.0 + 1500.0 * x ** 0.8

    # Z1 - THE AVERAGING. The harmonic mean is the physically correct
    # one and is always the smaller, so the arithmetic mean overstates
    # the conductance and undersizes the coil.
    m = two_phase_effective_conductance(u_condense, 0.0, 1.0)
    gap = 100.0 * (m["arithmetic"] / m["harmonic"] - 1.0)
    chk(f"Z1 harmonic {m['harmonic']:.1f} < arithmetic "
        f"{m['arithmetic']:.1f} W/m2K: the arithmetic mean overstates U by "
        f"{gap:.1f} % (U varies {m['variation']:.1f}x)",
        m["harmonic"] < m["arithmetic"] and gap > 5.0)

    # Z1b - and the penalty GROWS with the variation, which is exactly
    # why the convention forbids the mean-quality shortcut where the
    # coefficient varies most.
    gaps = []
    for span in (2.0, 4.0, 10.0):
        mm = two_phase_effective_conductance(
            lambda x, s=span: 500.0 * (1.0 + (s - 1.0) * x), 0.0, 1.0)
        gaps.append(mm["arithmetic"] / mm["harmonic"] - 1.0)
    chk(f"Z1b the penalty grows with the variation "
        f"({100*gaps[0]:.1f} % at 2x, {100*gaps[1]:.1f} % at 4x, "
        f"{100*gaps[2]:.1f} % at 10x)",
        gaps[0] < gaps[1] < gaps[2])

    # Z1c - a constant U makes the two means coincide exactly: the
    # degeneracy that proves the quadrature is an average, not a fudge.
    flat = two_phase_effective_conductance(lambda x: 850.0, 0.1, 0.9)
    chk("Z1c constant U: harmonic == arithmetic == U, exactly",
        abs(flat["harmonic"] - 850.0) < 1e-10
        and abs(flat["arithmetic"] - 850.0) < 1e-10)

    # Z1d - quadrature convergence. The convention asks for 5-7 nodes,
    # so the answer has to be settled there.
    vals = [two_phase_effective_conductance(u_condense, 0.0, 1.0, n)
            ["harmonic"] for n in (3, 5, 7, 12, 20)]
    drift = abs(vals[2] / vals[-1] - 1.0)
    # The profile carries x^0.8, whose derivative is singular at the
    # vapour end, so Gauss-Legendre converges algebraically here rather
    # than spectrally. 0.03 % at seven nodes is three orders of
    # magnitude below the two-phase correlation's own +-25 % band, so
    # the convention's 5-7 is comfortable - but the reason is worth
    # recording, because a smooth-function intuition would expect much
    # faster convergence and might read this as a bug.
    chk(f"Z1d quadrature is converged at 7 nodes to {100*drift:.4f} %, "
        f"far inside the +-25 % the correlation itself carries "
        f"[algebraic convergence: the profile has a fractional-power end]",
        drift < 1e-3)

    # Z2 - zone allocation on a condenser: desuperheat, condense, subcool.
    m_ref, h_fg = 0.02, 190e3
    c_ref_vap, c_ref_liq = m_ref * 1100.0, m_ref * 1400.0
    c_air = 0.45 * 1006.0
    t_sat, t_air = 320.0, 305.0
    u_tp = two_phase_effective_conductance(u_condense, 0.0, 1.0)["harmonic"]
    zones = [
        Zone("desuperheat", "single_phase", m_ref * 1100.0 * 25.0,
             345.0, c_ref_vap, 60.0),
        Zone("condense", "two_phase", m_ref * h_fg, t_sat, math.inf,
             u_tp * 0.06),
        Zone("subcool", "single_phase", math.inf, t_sat, c_ref_liq, 55.0),
    ]
    res = solve_zones(zones, area_total=12.0, c_air=c_air, t_air_in=t_air)
    areas = [r.area for r in res["zones"]]
    chk(f"Z2 three zones allocated "
        f"({areas[0]:.2f} + {areas[1]:.2f} + {areas[2]:.2f} = "
        f"{sum(areas):.2f} m2)",
        abs(sum(areas) - 12.0) < 1e-9 and all(a > 0 for a in areas))

    # Z2b - the condensing zone dominates, as it must: it carries the
    # latent load, which is most of the duty.
    frac = areas[1] / sum(areas)
    chk(f"Z2b the condensing zone takes {100*frac:.0f} % of the area",
        0.3 < frac < 0.95)

    # Z2b2 - THE CEILING THAT AREA CANNOT BUY. A saturated zone has
    # C* = 0, so its duty tends to c_air * (T_sat - T_air_in) and no
    # further: past that, effectiveness is already 1 and extra area buys
    # nothing. This case was written badly the first time - the
    # condensing load exceeded the ceiling, the zone swallowed the whole
    # coil and the subcool zone got zero area. The solver was right and
    # the test was wrong, which is the useful way round.
    ceiling = c_air * (t_sat - t_air)
    huge = solve_zones([Zone("condense", "two_phase", math.inf, t_sat,
                             math.inf, 70.0)], 120.0, c_air, t_air)
    chk(f"Z2b2 a saturated zone cannot exceed c_air*dT = {ceiling:.0f} W "
        f"however much area it is given (got {huge['duty']:.0f} W)",
        huge["duty"] < ceiling and huge["duty"] > 0.999 * ceiling)

    # Z2c - every completed zone delivers exactly the duty it required.
    ok_duty = all(
        abs(r.duty - r.zone.duty_required) < 1e-6 * max(1.0, r.duty)
        for r in res["zones"] if r.saturated
        and not math.isinf(r.zone.duty_required))
    chk("Z2c every completed zone delivers exactly its required duty",
        ok_duty)

    # Z3 - AN UNDERSIZED COIL STOPS HONESTLY: the pass ends inside a
    # zone, with the rest untouched, rather than extrapolating past the
    # refrigerant it has.
    small = solve_zones(zones, area_total=1.2, c_air=c_air, t_air_in=t_air)
    unfinished = [r for r in small["zones"] if not r.saturated]
    chk(f"Z3 an undersized coil ends inside a zone "
        f"({small['zones_completed']} of 3 completed, "
        f"{len(unfinished)} unfinished)",
        small["zones_completed"] < 3 and small["duty"] < res["duty"])

    # Z4 - duty is monotone in area: the property the bisection relies
    # on. If it failed, the allocation would be quietly wrong.
    duties = [solve_zones(zones, a, c_air, t_air)["duty"]
              for a in (1.0, 3.0, 6.0, 12.0, 30.0)]
    chk("Z4 duty rises monotonically with area",
        all(a < b for a, b in zip(duties, duties[1:])))

    # Z5 - the saturated zone is the C* = 0 relation, checked against
    # the closed form directly.
    z = Zone("check", "two_phase", math.inf, 320.0, math.inf, 100.0)
    r5 = solve_zones([z], 5.0, c_air, 305.0)["zones"][0]
    ntu = 100.0 * 5.0 / c_air
    chk(f"Z5 the saturated zone is 1 - exp(-NTU) exactly "
        f"(eps {r5.effectiveness:.6f})",
        abs(r5.effectiveness - (-math.expm1(-ntu))) < 1e-12)

    # Z6 - a temperature cross inside a zone is refused with the zone
    # named. Convention T7 applied to the zone structure.
    # Z6 - A REQUEST NO AREA CAN SATISFY is refused, with the zone
    # named and the shortfall quantified. Note what this is NOT: in
    # counterflow, effectiveness <= 1 makes an internal temperature
    # cross impossible by construction, so the first version of this
    # check could never fire - it kept catching the SATURATED limit
    # instead, where the air leaves at exactly the refrigerant
    # temperature and the approach is zero rather than negative. The
    # real pathology is a duty above the eps = 1 ceiling.
    impossible = Zone("over_ceiling", "single_phase",
                      c_ref_liq * 40.0, 306.0, c_ref_liq, 5000.0)
    try:
        solve_zones([impossible], 200.0, c_air, 305.0)
        chk("Z6 a duty above the eps=1 ceiling is refused by name", False)
    except InfeasibleDesign as exc:
        chk(f"Z6 a duty above the eps=1 ceiling is refused by name "
            f"({exc.where!r}, short by {exc.value:.0f} W)",
            exc.where == "over_ceiling" and exc.value > 0.0)

    # Z6b - and the saturated limit is NOT refused: an exchanger driven
    # to effectiveness 1 has an approach of exactly zero, which is the
    # asymptote of infinite area and not an impossible design.
    sat = solve_zones([Zone("saturated", "two_phase", math.inf, 320.0,
                            math.inf, 400.0)], 60.0, c_air, 305.0)
    chk(f"Z6b the saturated limit is allowed, not refused "
        f"(eps {sat['zones'][0].effectiveness:.6f}, approach "
        f"{sat['pinch']:.2e} K)",
        sat["zones"][0].effectiveness > 0.999999 and sat["pinch"] >= 0.0)

    # Z7 - degenerate requests are typed failures, never NaNs.
    n_typed = 0
    for bad in (lambda: two_phase_effective_conductance(u_condense, 0.5, 0.5),
                lambda: two_phase_effective_conductance(lambda x: -1.0,
                                                        0.0, 1.0),
                lambda: solve_zones(zones, 0.0, c_air, t_air)):
        try:
            bad()
        except ContractError:
            n_typed += 1
    chk(f"Z7 degenerate requests raise typed failures ({n_typed}/3)",
        n_typed == 3)

    failed = [n for n, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\nzones_hx.py: {len(checks) - len(failed)} OK / "
          f"{len(checks)} checks")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(selftest())
