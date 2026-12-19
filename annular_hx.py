#!/usr/bin/env python3
"""QUASAR Phy-HX - annular_hx.py: the involute wrap.

A recuperator that sits BESIDE a microturbine is a box, two elbows and a
metre of hot ducting. A recuperator that sits AROUND it is the engine's
own outer skin: the compressor discharges into its bore at the front,
the combustor takes its air from its bore at the back, and the exhaust
turns once and leaves through it. That is the Capstone C30 arrangement,
and this module is what lets a `plate_fin_osf` design be emitted in it.

Three decisions give the module its shape.

1. **The wrap is an isometry, not an approximation.** The parting sheets
   are involutes of one base circle. Involutes of the same base circle
   are PARALLEL curves - the normal distance between two of them that
   are rotated by `dphi` is `r_b * dphi` everywhere - so a stack of
   constant-thickness layers closes on itself with no wedge-shaped gap
   and no layer that is wider at the rim than at the bore. With

       H = 2 pi r_b                 (the stack closes)
       W = (r_o^2 - r_i^2) / 2 r_b  (the sheet reaches the rim)

   the flat core `W x H x L` the thermal model rated and the annulus
   `r_i .. r_o` that gets built have the SAME frontal area, the same
   number of fin cells, the same free-flow area, the same wetted
   perimeter and the same metal: `W * H = pi (r_o^2 - r_i^2)` exactly.
   Concentric cylindrical layers would not do this - their fin count
   grows with radius and the hot and cold layers sit at different mean
   radii, which is a 1-2 % area mismatch between the two sides and
   outside the 0.5 % parity lock. So the physics is NOT asked again
   after the wrap, and that is a claim: `annular_parity` measures it on
   the mapped cell instead of taking the algebra's word.

2. **Nothing new is searched.** The base radius follows from the stack
   height, the outer radius from the sheet width, and both are already
   in theta. The annulus therefore enters the optimizer as three
   CONSTRAINTS in the place of the three box ones - outer radius, bend
   radius at the bore, overall length - and the design vector, the
   surrogate and the closures do not learn that the core is round.

3. **The cold side is served through the bore; the hot side goes
   straight through.** Air enters and leaves radially through two
   windows in the inner shell, one at each end, and is turned into the
   axial core by a fin-free distributor zone. The exhaust enters the aft
   face and leaves the front face without turning inside the exchanger.
   The window drop does not depend on theta once a share of the budget
   has been RESERVED for it, so it is charged before the search - the
   same rule the box manifolds follow (convention P9) - and the window
   is then sized to spend no more than its reserve.

Axes. `z` is the machine axis and `z = 0` is the FRONT face of the
exchanger (compressor end, exhaust outlet); `+z` points aft. The core
occupies `z in [L_h_in, L_h_in + L]`. Everything is SI inside; the
contract blocks are millimetres with the unit in the key.

Usage:
    python annular_hx.py            # self-test
"""

from __future__ import annotations

import math
import os
import struct
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
for extra in (str(ROOT), str(ROOT / "validation")):
    if extra not in sys.path:
        sys.path.insert(0, extra)

from interfaces_hx import ContractError, PhyHXError          # noqa: E402

#: The envelope kind this module writes into `core.envelope.kind`.
ENVELOPE_KIND = "annulus_involute"

#: The only family the wrap is defined for. A stack of flat, constant-
#: thickness layers is what an involute bends isometrically; a tube bank
#: is not that object.
WRAP_FAMILY = "plate_fin_osf"

#: Smallest bend radius of a sheet, in units of the thicker layer pitch.
#: The radius of curvature of an involute at radius r is
#: sqrt(r^2 - r_b^2): zero ON the base circle, where the sheet would have
#: to be creased. Four layer pitches keeps the strain of a formed fin
#: layer at h / 2 rho = 12.5 %, inside what an annealed austenitic foil
#: takes in one forming step. [M] - own estimate, no source measured on
#: this construction; it is a constraint with a name so that the day a
#: forming trial exists there is one number to replace.
BEND_RADIUS_OVER_PITCH = 4.0

#: Shortest fin-free distributor zone, as a fraction of the sheet arc.
#: The air enters over the axial length of the bore window and has to
#: reach the far edge of the sheet before the fins start; below roughly
#: a 1:3 triangle the outer cells are starved. [M].
HEADER_ASPECT_MIN = 0.35

#: Share of each side's pressure budget RESERVED for the annular
#: headers, charged before the search. Cold: two bore windows, each a
#: ninety-degree turn. Hot: the two fin-free zones the gas crosses on
#: its way through. [M] - a design rule, not a result; the sized window
#: is then checked against the reserve and both numbers are published.
#: The reserve is a trade and not a loss: a window that would overspend
#: it is made LONGER until it does not, so a small reserve costs axial
#: length and a large one costs core. Five per cent is where the window
#: of a 30-100 kW machine sits on its distribution floor instead.
HEADER_RESERVE_COLD = 0.05
HEADER_RESERVE_HOT = 0.05

#: Loss coefficients on the WINDOW dynamic head. The same textbook
#: values `report_hx.manifold_drop` uses for the box manifolds - one
#: turn plus a contraction going in, one turn plus an expansion coming
#: out - and the self-test asserts they have not drifted apart. [M].
K_TURN, K_CONTRACTION, K_EXPANSION = 0.90, 0.50, 1.00
K_WINDOW_IN = K_TURN + K_CONTRACTION
K_WINDOW_OUT = K_TURN + K_EXPANSION

#: Radial clearance between whatever sits in the bore and the inner
#: shell, when the bore radius is derived from a sibling contract. It is
#: the assembly slide fit plus the thermal growth of a 0.1 m hot casing
#: (1 mm at 600 K above the shell). [M].
BORE_CLEARANCE = 3.0e-3

#: Cells above which no inspection patch is meshed. The same number, and
#: the same reason, as `geometry_hx.BREP_CELL_CEILING`: the refusal must
#: come from a rule and not from the machine.
MESH_CELL_CEILING = 2000

#: Chord tolerance of a meshed involute sheet, relative to its length.
SHEET_SEGMENTS_MIN, SHEET_SEGMENTS_MAX = 12, 96

SCHEMA_PORTS = "phyhx-annular-ports-1"


class AnnularError(PhyHXError):
    """The annulus cannot be posed or built. Typed, like every refusal."""


# =============================================================================
# 1. The declared annulus
# =============================================================================


@dataclass(frozen=True)
class AnnulusSpec:
    """What the engineer declares instead of a box. Hashable on purpose:
    it rides inside the frozen `SizingSpec`.

    `r_inner` is the bore - the radius the combustor casing and the
    turbine leave free - and it is an EQUALITY: the sheets start there.
    `r_outer_max` and `length_max` are limits. The two header reserves
    are in pascals and are the amounts already taken out of the budgets
    the spec carries; zero means nothing was reserved, and the headers
    are then sized to `HEADER_RESERVE_*` of whatever budget is there.
    """

    r_inner: float
    r_outer_max: float
    length_max: float
    header_dp_cold: float = 0.0
    header_dp_hot: float = 0.0

    def __post_init__(self):
        if not (0.0 < self.r_inner < self.r_outer_max):
            raise AnnularError(
                f"an annulus needs 0 < r_inner < r_outer_max, got "
                f"{self.r_inner!r} and {self.r_outer_max!r}")
        if self.length_max <= 0.0:
            raise AnnularError("the annulus length limit must be positive")
        if self.header_dp_cold < 0.0 or self.header_dp_hot < 0.0:
            raise AnnularError("a header reserve cannot be negative")

    @property
    def bounding_box(self) -> tuple:
        """(width, height, length) of the box the annulus fits in."""
        return (2.0 * self.r_outer_max, 2.0 * self.r_outer_max,
                self.length_max)


def parse_annulus(text: str) -> AnnulusSpec:
    """`r_inner,r_outer_max,length_max` in metres -> AnnulusSpec."""
    try:
        parts = tuple(float(x) for x in str(text).split(","))
    except ValueError:
        raise AnnularError(f"--annulus wants three metres, got {text!r}")
    if len(parts) != 3:
        raise AnnularError("--annulus is r_inner,r_outer_max,length_max in "
                           "metres")
    return AnnulusSpec(*parts)


# =============================================================================
# 2. The involute, and the map that carries a flat stack onto it
# =============================================================================


@dataclass(frozen=True)
class InvoluteWrap:
    """One wrapped core. Every number follows from (W, H, r_inner)."""

    r_inner: float
    r_base: float
    r_outer: float
    sheet_arc: float              # W: arc length of one sheet, bore to rim
    stack_circumference: float    # H: what the stack has to close around

    @property
    def closes(self) -> bool:
        """False when the stack is taller than the bore is round: the
        base circle would lie OUTSIDE the bore and the sheets could not
        start on it."""
        return self.r_base < self.r_inner

    @property
    def ell_inner(self) -> float:
        """Tangent length at the bore = radius of curvature there."""
        return math.sqrt(max(self.r_inner ** 2 - self.r_base ** 2, 0.0))

    @property
    def ell_outer(self) -> float:
        return math.sqrt(max(self.r_outer ** 2 - self.r_base ** 2, 0.0))

    @property
    def bend_radius_min(self) -> float:
        return self.ell_inner

    @property
    def lean_inner(self) -> float:
        """Angle between the sheet and the radial direction at the bore."""
        return math.acos(min(1.0, self.r_base / self.r_inner))

    @property
    def lean_outer(self) -> float:
        return math.acos(min(1.0, self.r_base / self.r_outer))

    @property
    def sweep(self) -> float:
        """Polar angle a sheet covers between the bore and the rim."""
        def polar(ell):
            return ell / self.r_base - math.atan2(ell, self.r_base)
        return polar(self.ell_outer) - polar(self.ell_inner)

    @property
    def area(self) -> float:
        return math.pi * (self.r_outer ** 2 - self.r_inner ** 2)


def wrap_core(width: float, stack_height: float,
              r_inner: float) -> InvoluteWrap:
    """The annulus a flat core `width x stack_height` becomes.

    Never raises on a stack that does not close: `closes` says so and
    the bend-radius constraint carries the margin, because the optimizer
    needs a finite number at every theta and not an exception.
    """
    if min(width, stack_height, r_inner) <= 0.0:
        raise AnnularError("a wrap needs positive width, height and bore")
    r_b = stack_height / (2.0 * math.pi)
    r_o = math.sqrt(r_inner ** 2 + 2.0 * r_b * width)
    return InvoluteWrap(r_inner=r_inner, r_base=r_b, r_outer=r_o,
                        sheet_arc=width, stack_circumference=stack_height)


def flat_to_annulus(wrap: InvoluteWrap, x, v_centre: float = 0.0,
                    dv=0.0) -> np.ndarray:
    """Carry flat-stack points onto the wrapped core. Vectorised.

    `x` is the arc length along a sheet measured from the bore, `v_centre`
    the stack coordinate of the sheet (or fin layer) the point belongs
    to, and `dv` the normal offset from that sheet's mid-surface.

    The layer is located by ROTATION (every sheet is the same involute,
    turned by `v_centre / r_b`), and the point inside it by an offset
    along the sheet NORMAL, which for an involute is the tangent line of
    the base circle. Doing the second step by rotation as well would be
    area-preserving but would shear every fin web into an arc of length
    `h r / r_b`; the webs are straight and normal, and the map says so.
    """
    if not wrap.closes:
        raise AnnularError(
            f"the stack ({1e3 * wrap.stack_circumference:.1f} mm) is "
            f"longer than the bore circumference "
            f"({1e3 * 2 * math.pi * wrap.r_inner:.1f} mm): the base "
            "circle lies outside the bore and there is no involute to "
            "map onto")
    x = np.asarray(x, dtype=float)
    dv = np.asarray(dv, dtype=float)
    r_b = wrap.r_base
    ell0 = np.sqrt(wrap.ell_inner ** 2 + 2.0 * r_b * x)
    th = ell0 / r_b + v_centre / r_b
    ell = ell0 - dv
    px = r_b * np.cos(th) + ell * np.sin(th)
    py = r_b * np.sin(th) - ell * np.cos(th)
    return np.stack(np.broadcast_arrays(px, py), axis=-1)


# =============================================================================
# 3. One wrapped design: radii, headers, margins
# =============================================================================


def _rho(fluid: str, t_k: float, p_pa: float) -> float:
    import design_space_hx as ds                 # lazy: ds imports this
    return float(ds._fluid_state(fluid, t_k, p_pa).rho)


def _mu(fluid: str, t_k: float, p_pa: float) -> float:
    import design_space_hx as ds
    return float(ds._fluid_state(fluid, t_k, p_pa).mu)


def _surfaces(core):
    try:
        return core.extra["surface_hot"], core.extra["surface_cold"]
    except (KeyError, AttributeError, TypeError):
        raise ContractError(
            "the involute wrap is defined for the plate-fin family only: "
            "it bends a stack of flat constant-thickness layers, and this "
            "core does not carry one")


def evaluate_core(core, spec) -> dict:
    """Everything the annulus adds to one rated core. Pure and cheap.

    Reads the core's dimensions and its two fin surfaces, never theta:
    whatever built the core, this describes how THAT core wraps.
    """
    ann = spec.annulus
    if ann is None:
        raise ContractError("evaluate_core was asked about a spec that "
                            "declares no annulus")
    surf_h, surf_c = _surfaces(core)
    width, stack, length = core.dimensions
    wrap = wrap_core(width, stack, ann.r_inner)
    pitch_h = surf_h.b + surf_h.a
    pitch_c = surf_c.b + surf_c.a
    period = pitch_h + pitch_c
    n_periods = stack / period
    open_cold = surf_c.b / period
    open_hot = surf_h.b / period

    # --- the two bore windows of the cold side --------------------------
    # Conservative on purpose: the outlet window is sized at the density
    # the air would have at the HOT inlet temperature, which it never
    # quite reaches. That keeps the window independent of the rating and
    # therefore chargeable before the search.
    rho_in = _rho(spec.fluid_cold, spec.t_cold_in, spec.p_cold_in)
    rho_out = _rho(spec.fluid_cold, spec.t_hot_in, spec.p_cold_in)
    reserve_c = ann.header_dp_cold or (
        HEADER_RESERVE_COLD * spec.dp_budget_cold)
    floor = HEADER_ASPECT_MIN * width
    per_len = 2.0 * math.pi * ann.r_inner * open_cold
    windows = {}
    for tag, rho, k in (("in", rho_in, K_WINDOW_IN),
                        ("out", rho_out, K_WINDOW_OUT)):
        q_allow = max(0.5 * reserve_c / k, 1e-9)
        v_allow = math.sqrt(2.0 * q_allow / rho)
        l_dp = spec.m_dot_cold / (rho * v_allow * per_len)
        l_h = max(l_dp, floor)
        v = spec.m_dot_cold / (rho * per_len * l_h)
        windows[tag] = {
            "length": l_h, "area_open": per_len * l_h, "velocity": v,
            "rho": rho, "k": k, "dp": k * 0.5 * rho * v * v,
            "sized_by": "pressure_reserve" if l_dp >= floor
            else "distribution_floor"}
    l_total = length + windows["in"]["length"] + windows["out"]["length"]

    # --- the fin-free zones the hot gas crosses --------------------------
    # A plain gap of height b_h between two sheets, at the Reynolds
    # number of the gap. Laminar parallel plates (f_D = 96/Re) or
    # Blasius, joined at 2300: a declared estimate, not a closure.
    t_mean = 0.5 * (spec.t_hot_in + spec.t_cold_in)
    rho_h = _rho(spec.fluid_hot, t_mean, spec.p_hot_in)
    mu_h = _mu(spec.fluid_hot, t_mean, spec.p_hot_in)
    a_gap = wrap.area * open_hot
    v_gap = spec.m_dot_hot / max(rho_h * a_gap, 1e-30)
    d_gap = 2.0 * surf_h.b
    re_gap = rho_h * v_gap * d_gap / max(mu_h, 1e-30)
    f_d = 96.0 / max(re_gap, 1e-9) if re_gap < 2300.0 \
        else 0.316 * re_gap ** -0.25
    dp_hot_zones = (f_d * (l_total - length) / d_gap
                    * 0.5 * rho_h * v_gap ** 2)
    reserve_h = ann.header_dp_hot or (HEADER_RESERVE_HOT
                                      * spec.dp_budget_hot)

    bend_required = BEND_RADIUS_OVER_PITCH * max(pitch_h, pitch_c)
    return {
        "wrap": wrap, "annulus": ann,
        "length_core": length, "length_total": l_total,
        "period": period, "n_periods": n_periods,
        "pitch_hot": pitch_h, "pitch_cold": pitch_c,
        "open_fraction_cold": open_cold, "open_fraction_hot": open_hot,
        "windows": windows,
        "header_dp_cold": windows["in"]["dp"] + windows["out"]["dp"],
        "header_dp_cold_reserved": reserve_c,
        "header_dp_hot": dp_hot_zones,
        "header_dp_hot_reserved": reserve_h,
        "hot_gap": {"velocity": v_gap, "reynolds": re_gap, "f_darcy": f_d,
                    "area_open": a_gap, "rho": rho_h},
        "bend_radius_required": bend_required,
        "volume_envelope": wrap.area * l_total,
        "volume_core": wrap.area * length,
        "volume_bore": math.pi * ann.r_inner ** 2 * l_total,
    }


#: The three constraints that REPLACE the box ones when an annulus is
#: declared. Same prefix, same sign convention: g <= 0 is feasible.
CONSTRAINT_NAMES = ("gC_annulus_outer_radius", "gC_annulus_bend_radius",
                    "gC_annulus_length")


def constraints(info: dict) -> list:
    """g <= 0 is feasible; continuous and finite at every theta.

    The bend-radius term is written on the SQUARE of the tangent length
    so that it stays real when the stack does not close at all:
    `ell_i^2 = r_i^2 - r_b^2 >= ell_req^2` is the same statement as
    `(r_b^2 + ell_req^2) / r_i^2 <= 1`, and the second one has a value
    on both sides of the base circle. A constraint that turns into a
    NaN exactly where the design is worst gives the search nothing to
    climb out with.
    """
    wrap, ann = info["wrap"], info["annulus"]
    req = info["bend_radius_required"]
    return [
        wrap.r_outer / ann.r_outer_max - 1.0,
        (wrap.r_base ** 2 + req ** 2) / wrap.r_inner ** 2 - 1.0,
        info["length_total"] / ann.length_max - 1.0,
    ]


def header_reserve(spec, ann: AnnulusSpec) -> tuple:
    """(spec with the reserves taken out, the AnnulusSpec recording them).

    This is convention P9 applied to the bore windows: the toll is fixed
    before the search, the core is sized against what is left, and the
    window is then sized to spend no more than its toll.
    """
    from dataclasses import replace
    r_c = HEADER_RESERVE_COLD * spec.dp_budget_cold
    r_h = HEADER_RESERVE_HOT * spec.dp_budget_hot
    ann = replace(ann, header_dp_cold=r_c, header_dp_hot=r_h)
    return (replace(spec, dp_budget_cold=spec.dp_budget_cold - r_c,
                    dp_budget_hot=spec.dp_budget_hot - r_h,
                    envelope=ann.bounding_box, annulus=ann), ann)


def with_headers(rec: dict, spec) -> dict:
    """A copy of the record whose pressure drops carry the annular
    header blocks, so that A5's six-block picture is whole."""
    from dataclasses import replace
    info = evaluate_core(rec["core"], spec)
    out = dict(rec)
    out["dp_cold"] = replace(rec["dp_cold"], headers=info["header_dp_cold"])
    out["dp_hot"] = replace(rec["dp_hot"], headers=info["header_dp_hot"])
    out["annular"] = info
    return out


# =============================================================================
# 4. The parity of the wrap, MEASURED on the mapped cell
# =============================================================================


def _polygon_area(p: np.ndarray) -> float:
    x, y = p[:, 0], p[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1))
                           - np.dot(y, np.roll(x, -1))))


def _polygon_perimeter(p: np.ndarray) -> float:
    return float(np.sum(np.linalg.norm(p - np.roll(p, -1, axis=0), axis=1)))


def _mapped_channel(wrap: InvoluteWrap, x0: float, s: float, h: float,
                    n: int = 48) -> np.ndarray:
    """The clear channel `s x h`, centred on its layer, on the involute."""
    xs = np.linspace(x0, x0 + s, n)
    lower = flat_to_annulus(wrap, xs, 0.0, -0.5 * h)
    upper = flat_to_annulus(wrap, xs[::-1], 0.0, +0.5 * h)
    return np.vstack([lower, upper])


def annular_parity(core, wrap: InvoluteWrap) -> dict:
    """What the mapped cell measures against the flat cell the L0 used.

    Four quantities, each the worst over three stations (bore, middle,
    rim) and both sides: the free-flow area and the wetted perimeter of
    one channel, the arc length of a sheet, and the normal gap between
    two neighbouring sheets. The first two are what the thermal model
    multiplied; the last two are the two identities the wrap rests on.
    The bore is the station that matters - curvature is strongest there
    - and it is why the station list starts on it.
    """
    surf_h, surf_c = _surfaces(core)
    err_area = err_perim = 0.0
    for surf in (surf_h, surf_c):
        for frac in (0.0, 0.5, 1.0):
            x0 = frac * max(wrap.sheet_arc - surf.s, 0.0)
            poly = _mapped_channel(wrap, x0, surf.s, surf.h)
            err_area = max(err_area, abs(
                _polygon_area(poly) / (surf.s * surf.h) - 1.0))
            err_perim = max(err_perim, abs(
                _polygon_perimeter(poly)
                / (2.0 * (surf.s + surf.h)) - 1.0))
    xs = np.linspace(0.0, wrap.sheet_arc, 4001)
    sheet = flat_to_annulus(wrap, xs)
    arc = float(np.sum(np.linalg.norm(np.diff(sheet, axis=0), axis=1)))
    period = (surf_h.b + surf_h.a) + (surf_c.b + surf_c.a)
    other = flat_to_annulus(wrap, xs, period)
    probe = sheet[400:3601:400]
    gap = np.array([np.min(np.linalg.norm(other - q, axis=1))
                    for q in probe])
    r_end = float(np.linalg.norm(sheet[-1]))
    return {
        "channel_area_err": float(err_area),
        "channel_perimeter_err": float(err_perim),
        "sheet_arc_err": arc / wrap.sheet_arc - 1.0,
        "sheet_gap_err": float(np.max(np.abs(gap / period - 1.0))),
        "rim_radius_err": r_end / wrap.r_outer - 1.0,
        "frontal_area_err": (wrap.sheet_arc * wrap.stack_circumference
                             / wrap.area - 1.0),
        "stations": ["bore", "middle", "rim"],
    }


def parity_worst(par: dict) -> float:
    return max(abs(par[k]) for k in (
        "channel_area_err", "channel_perimeter_err", "sheet_arc_err",
        "sheet_gap_err", "rim_radius_err", "frontal_area_err"))


# =============================================================================
# 5. The contract blocks
# =============================================================================


def envelope_block(info: dict) -> dict:
    """`core.envelope` for a wrapped core.

    `L_mm`, `W_mm` and `H_mm` are kept and mean what they always meant -
    the flat core the pattern counts multiply - so a consumer that only
    knows boxes still reads a consistent pattern. `kind` is what tells
    it the box was bent.
    """
    wrap, ann = info["wrap"], info["annulus"]
    win = info["windows"]
    return {
        "kind": ENVELOPE_KIND,
        "L_mm": 1e3 * info["length_core"],
        "W_mm": 1e3 * wrap.sheet_arc,
        "H_mm": 1e3 * wrap.stack_circumference,
        "r_inner_mm": 1e3 * wrap.r_inner,
        "r_outer_mm": 1e3 * wrap.r_outer,
        "r_base_mm": 1e3 * wrap.r_base,
        "n_periods": int(round(info["n_periods"])),
        "stack_period_mm": 1e3 * info["period"],
        "bend_radius_min_mm": 1e3 * wrap.bend_radius_min,
        "bend_radius_required_mm": 1e3 * info["bend_radius_required"],
        "lean_inner_deg": math.degrees(wrap.lean_inner),
        "lean_outer_deg": math.degrees(wrap.lean_outer),
        "sweep_deg": math.degrees(wrap.sweep),
        "L_header_cold_in_mm": 1e3 * win["in"]["length"],
        "L_header_cold_out_mm": 1e3 * win["out"]["length"],
        "L_total_mm": 1e3 * info["length_total"],
        "limits": {"r_outer_max_mm": 1e3 * ann.r_outer_max,
                   "length_max_mm": 1e3 * ann.length_max},
        "axis": "z = machine axis; z = 0 is the FRONT face (compressor "
                "end, exhaust outlet); +z points aft",
        "identities": {
            "stack_closes": "n_periods * stack_period_mm = 2 pi r_base_mm",
            "sheet_reaches_rim":
                "r_outer_mm^2 - r_inner_mm^2 = 2 r_base_mm W_mm",
            "bend_radius": "bend_radius_min_mm^2 = r_inner_mm^2 - "
                           "r_base_mm^2"},
        "volume_envelope_m3": info["volume_envelope"],
        "volume_bore_m3": info["volume_bore"],
    }


def ports_block(info: dict, spec, z_offset: float = 0.0,
                mates: dict | None = None) -> dict:
    """The four annular ports, as surfaces a sibling can bolt to.

    `z_offset` moves the exchanger's own datum into a package frame; the
    block says which frame it is in so that nobody has to guess.
    """
    wrap = info["wrap"]
    win = info["windows"]
    l_tot = info["length_total"]
    mates = mates or {}
    face_open = info["hot_gap"]["area_open"]

    def z(v):
        return 1e3 * (v + z_offset)

    def window(tag, z0, z1, direction, t_k):
        w = win[tag]
        return {"kind": "bore_window", "r_mm": 1e3 * wrap.r_inner,
                "z0_mm": z(z0), "z1_mm": z(z1), "direction": direction,
                "area_open_mm2": 1e6 * w["area_open"],
                "open_fraction": info["open_fraction_cold"],
                "velocity_m_s": w["velocity"], "dp_Pa": w["dp"],
                "sized_by": w["sized_by"], "T0_K": t_k,
                "P0_Pa": spec.p_cold_in, "mdot_kg_s": spec.m_dot_cold,
                "mates": mates.get("cold_" + tag)}

    def face(z_at, t_k, key):
        return {"kind": "annular_face", "z_mm": z(z_at),
                "r_in_mm": 1e3 * wrap.r_inner,
                "r_out_mm": 1e3 * wrap.r_outer, "direction": "-z",
                "area_open_mm2": 1e6 * face_open,
                "open_fraction": info["open_fraction_hot"],
                "velocity_m_s": info["hot_gap"]["velocity"],
                "T0_K": t_k, "P0_Pa": spec.p_hot_in,
                "mdot_kg_s": spec.m_dot_hot, "mates": mates.get(key)}

    return {
        "schema": SCHEMA_PORTS,
        "frame": "package" if z_offset else "exchanger",
        "z_offset_mm": 1e3 * z_offset,
        "cold_in": window("in", 0.0, win["in"]["length"], "+r",
                          spec.t_cold_in),
        "cold_out": window("out", l_tot - win["out"]["length"], l_tot,
                           "-r", None),
        "hot_in": face(l_tot, spec.t_hot_in, "hot_in"),
        "hot_out": face(0.0, None, "hot_out"),
        "header_dp": {
            "cold_Pa": info["header_dp_cold"],
            "cold_reserved_Pa": info["header_dp_cold_reserved"],
            "hot_Pa": info["header_dp_hot"],
            "hot_reserved_Pa": info["header_dp_hot_reserved"],
            "marks": "[M] textbook K factors on the window head and a "
                     "plain-gap friction estimate; no fitted content"},
    }


# =============================================================================
# 6. Meshes - the wrapped sheets and an inspection patch, as STL
# =============================================================================
#
# Pure NumPy and binary STL, so the annulus can be LOOKED AT on a machine
# that has neither CadQuery nor .NET. Layer 5c (PicoGK) is still the only
# route to a printable part: what is written here is inspection geometry
# at LOD-C, and the contract's artifact list says so.


def _hexahedron(corners: np.ndarray) -> np.ndarray:
    """Twelve triangles of a hexahedron given as [2, 2, 2, 3] corners,
    indexed (x-side, v-side, z-side). Outward for a right-handed box."""
    c = corners
    quads = [
        (c[0, 0, 0], c[0, 1, 0], c[1, 1, 0], c[1, 0, 0]),   # z-
        (c[0, 0, 1], c[1, 0, 1], c[1, 1, 1], c[0, 1, 1]),   # z+
        (c[0, 0, 0], c[1, 0, 0], c[1, 0, 1], c[0, 0, 1]),   # v-
        (c[0, 1, 0], c[0, 1, 1], c[1, 1, 1], c[1, 1, 0]),   # v+
        (c[0, 0, 0], c[0, 0, 1], c[0, 1, 1], c[0, 1, 0]),   # x-
        (c[1, 0, 0], c[1, 1, 0], c[1, 1, 1], c[1, 0, 1]),   # x+
    ]
    tris = []
    for a, b, cc, d in quads:
        tris.append((a, b, cc))
        tris.append((a, cc, d))
    return np.array(tris, dtype=float)


def _mapped_box(wrap, x0, x1, v_centre, dv0, dv1, z0, z1,
                n_x: int = 1) -> np.ndarray:
    """A flat box carried onto the involute, as `n_x` hexahedra."""
    xs = np.linspace(x0, x1, n_x + 1)
    out = []
    for i in range(n_x):
        c = np.empty((2, 2, 2, 3))
        for a, xv in enumerate((xs[i], xs[i + 1])):
            for b, dv in enumerate((dv0, dv1)):
                p = flat_to_annulus(wrap, xv, v_centre, dv)
                for k, zv in enumerate((z0, z1)):
                    c[a, b, k] = (p[0], p[1], zv)
        out.append(_hexahedron(c))
    return np.concatenate(out)


def _oriented(tris: np.ndarray) -> np.ndarray:
    """Flip the mesh if its signed volume is negative. The involute map
    is orientation-preserving or not depending on which way the stack
    coordinate was chosen to run, and STL wants outward normals."""
    return tris if mesh_volume(tris) >= 0.0 else tris[:, ::-1, :]


def mesh_volume(tris: np.ndarray) -> float:
    """Signed volume by the divergence theorem. Exact for a closed mesh."""
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    return float(np.sum(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6.0)


def _sheet_segments(wrap: InvoluteWrap) -> int:
    n = int(math.ceil(math.degrees(
        (wrap.ell_outer - wrap.ell_inner) / wrap.r_base) / 4.0))
    return min(max(n, SHEET_SEGMENTS_MIN), SHEET_SEGMENTS_MAX)


def _tube(r_in: float, r_out: float, z0: float, z1: float,
          n: int = 180) -> np.ndarray:
    """A closed cylindrical shell, as wedge hexahedra."""
    ang = np.linspace(0.0, 2.0 * math.pi, n + 1)
    out = []
    for i in range(n):
        c = np.empty((2, 2, 2, 3))
        for a, th in enumerate((ang[i], ang[i + 1])):
            for b, r in enumerate((r_in, r_out)):
                for k, zv in enumerate((z0, z1)):
                    c[a, b, k] = (r * math.cos(th), r * math.sin(th), zv)
        out.append(_hexahedron(c))
    return np.concatenate(out)


def sheets_mesh(info: dict, plate_thickness: float,
                shell_thickness: float = 1.0e-3) -> np.ndarray:
    """Every parting sheet of the core, plus the two shells. Metres.

    This is the PATTERN made visible: `2 * n_periods` involute sheets,
    bore to rim, over the core length. No fins - the full core is never
    instantiated, on this route or any other - so what the file shows is
    how the stack closes, which is the thing a drawing of a box cannot.
    """
    wrap = info["wrap"]
    n_per = int(round(info["n_periods"]))
    z0 = info["windows"]["in"]["length"]
    z1 = z0 + info["length_core"]
    seg = _sheet_segments(wrap)
    # uniform in tangent length, i.e. in turning angle: constant chord
    # error along the sheet instead of all of it at the bore
    ell = np.linspace(wrap.ell_inner, wrap.ell_outer, seg + 1)
    xs = (ell ** 2 - wrap.ell_inner ** 2) / (2.0 * wrap.r_base)
    half = 0.5 * plate_thickness
    parts = []
    for k in range(n_per):
        for v_c in (k * info["period"] + info["pitch_hot"] - half,
                    (k + 1) * info["period"] - half):
            for i in range(seg):
                parts.append(_mapped_box(wrap, xs[i], xs[i + 1], v_c,
                                         -half, half, z0, z1))
    sheets = _oriented(np.concatenate(parts))
    l_tot = info["length_total"]
    shells = np.concatenate([
        _tube(wrap.r_inner - shell_thickness, wrap.r_inner, z0, z1),
        _tube(wrap.r_outer, wrap.r_outer + shell_thickness, 0.0, l_tot)])
    return np.concatenate([sheets, _oriented(shells)])


def patch_mesh(info: dict, core, n=(2, 6, 2)) -> dict:
    """LOD-C on the involute: `n = (periods, cells, strips)` for real.

    Built from the same clear dimensions the closed forms use - one
    wall and one cap per fin cell, two plates per period - so the volume
    the mesh measures can be compared with the analytic metal of the
    same cells. The patch starts AT THE BORE, where the curvature is
    largest: a patch from the middle of the sheet would flatter the map.
    """
    periods, cells, strips = (int(v) for v in n)
    total = 2 * periods * cells * strips
    if total > MESH_CELL_CEILING:
        raise AnnularError(
            f"a {n} patch is {total} fin cells, above the "
            f"{MESH_CELL_CEILING}-cell ceiling. LOD-C is an inspection "
            "patch; a core goes out as its envelope plus its pattern")
    wrap = info["wrap"]
    surf_h, surf_c = _surfaces(core)
    ell = surf_h.l
    a = surf_h.a
    z_base = info["windows"]["in"]["length"]
    parts, metal = [], 0.0
    for k in range(periods):
        v0 = k * info["period"]
        for surf, v_lay in ((surf_h, v0), (surf_c, v0 + info["pitch_hot"])):
            pitch = surf.s + surf.t
            v_c = v_lay + 0.5 * surf.h
            n_cells = max(1, int(round(cells * (surf_h.s + surf_h.t)
                                       / pitch)))
            for j in range(strips):
                zs, ze = z_base + j * ell, z_base + (j + 1) * ell
                shift = 0.5 * pitch if j % 2 else 0.0
                for i in range(n_cells):
                    x0 = i * pitch + shift
                    parts.append(_mapped_box(
                        wrap, x0, x0 + surf.t, v_c,
                        -0.5 * surf.h, 0.5 * surf.h, zs, ze))
                    parts.append(_mapped_box(
                        wrap, x0, x0 + pitch, v_c,
                        0.5 * surf.h, 0.5 * surf.h + surf.t, zs, ze,
                        n_x=2))
                    metal += surf.t * (surf.h + surf.s) * ell
            # the plate that closes this layer
            span = cells * (surf_h.s + surf_h.t) + 0.5 * pitch
            v_p = v_lay + surf.b + 0.5 * a
            parts.append(_mapped_box(
                wrap, 0.0, span, v_p, -0.5 * a, 0.5 * a,
                z_base, z_base + strips * ell, n_x=max(4, 2 * cells)))
            metal += span * a * strips * ell
    tris = _oriented(np.concatenate(parts))
    v_mesh = mesh_volume(tris)
    return {"triangles": tris, "volume_mesh_m3": v_mesh,
            "volume_analytic_m3": metal,
            "volume_err": v_mesh / metal - 1.0,
            "cells": total, "n": [periods, cells, strips],
            "note": "the mesh counts the fin corner t^2 that the thin-"
                    "wall closed form does not; the gap is REPORTED, as "
                    "it is on the CadQuery cell (check Y5b)"}


def write_stl(path: str, tris: np.ndarray, scale: float = 1e3,
              name: str = "phy-hx annular") -> str:
    """Binary STL, millimetres by default. Deterministic bytes."""
    t = np.asarray(tris, dtype=float) * scale
    nrm = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    lens = np.linalg.norm(nrm, axis=1)
    nrm = nrm / np.where(lens > 0.0, lens, 1.0)[:, None]
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    rec = np.zeros(len(t), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)),
                                  ("a", "<u2")])
    rec["n"], rec["v"] = nrm, t
    with open(path, "wb") as fh:
        fh.write(name.encode("ascii", "replace")[:80].ljust(80, b" "))
        fh.write(struct.pack("<I", len(t)))
        fh.write(rec.tobytes())
    return path


# =============================================================================
# 7. Figures - hand-written SVG, like every figure of the report
# =============================================================================


def _f(v: float) -> str:
    return f"{v:.2f}"


def fig_cross_section(info: dict, size: int = 420,
                      max_sheets: int = 72) -> str:
    """The r-theta section: bore, rim, base circle and the sheets.

    Not every sheet is drawn when there are hundreds of them - a figure
    that is solid ink says nothing - and the caption states how many are
    shown out of how many exist.
    """
    wrap = info["wrap"]
    n_sheets = 2 * int(round(info["n_periods"]))
    step = max(1, int(math.ceil(n_sheets / max_sheets)))
    c = size / 2.0
    k = (c - 26.0) / wrap.r_outer
    out = [f'<circle cx="{_f(c)}" cy="{_f(c)}" r="{_f(k * wrap.r_outer)}" '
           'fill="#eef2f6" stroke="#2c3e50" stroke-width="1.4"/>',
           f'<circle cx="{_f(c)}" cy="{_f(c)}" r="{_f(k * wrap.r_inner)}" '
           'fill="#ffffff" stroke="#2c3e50" stroke-width="1.4"/>',
           f'<circle cx="{_f(c)}" cy="{_f(c)}" r="{_f(k * wrap.r_base)}" '
           'fill="none" stroke="#c0392b" stroke-width="0.9" '
           'stroke-dasharray="4 3"/>']
    xs = np.linspace(0.0, wrap.sheet_arc, 28)
    for i in range(0, n_sheets, step):
        v_c = (i // 2) * info["period"] + (
            info["pitch_hot"] if i % 2 == 0 else info["period"])
        pts = flat_to_annulus(wrap, xs, v_c)
        d = " ".join(f"{_f(c + k * p[0])},{_f(c - k * p[1])}" for p in pts)
        colour = "#c0392b" if (i // step) % 2 == 0 else "#2471a3"
        out.append(f'<polyline points="{d}" fill="none" stroke="{colour}" '
                   'stroke-width="0.7"/>')
    out.append(
        f'<text x="{_f(c)}" y="{_f(size - 6)}" text-anchor="middle" '
        f'class="axis">{n_sheets // step} of {n_sheets} parting sheets '
        f'drawn; dashed = base circle r_b '
        f'{1e3 * wrap.r_base:.1f} mm</text>')
    out.append(
        f'<text x="{_f(c)}" y="{_f(c + 4)}" text-anchor="middle" '
        f'class="axis">bore {1e3 * wrap.r_inner:.0f} mm</text>')
    return "".join(out)


def fig_meridional(info: dict, width: int = 640, height: int = 250) -> str:
    """The r-z half section: core, the two distributor zones, the four
    ports and which way each stream goes."""
    wrap = info["wrap"]
    win = info["windows"]
    l_tot = info["length_total"]
    pad = 46.0
    kz = (width - 2 * pad) / l_tot
    kr = (height - 2 * pad) / wrap.r_outer
    k = min(kz, kr)
    x_off = 0.5 * (width - k * l_tot)

    def px(z):
        return x_off + k * z

    def py(r):
        return height - pad - k * r

    z_a = win["in"]["length"]
    z_b = z_a + info["length_core"]
    out = [f'<line x1="{_f(px(0) - 14)}" y1="{_f(py(0))}" '
           f'x2="{_f(px(l_tot) + 14)}" y2="{_f(py(0))}" stroke="#7f8c8d" '
           'stroke-width="0.8" stroke-dasharray="8 3 2 3"/>']
    for z0, z1, fill in ((0.0, z_a, "#d6eaf8"), (z_a, z_b, "#f5cba7"),
                         (z_b, l_tot, "#d6eaf8")):
        out.append(
            f'<rect x="{_f(px(z0))}" y="{_f(py(wrap.r_outer))}" '
            f'width="{_f(k * (z1 - z0))}" '
            f'height="{_f(k * (wrap.r_outer - wrap.r_inner))}" '
            f'fill="{fill}" stroke="#2c3e50" stroke-width="1"/>')
    mid = 0.5 * (wrap.r_inner + wrap.r_outer)

    def arrow(x0, y0, x1, y1, colour):
        return (f'<line x1="{_f(x0)}" y1="{_f(y0)}" x2="{_f(x1)}" '
                f'y2="{_f(y1)}" stroke="{colour}" stroke-width="2"/>'
                f'<circle cx="{_f(x1)}" cy="{_f(y1)}" r="3.2" '
                f'fill="{colour}"/>')

    # cold: in through the front bore window, out through the aft one
    out.append(arrow(px(0.5 * z_a), py(wrap.r_inner) + 26,
                     px(0.5 * z_a), py(wrap.r_inner) - 8, "#2471a3"))
    out.append(arrow(px(0.5 * (z_b + l_tot)), py(wrap.r_inner) - 8,
                     px(0.5 * (z_b + l_tot)), py(wrap.r_inner) + 26,
                     "#2471a3"))
    out.append(arrow(px(z_a + 8 / k), py(mid) + 8,
                     px(z_b - 8 / k), py(mid) + 8, "#2471a3"))
    # hot: aft face to front face
    out.append(arrow(px(l_tot) + 30, py(mid) - 8,
                     px(l_tot) + 2, py(mid) - 8, "#c0392b"))
    out.append(arrow(px(z_b - 8 / k), py(mid) - 8,
                     px(z_a + 8 / k), py(mid) - 8, "#c0392b"))
    out.append(arrow(px(0) - 2, py(mid) - 8,
                     px(0) - 30, py(mid) - 8, "#c0392b"))
    labels = [
        (px(0.5 * z_a), py(wrap.r_inner) + 40, "cold in"),
        (px(0.5 * (z_b + l_tot)), py(wrap.r_inner) + 40, "cold out"),
        (px(l_tot) + 22, py(mid) - 16, "hot in"),
        (px(0) - 22, py(mid) - 16, "hot out"),
        (px(0.5 * (z_a + z_b)), py(wrap.r_outer) - 6,
         f"core {1e3 * info['length_core']:.0f} mm of "
         f"{1e3 * l_tot:.0f} mm; r {1e3 * wrap.r_inner:.0f} to "
         f"{1e3 * wrap.r_outer:.0f} mm"),
    ]
    for x, y, text in labels:
        out.append(f'<text x="{_f(x)}" y="{_f(y)}" text-anchor="middle" '
                   f'class="axis">{text}</text>')
    return "".join(out)


# =============================================================================
# self-test
# =============================================================================


def reference_case():
    """A 30 kW-class recuperator wound around a 140 mm bore.

    `(family, theta, spec)` for the self-tests of this module and of the
    layers above it - one specimen, so that three files do not each
    carry their own slightly different annulus. It is NOT an optimum:
    it is the reference plate-fin theta with the stack height and sheet
    width chosen so that the wrap closes on a C30-sized bore.
    """
    import design_space_hx as ds
    from dataclasses import replace
    fam = ds.PlateFinOSF()
    th = ds.reference_theta("plate_fin_osf").copy()
    th[1] = th[3] = 3.0e-3
    th[6], th[7], th[8] = 236.0, 0.18, 0.30
    ann = AnnulusSpec(r_inner=0.140, r_outer_max=0.27, length_max=0.48)
    base = replace(ds.recuperator_spec(), m_dot_hot=0.31, m_dot_cold=0.31,
                   envelope=ann.bounding_box, mass_max=60.0)
    spec, _ = header_reserve(base, ann)
    return fam, th, spec


def selftest() -> int:
    import design_space_hx as ds
    from dataclasses import replace
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    # N1 - the two identities, on numbers a person can check by hand.
    w = wrap_core(0.18, 2.0 * math.pi * 0.118, 0.14)
    chk(f"N1 a 180 mm sheet on a 118 mm base circle from a 140 mm bore "
        f"reaches r_o = {1e3 * w.r_outer:.3f} mm, and W x H equals the "
        f"annulus area to "
        f"{abs(w.sheet_arc * w.stack_circumference / w.area - 1):.1e}",
        abs(w.r_outer - math.sqrt(0.14 ** 2 + 2 * 0.118 * 0.18)) < 1e-15
        and abs(w.sheet_arc * w.stack_circumference / w.area - 1) < 1e-12)

    # N2 - involutes are PARALLEL curves. This is the property the whole
    # module rests on, so it is measured and not quoted.
    xs = np.linspace(0.0, w.sheet_arc, 6001)
    a = flat_to_annulus(w, xs)
    b = flat_to_annulus(w, xs, 6.4e-3)
    gap = np.array([np.min(np.linalg.norm(b - q, axis=1))
                    for q in a[600:5401:600]])
    chk(f"N2 two sheets one stack period (6.4 mm) apart keep a normal "
        f"gap of 6.4 mm from bore to rim (worst deviation "
        f"{np.max(np.abs(gap / 6.4e-3 - 1)):.1e}): the stack closes with "
        "no wedge", np.max(np.abs(gap / 6.4e-3 - 1)) < 1e-5)

    # N3 - the sheet is as long as the flat core is wide.
    arc = float(np.sum(np.linalg.norm(np.diff(a, axis=0), axis=1)))
    chk(f"N3 the mapped sheet measures {1e3 * arc:.4f} mm against the "
        f"{1e3 * w.sheet_arc:.4f} mm of the flat core and ends on the "
        f"rim ({1e3 * np.linalg.norm(a[-1]):.4f} mm)",
        abs(arc / w.sheet_arc - 1) < 1e-6
        and abs(np.linalg.norm(a[-1]) / w.r_outer - 1) < 1e-12)

    # N4 - the curvature is where the closed form says it is.
    p0, p1, p2 = flat_to_annulus(w, np.array([0.0, 1e-5, 2e-5]))
    d1, d2 = (p1 - p0) / 1e-5, (p2 - 2 * p1 + p0) / 1e-10
    rho = np.linalg.norm(d1) ** 3 / abs(d1[0] * d2[1] - d1[1] * d2[0])
    chk(f"N4 the radius of curvature at the bore is {1e3 * rho:.2f} mm "
        f"by finite differences and sqrt(r_i^2 - r_b^2) = "
        f"{1e3 * w.bend_radius_min:.2f} mm in closed form",
        abs(rho / w.bend_radius_min - 1) < 1e-3)

    # --- a rated core, wrapped ------------------------------------------
    fam, th, spec = reference_case()
    ann = spec.annulus
    rec = ds.evaluate(fam, th, spec)
    info = evaluate_core(rec["core"], spec)
    wr = info["wrap"]

    # N5 - THE PARITY, measured on the mapped cell at the bore.
    par = annular_parity(rec["core"], wr)
    chk(f"N5 the mapped channel reproduces the flat one: area "
        f"{100 * par['channel_area_err']:.2e} %, wetted perimeter "
        f"{100 * par['channel_perimeter_err']:.2e} %, sheet arc "
        f"{100 * par['sheet_arc_err']:+.2e} %, sheet gap "
        f"{100 * par['sheet_gap_err']:.2e} % - the L0 areas are the "
        "annulus's areas and the physics is not asked again",
        parity_worst(par) < 5e-3)

    # N5b - and the parity BITES: the concentric-shell alternative, which
    # is what one would draw first, fails it.
    r_mid = 0.5 * (wr.r_inner + wr.r_outer)
    shift = 0.25 * info["period"]
    conc = shift / r_mid
    chk(f"N5b concentric cylindrical layers would put the hot and the "
        f"cold layers at mean radii {1e3 * 2 * shift:.2f} mm apart, a "
        f"{100 * 2 * conc:.2f} % area mismatch between the two sides "
        "- the involute has none, which is why it is the one built",
        2 * conc > parity_worst(par))

    # N6 - constraints: paired, finite, and finite where the stack does
    # NOT close.
    g = constraints(info)
    tall = replace(spec, annulus=replace(ann, r_inner=0.05))
    g_bad = constraints(evaluate_core(rec["core"], tall))
    chk(f"N6 three constraints for three names "
        f"({', '.join(CONSTRAINT_NAMES)}), all finite; with a 50 mm "
        f"bore the stack cannot close and the bend term reads "
        f"{g_bad[1]:+.2f} instead of NaN",
        len(g) == len(CONSTRAINT_NAMES) and all(map(math.isfinite, g))
        and math.isfinite(g_bad[1]) and g_bad[1] > 0.0)

    # N7 - the window is sized to its reserve, never beyond it.
    chk(f"N7 the two bore windows spend {info['header_dp_cold']:.0f} Pa "
        f"of the {info['header_dp_cold_reserved']:.0f} Pa reserved for "
        f"them (in: {info['windows']['in']['sized_by']}, out: "
        f"{info['windows']['out']['sized_by']})",
        info["header_dp_cold"]
        <= info["header_dp_cold_reserved"] * (1 + 1e-9))

    # N8 - the K factors are the manifold model's, not a second opinion.
    import report_hx as rp
    chk("N8 the window loss coefficients are the SAME textbook values "
        "the box manifold model uses",
        (K_TURN, K_CONTRACTION, K_EXPANSION)
        == (rp.K_TURN, rp.K_CONTRACTION, rp.K_EXPANSION))

    # N9 - the contract block states its own identities and they hold.
    env = envelope_block(info)
    ok_close = abs(env["n_periods"] * env["stack_period_mm"]
                   / (2 * math.pi * env["r_base_mm"]) - 1) < 1e-9
    ok_rim = abs((env["r_outer_mm"] ** 2 - env["r_inner_mm"] ** 2)
                 / (2 * env["r_base_mm"] * env["W_mm"]) - 1) < 1e-9
    chk(f"N9 the envelope block closes ({env['n_periods']} periods of "
        f"{env['stack_period_mm']:.3f} mm = 2 pi x "
        f"{env['r_base_mm']:.3f} mm) and reaches its rim "
        f"({env['r_outer_mm']:.2f} mm)", ok_close and ok_rim)

    # N10 - the ports are four, they tile the length, and they carry the
    # frame they are written in.
    ports = ports_block(info, spec)
    chk(f"N10 four ports: cold in z {ports['cold_in']['z0_mm']:.0f}-"
        f"{ports['cold_in']['z1_mm']:.0f} mm and cold out z "
        f"{ports['cold_out']['z0_mm']:.0f}-{ports['cold_out']['z1_mm']:.0f} "
        f"mm on the bore, hot faces at z {ports['hot_out']['z_mm']:.0f} "
        f"and {ports['hot_in']['z_mm']:.0f} mm, frame "
        f"{ports['frame']!r}",
        ports["cold_in"]["z1_mm"] <= ports["cold_out"]["z0_mm"]
        and abs(ports["hot_in"]["z_mm"] - env["L_total_mm"]) < 1e-9
        and ports["frame"] == "exchanger")

    # N11 - meshes: closed, positive, and measured against the closed form.
    patch = patch_mesh(info, rec["core"])
    chk(f"N11 a {patch['n']} involute patch ({patch['cells']} fin cells, "
        f"{len(patch['triangles'])} triangles) measures "
        f"{1e9 * patch['volume_mesh_m3']:.2f} mm3 against the analytic "
        f"{1e9 * patch['volume_analytic_m3']:.2f} mm3 "
        f"({100 * patch['volume_err']:+.2f} %, the fin corner the thin-"
        "wall form omits)", 0.0 < patch["volume_err"] < 0.10)

    sheets = sheets_mesh(info, fam.plate_thickness)
    v_sheet = (2 * env["n_periods"] * wr.sheet_arc * fam.plate_thickness
               * info["length_core"])
    v_shell = (math.pi * (wr.r_inner ** 2 - (wr.r_inner - 1e-3) ** 2)
               * info["length_core"]
               + math.pi * ((wr.r_outer + 1e-3) ** 2 - wr.r_outer ** 2)
               * info["length_total"])
    v_mesh = mesh_volume(sheets)
    chk(f"N12 the sheet mesh carries all {2 * env['n_periods']} parting "
        f"sheets and both shells: {len(sheets):,} triangles, volume "
        f"{100 * (v_mesh / (v_sheet + v_shell) - 1):+.3f} % against the "
        "closed form (the facets of a polygonal circle)",
        abs(v_mesh / (v_sheet + v_shell) - 1) < 5e-3)

    try:
        patch_mesh(info, rec["core"], n=(10, 20, 10))
        refused = False
    except AnnularError:
        refused = True
    chk("N13 a (10, 20, 10) patch is refused by the cell ceiling, so the "
        "refusal comes from a rule", refused)

    # N14 - a non-plate-fin core is refused by name.
    coil = ds.LouveredFinTube("dry", n_circuits=26)
    rec_c = ds.evaluate(coil, ds.reference_theta("louvered_fin_tube"),
                        ds.radiator_spec())
    try:
        evaluate_core(rec_c["core"], spec)
        typed = False
    except ContractError:
        typed = True
    chk("N14 wrapping a fin-and-tube coil is a typed refusal: the wrap "
        "bends a stack of flat layers and a tube bank is not one", typed)

    # N15 - the figures are self-contained SVG fragments.
    figs = fig_cross_section(info) + fig_meridional(info)
    chk("N15 both figures are plain SVG fragments with no external "
        "reference of any kind",
        "http" not in figs and "src=" not in figs
        and figs.count("<polyline") >= 20)

    # N16 - determinism.
    chk("N16 two builds of the same mesh are the same bytes",
        np.array_equal(patch["triangles"],
                       patch_mesh(info, rec["core"])["triangles"]))

    ok = sum(1 for _, c in checks if c)
    for name, good in checks:
        print(f"  [{'OK ' if good else 'FAIL'}] {name}")
    print(f"\nannular_hx: {ok}/{len(checks)} checks pass")
    return 0 if ok == len(checks) else 1


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(selftest())
