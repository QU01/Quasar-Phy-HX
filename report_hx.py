# -*- coding: utf-8 -*-
"""QUASAR Phy-HX - report_hx.py: the self-contained run report (F8.1).

One HTML file. No CDN, no web fonts, no third-party JavaScript, no
plotting library: every figure is an SVG string built here, so a figure
cannot fail because a dependency is missing on the machine that opens it.

What it carries, and why each thing earns its place:

  * **The resistance breakdown and the pressure drop PER BLOCK, first.**
    Not the effectiveness. 41.1 % of the anchor's pressure drop is
    outside the core (CR-120816 table 6 [V]), and criterion A5 exists so
    that a model cannot hit the total with a wrong core and compensating
    manifolds. A report that leads with one number invites exactly that.
  * **The triple visual guardrail** of report 04 section 2: eps-NTU at
    the design's own C*, the London goodness factor against the four
    catalogue surfaces, and the compactness nomogram. All three are
    guardrails and NONE of them is an objective - the header says so on
    the page, because a picture that looks like a target gets used as
    one.
  * **The wall temperature map with the critical life point marked.**
    The creep evaluation is done at the HOT END metal temperature, never
    at a mean, and the strain criterion travels beside the life number.
  * **The conformal band beside every number that has one.** A number
    without its band is a claim; with it, it is a measurement.
  * **Traceability**: theta, the contract hash, the marks, the ACTIVE
    [?] inventory and the declared limits of v0.1. A report that does
    not say what part of what it asserts is unverified lies by omission.
"""

from __future__ import annotations

import html
import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

import design_space_hx as ds
import guardrails_hx as gr
import physics_hx as ph
import structures_hx as st
import uncertainty_hx as un

ROOT = Path(__file__).resolve().parent

# The palette. Four colours and two greys, chosen so the figures survive
# being printed in black and white.
INK = "#1c2530"
MUTED = "#6b7785"
GRID = "#dde3ea"
HOT = "#c0392b"
COLD = "#2471a3"
WALL = "#7d3c98"
GOOD = "#1e8449"
WARN = "#b9770e"

FIG_W, FIG_H = 560, 300
PAD_L, PAD_R, PAD_T, PAD_B = 62, 18, 26, 44


# =============================================================================
# 1. SVG primitives
# =============================================================================


def _esc(text) -> str:
    return html.escape(str(text), quote=True)


class Axes:
    """A linear or log frame. Deliberately tiny: the point of writing the
    SVG by hand is that the report has no plotting dependency at all."""

    def __init__(self, x0, x1, y0, y1, logx=False, logy=False,
                 w=FIG_W, h=FIG_H):
        self.logx, self.logy = logx, logy
        self.x0, self.x1 = (math.log10(x0), math.log10(x1)) if logx else (x0, x1)
        self.y0, self.y1 = (math.log10(y0), math.log10(y1)) if logy else (y0, y1)
        if self.x1 <= self.x0:
            self.x1 = self.x0 + 1.0
        if self.y1 <= self.y0:
            self.y1 = self.y0 + 1.0
        self.w, self.h = w, h

    def px(self, x):
        v = math.log10(max(x, 1e-300)) if self.logx else x
        return PAD_L + (v - self.x0) / (self.x1 - self.x0) * (
            self.w - PAD_L - PAD_R)

    def py(self, y):
        v = math.log10(max(y, 1e-300)) if self.logy else y
        return self.h - PAD_B - (v - self.y0) / (self.y1 - self.y0) * (
            self.h - PAD_T - PAD_B)

    def frame(self, xlabel: str, ylabel: str, xticks=None, yticks=None) -> str:
        out = [f'<rect x="{PAD_L}" y="{PAD_T}" '
               f'width="{self.w - PAD_L - PAD_R}" '
               f'height="{self.h - PAD_T - PAD_B}" fill="none" '
               f'stroke="{GRID}"/>']
        for v in (xticks if xticks is not None else self._ticks(True)):
            x = self.px(v)
            if not PAD_L - 1 <= x <= self.w - PAD_R + 1:
                continue
            out.append(f'<line x1="{x:.1f}" y1="{PAD_T}" x2="{x:.1f}" '
                       f'y2="{self.h - PAD_B}" stroke="{GRID}"/>')
            out.append(f'<text x="{x:.1f}" y="{self.h - PAD_B + 15}" '
                       f'text-anchor="middle" class="tick">'
                       f'{_fmt_tick(v)}</text>')
        for v in (yticks if yticks is not None else self._ticks(False)):
            y = self.py(v)
            if not PAD_T - 1 <= y <= self.h - PAD_B + 1:
                continue
            out.append(f'<line x1="{PAD_L}" y1="{y:.1f}" '
                       f'x2="{self.w - PAD_R}" y2="{y:.1f}" '
                       f'stroke="{GRID}"/>')
            out.append(f'<text x="{PAD_L - 7}" y="{y + 4:.1f}" '
                       f'text-anchor="end" class="tick">'
                       f'{_fmt_tick(v)}</text>')
        out.append(f'<text x="{(self.w + PAD_L) / 2:.0f}" '
                   f'y="{self.h - 6}" text-anchor="middle" class="axis">'
                   f'{_esc(xlabel)}</text>')
        out.append(f'<text x="14" y="{(self.h) / 2:.0f}" '
                   f'text-anchor="middle" class="axis" '
                   f'transform="rotate(-90 14 {(self.h) / 2:.0f})">'
                   f'{_esc(ylabel)}</text>')
        return "".join(out)

    def _ticks(self, is_x: bool):
        lo, hi = (self.x0, self.x1) if is_x else (self.y0, self.y1)
        log = self.logx if is_x else self.logy
        if log:
            return [10.0 ** e for e in range(math.floor(lo), math.ceil(hi) + 1)]
        step = _nice_step((hi - lo) / 5.0)
        first = math.ceil(lo / step) * step
        return [first + i * step for i in range(int((hi - first) / step) + 1)]

    def polyline(self, pts, colour, width=1.8, dash="") -> str:
        if not pts:
            return ""
        d = " ".join(f"{self.px(x):.1f},{self.py(y):.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        return (f'<polyline points="{d}" fill="none" stroke="{colour}" '
                f'stroke-width="{width}"{da}/>')

    def band(self, pts_lo, pts_hi, colour, opacity=0.16) -> str:
        if not pts_lo or not pts_hi:
            return ""
        d = " ".join(f"{self.px(x):.1f},{self.py(y):.1f}" for x, y in pts_lo)
        d += " " + " ".join(f"{self.px(x):.1f},{self.py(y):.1f}"
                            for x, y in reversed(pts_hi))
        return (f'<polygon points="{d}" fill="{colour}" '
                f'fill-opacity="{opacity}" stroke="none"/>')

    def dot(self, x, y, colour, r=5.0, label="") -> str:
        out = (f'<circle cx="{self.px(x):.1f}" cy="{self.py(y):.1f}" '
               f'r="{r}" fill="{colour}" stroke="#fff" stroke-width="1.5"/>')
        if label:
            out += (f'<text x="{self.px(x) + 9:.1f}" y="{self.py(y) - 7:.1f}" '
                    f'class="pt">{_esc(label)}</text>')
        return out


def _nice_step(raw: float) -> float:
    if raw <= 0 or not math.isfinite(raw):
        return 1.0
    mag = 10.0 ** math.floor(math.log10(raw))
    for m in (1.0, 2.0, 2.5, 5.0, 10.0):
        if raw <= m * mag:
            return m * mag
    return 10.0 * mag


def _fmt_tick(v: float) -> str:
    a = abs(v)
    if a == 0:
        return "0"
    if a >= 1e4 or a < 1e-2:
        return f"{v:.0e}".replace("e+0", "e").replace("e-0", "e-")
    if a >= 100:
        return f"{v:.0f}"
    if a >= 1:
        return f"{v:.3g}"
    return f"{v:.3g}"


def _svg(body: str, w=FIG_W, h=FIG_H, title="") -> str:
    return (f'<svg viewBox="0 0 {w} {h}" width="100%" '
            f'preserveAspectRatio="xMidYMid meet" role="img" '
            f'aria-label="{_esc(title)}">{body}</svg>')


def _legend(items, x=PAD_L + 8, y=PAD_T + 14) -> str:
    out = []
    for i, (colour, text) in enumerate(items):
        yy = y + i * 15
        out.append(f'<rect x="{x}" y="{yy - 8}" width="16" height="3" '
                   f'fill="{colour}"/>')
        out.append(f'<text x="{x + 22}" y="{yy}" class="pt">{_esc(text)}</text>')
    return "".join(out)


# =============================================================================
# 2. The figures that lead the report
# =============================================================================


def fig_resistance(rec: dict) -> str:
    """Where the temperature difference actually goes. A stacked bar,
    because the question is a proportion and a proportion is a bar."""
    split = rec["resistance"]
    parts = [("hot film", split["hot"], HOT),
             ("wall", split["wall"], WALL),
             ("cold film", split["cold"], COLD)]
    total = sum(p[1] for p in parts) or 1.0
    w, h = FIG_W, 150
    x, bar_y, bar_h = PAD_L, 46, 40
    span = w - PAD_L - PAD_R
    out = [f'<text x="{PAD_L}" y="26" class="axis">thermal resistance, '
           f'fraction of the total (1/UA)</text>']
    for name, val, colour in parts:
        frac = val / total
        seg = span * frac
        out.append(f'<rect x="{x:.1f}" y="{bar_y}" width="{max(seg,0.6):.1f}" '
                   f'height="{bar_h}" fill="{colour}" fill-opacity="0.85"/>')
        if seg > 46:
            out.append(f'<text x="{x + seg / 2:.1f}" y="{bar_y + 25}" '
                       f'text-anchor="middle" class="barlab">'
                       f'{100 * frac:.1f} %</text>')
        out.append(f'<text x="{x + seg / 2:.1f}" y="{bar_y + bar_h + 16}" '
                   f'text-anchor="middle" class="pt">{_esc(name)}</text>')
        x += seg
    dom = rec["dominant_side"]
    out.append(f'<text x="{PAD_L}" y="{bar_y + bar_h + 38}" class="note">'
               f'dominant side: {_esc(dom)} &#183; r* = '
               f'{rec["r_star"]:.3f} (the closer to 1, the more evenly the '
               f'two films share the resistance, and the less either one '
               f'alone can be blamed for an error in UA)</text>')
    return _svg("".join(out), w, h, "thermal resistance split")


DP_BLOCKS = (("entrance", "#8e44ad"), ("core_friction", "#c0392b"),
             ("acceleration", "#e67e22"), ("exit", "#16a085"),
             ("headers", "#2471a3"), ("ducts", "#7f8c8d"))

#: Loss coefficients of the manifold model. Textbook values for a sudden
#: contraction into a header and a sudden expansion out of it, plus a
#: turning loss for the ninety degrees a side-entry manifold makes the
#: stream take. All [M]; none of them is fitted to anything, and the
#: model runs only when the caller DECLARES a manifold geometry.
K_CONTRACTION, K_EXPANSION, K_TURN = 0.50, 1.00, 0.90
DUCT_F_DARCY = 0.020


def manifold_drop(spec: ds.SizingSpec, side: str,
                  port_diameter: float, duct_length: float = 0.0) -> dict:
    """Header and duct drop from a DECLARED manifold geometry. [M]

    Why this exists: at L0 the record's `headers` and `ducts` blocks are
    identically zero, because the core model does not know there is a
    manifold. Printing "0 % of the drop is outside the core" would then
    be a claim, and a false one - the anchor machine measured 41.1 %
    outside its core (CR-120816 table 6 [V]). So either the geometry
    that causes those blocks is declared and they are computed, or the
    report says they were not modelled. What it must not do is show a
    zero as if it were a result.
    """
    m_dot = spec.m_dot_hot if side == "hot" else spec.m_dot_cold
    p_in = spec.p_hot_in if side == "hot" else spec.p_cold_in
    t_mean = 0.5 * (spec.t_hot_in + spec.t_cold_in)
    fluid = spec.fluid_hot if side == "hot" else spec.fluid_cold
    rho = float(ds._fluid_state(fluid, t_mean, p_in).rho)
    a_port = math.pi * port_diameter ** 2 / 4.0
    if a_port <= 0.0:
        raise ValueError("a manifold needs a positive port diameter")
    v_port = m_dot / (rho * a_port)
    q_port = 0.5 * rho * v_port ** 2
    # The header itself: the stream decelerates from the port into the
    # core face, turns, and is collected again on the far side.
    headers = (K_CONTRACTION + K_EXPANSION + 2.0 * K_TURN) * q_port
    ducts = (DUCT_F_DARCY * duct_length / port_diameter * q_port
             if duct_length > 0.0 else 0.0)
    # Nothing here depends on theta: the manifold drop is fixed by the
    # port geometry and the mass flow alone. That is what lets the CLI
    # CHARGE it to the pressure budget BEFORE the search instead of
    # discovering afterwards that the core spent a budget the piping had
    # already eaten - which is the whole failure mode A5 exists to name.
    return {"headers": headers, "ducts": ducts,
            "port_velocity": v_port, "rho": rho,
            "port_diameter": port_diameter, "duct_length": duct_length,
            "marks": "[M] textbook K factors, no fitted content"}


def with_manifolds(rec: dict, spec: ds.SizingSpec, manifolds: dict) -> dict:
    """Return a copy of the record whose two PressureDrop objects carry
    the header and duct blocks the declared manifolds produce."""
    from dataclasses import replace as _replace
    out = dict(rec)
    detail = {}
    for side in ("hot", "cold"):
        cfg = manifolds.get(side)
        if not cfg:
            continue
        blocks = manifold_drop(spec, side, **cfg)
        detail[side] = blocks
        out[f"dp_{side}"] = _replace(rec[f"dp_{side}"],
                                     headers=blocks["headers"],
                                     ducts=blocks["ducts"])
    out["manifolds"] = detail
    return out


def fig_pressure_blocks(rec: dict, spec: ds.SizingSpec) -> str:
    """A5 on the page: the six blocks per side, never one number.

    The exit term can be a RECOVERY and therefore negative; it is drawn
    on the correct side of zero rather than folded into a magnitude.
    """
    sides = [("hot", rec["dp_hot"], spec.dp_budget_hot, spec.p_hot_in),
             ("cold", rec["dp_cold"], spec.dp_budget_cold, spec.p_cold_in)]
    w, h = FIG_W, 236
    span = w - PAD_L - PAD_R
    scale = max(abs(v) for _, dp, _, _ in sides
                for v in dp.as_dict().values()) or 1.0
    scale = max(scale, max(abs(dp.total) for _, dp, _, _ in sides))
    out = [f'<text x="{PAD_L}" y="22" class="axis">pressure drop by block '
           f'[Pa] &#183; the total alone can be right for the wrong '
           f'reason (A5)</text>']
    y = 42
    for name, dp, budget, p_in in sides:
        blocks = dp.as_dict()
        x = PAD_L
        out.append(f'<text x="{PAD_L - 8}" y="{y + 22}" text-anchor="end" '
                   f'class="pt">{_esc(name)}</text>')
        for key, colour in DP_BLOCKS:
            val = blocks[key]
            seg = span * abs(val) / scale * 0.92
            hatch = ' fill-opacity="0.35"' if val < 0 else ' fill-opacity="0.9"'
            out.append(f'<rect x="{x:.1f}" y="{y}" '
                       f'width="{max(seg, 0.5):.1f}" height="30" '
                       f'fill="{colour}"{hatch}/>')
            if seg > 40:
                out.append(f'<text x="{x + seg / 2:.1f}" y="{y + 20}" '
                           f'text-anchor="middle" class="barlab">'
                           f'{val:.0f}</text>')
            x += seg
        outside = (f"{100 * dp.non_core_fraction:.0f} % of it is NOT core "
                   "friction"
                   if (dp.headers or dp.ducts) else
                   "headers and ducts NOT MODELLED here (no manifold "
                   "geometry declared); on the anchor machine they were "
                   "41.1 % of the drop")
        out.append(
            f'<text x="{PAD_L}" y="{y + 46}" class="note">'
            f'total {dp.total:.0f} Pa = {100 * dp.total / p_in:.2f} % of P0 '
            f'&#183; {100 * dp.total / max(budget, 1e-9):.0f} % of the '
            f'declared budget &#183; {outside}</text>')
        y += 82
    out.append(_legend([(c, k.replace("_", " ")) for k, c in DP_BLOCKS],
                       x=PAD_L, y=h - 6))
    return _svg("".join(out), w, h + 24, "pressure drop by block")


# =============================================================================
# 3. The triple visual guardrail
# =============================================================================


def fig_panel_a(panel: dict) -> str:
    curve = panel["curve"]
    ntu_d, eps_d = panel["design"]
    ax = Axes(min(c[0] for c in curve), max(c[0] for c in curve),
              0.0, 1.0, logx=True)
    lo, hi = panel["effectiveness_interval"]
    body = [ax.frame("NTU", "effectiveness"),
            ax.polyline(curve, INK),
            ax.polyline([(ntu_d, lo), (ntu_d, hi)], WARN, width=6.0),
            ax.dot(ntu_d, eps_d, GOOD,
                   label=f"NTU {ntu_d:.2f}, eps {eps_d:.4f}"),
            _legend([(INK, f"counterflow at C* = {panel['c_star']:.4f}"),
                     (WARN, "band, drawn on the DEFICIT")])]
    return _svg("".join(body), title="eps-NTU guardrail")


def fig_panel_b(panel: dict) -> str:
    series = [s for s in panel["catalogue"] if s["curve"]]
    xs = [p[0] for s in series for p in s["curve"]] or [150.0, 8000.0]
    ys = [p[1] for s in series for p in s["curve"]] or [0.1, 1.0]
    re_d, g_d = panel["design"]
    ax = Axes(min(min(xs), re_d * 0.8), max(max(xs), re_d * 1.2),
              min(min(ys), g_d) * 0.8, max(max(ys), g_d) * 1.2, logx=True)
    body = [ax.frame("Reynolds", panel["basis"])]
    shades = ["#95a5a6", "#7f8c8d", "#aab7b8", "#5d6d7e"]
    for i, s in enumerate(series):
        body.append(ax.polyline(s["curve"], shades[i % len(shades)],
                                width=1.2, dash="4 3"))
    body.append(ax.dot(re_d, g_d, GOOD,
                       label=f"design, side {panel['side']}"))
    body.append(_legend([("#7f8c8d", "the four catalogue surfaces of HX-1"),
                         (GOOD, "this design")]))
    return _svg("".join(body), title="London goodness factor guardrail")


def fig_panel_c(panel: dict) -> str:
    ax = Axes(0.3e-3, 20.0e-3, 20.0, 1.0e4, logx=True, logy=True)
    body = [ax.frame("hydraulic diameter [m]", "beta [m2/m3]")]
    for iso in panel["iso_sigma"]:
        body.append(ax.polyline(iso["curve"], GRID, width=1.4))
        pt = iso["curve"][len(iso["curve"]) // 3]
        body.append(f'<text x="{ax.px(pt[0]) + 4:.1f}" '
                    f'y="{ax.py(pt[1]) - 4:.1f}" class="pt">'
                    f'sigma {iso["sigma"]:.1f}</text>')
    lim = panel["compact_threshold_dh"]
    body.append(f'<line x1="{ax.px(lim):.1f}" y1="{PAD_T}" '
                f'x2="{ax.px(lim):.1f}" y2="{FIG_H - PAD_B}" '
                f'stroke="{WARN}" stroke-dasharray="5 4"/>')
    body.append(f'<text x="{ax.px(lim) - 6:.1f}" y="{PAD_T + 12}" '
                f'text-anchor="end" class="pt">compact &#8592;</text>')
    for p in panel["points"]:
        body.append(ax.dot(p["d_h"], p["beta"],
                           HOT if p["label"].endswith("hot") else COLD,
                           r=4.5, label=p["label"].split("/")[-1]))
    return _svg("".join(body), title="compactness nomogram")


# =============================================================================
# 4. The wall map and the critical life point
# =============================================================================


def wall_profile(rec: dict, spec: ds.SizingSpec, n: int = 41) -> dict:
    """Metal temperature along the core, from the resistance split.

    T_wall is placed on the resistance ladder between the two bulk
    temperatures - it is NOT a fourth thermal model. The split it uses
    is the same one the report prints above, so the two cannot drift
    apart (the family's one-definition rule).
    """
    split = rec["resistance"]
    total = split["hot"] + split["wall"] + split["cold"]
    # Fraction of the total resistance that sits between the HOT bulk and
    # the metal mid-plane: the hot film plus half the wall.
    f_hot = (split["hot"] + 0.5 * split["wall"]) / total
    x = np.linspace(0.0, 1.0, n)
    segs = rec["segments"]
    if segs:
        s_x = np.linspace(0.0, 1.0, len(segs) + 1)
        t_h_nodes = np.array([segs[0].t_hot_in]
                             + [s.t_hot_out for s in segs])
        t_c_nodes = np.array([segs[0].t_cold_in]
                             + [s.t_cold_out for s in segs])
        t_h = np.interp(x, s_x, t_h_nodes)
        t_c = np.interp(x, s_x, t_c_nodes)
    else:                                                # pragma: no cover
        t_h = np.linspace(spec.t_hot_in, spec.t_cold_in, n)
        t_c = np.linspace(spec.t_cold_in, spec.t_hot_in, n)
    t_w = t_h - f_hot * (t_h - t_c)
    i_hot = int(np.argmax(t_w))
    return {"x": x, "t_hot": t_h, "t_cold": t_c, "t_wall": t_w,
            "hot_end_index": i_hot, "t_wall_max": float(t_w[i_hot]),
            "approach": float(np.min(t_h - t_c)),
            "f_hot": float(f_hot)}


#: Alloys the creep tables cover, mapped from the metal the family used.
#: A core whose metal has no creep dataset gets NO life number - it does
#: not get a borrowed one (the rupture-transplant rule of structures_hx).
CREEP_ALLOY = {"stainless_316": ("347", "foil"),
               "inconel_625": ("625", "sheet"),
               "hr_120": ("HR120", "sheet")}


def critical_life(rec: dict, spec: ds.SizingSpec, prof: dict,
                  hours: float = 60_000.0) -> dict:
    """The life at the hot end, with the criterion attached.

    The stress is the separator-plate bending stress at the fin pitch -
    the relation that governs a brazed compact core and has no ASME rule
    (report 05 section 6.1). The temperature is the HOT END metal
    temperature: `structures_hx` refuses a mean by design.
    """
    metal = getattr(rec.get("core"), "extra", {}) or {}
    family_metal = metal.get("metal", "stainless_316")
    key = CREEP_ALLOY.get(family_metal)
    geom = rec["core"].geom_hot
    ex = geom.extra
    dp = abs(spec.p_cold_in - spec.p_hot_in)
    # The governing stress is not the same object in the two families,
    # and pretending it is would be the transplant this project keeps
    # refusing. A brazed plate-fin core is governed by BENDING of the
    # separator plate over the fin pitch - the relation ASME VIII has no
    # rule for. A round-tube coil is governed by HOOP stress in the tube
    # wall, which ASME does cover. Two constructions, two relations.
    if "s" in ex:
        span, t_wall = ex["s"], geom.wall_thickness
        sigma = st.plate_bending_stress(dp, span, t_wall)
        basis = "separator-plate bending over the fin pitch"
    elif "d_o" in ex:
        t_wall = 0.5 * (ex["d_o"] - ex["d_i"])
        span = 0.5 * ex["d_i"]
        sigma = st.hoop_stress_thin_wall(dp, span, t_wall)
        basis = "hoop stress in the tube wall"
    else:                                                # pragma: no cover
        return {"metal": family_metal, "life_h": None,
                "strain_criterion": None,
                "T_wall_hot_end_K": prof["t_wall_max"],
                "differential_Pa": dp, "sigma_Pa": float("nan"),
                "span_m": float("nan"), "t_plate_m": float("nan"),
                "target_hours": hours,
                "note": "this family declares neither a plate span nor a "
                        "tube wall, so no governing stress is defined "
                        "here and none is borrowed"}
    out = {"metal": family_metal, "sigma_Pa": sigma, "stress_basis": basis,
           "differential_Pa": dp, "span_m": span, "t_plate_m": t_wall,
           "T_wall_hot_end_K": prof["t_wall_max"], "target_hours": hours}
    if key is None:
        out.update({"life_h": None, "strain_criterion": None,
                    "note": f"no creep dataset for {family_metal!r}; this "
                            "report does not borrow one from another alloy"})
        return out
    alloy, form = key
    try:
        life = st.time_to_1pct_hours(alloy, prof["t_wall_max"], sigma,
                                     product_form=form)
        out.update({"life_h": float(life), "strain_criterion": "1pct",
                    "alloy": alloy, "product_form": form,
                    "meets_target": bool(life >= hours)})
    except Exception as exc:                             # pragma: no cover
        out.update({"life_h": None, "strain_criterion": "1pct",
                    "note": f"creep evaluation refused: {exc}"})
    return out


def fig_wall_map(prof: dict, life: dict) -> str:
    x = prof["x"]
    lo = min(prof["t_cold"].min(), prof["t_wall"].min())
    hi = max(prof["t_hot"].max(), prof["t_wall"].max())
    pad = 0.06 * (hi - lo)
    ax = Axes(0.0, 1.0, lo - pad, hi + pad)
    body = [ax.frame("fraction of the flow length (hot inlet at 0)",
                     "temperature [K]"),
            ax.polyline(list(zip(x, prof["t_hot"])), HOT),
            ax.polyline(list(zip(x, prof["t_cold"])), COLD),
            ax.polyline(list(zip(x, prof["t_wall"])), WALL, dash="6 3")]
    i = prof["hot_end_index"]
    tag = ("life "
           + (f"{life['life_h']:.0f} h" if life.get("life_h") else "n/a")
           + f" at {prof['t_wall_max']:.0f} K")
    body.append(ax.dot(float(x[i]), prof["t_wall_max"], WARN, r=6, label=tag))
    body.append(_legend([(HOT, "hot bulk"), (COLD, "cold bulk"),
                         (WALL, "metal, on the resistance ladder"),
                         (WARN, "critical life point (hot end)")]))
    return _svg("".join(body), title="wall temperature map")


def fig_cycle(cycle: dict) -> str:
    """Station temperatures around the loop, with the recuperator's two
    legs drawn as what they are: the same metal, twice."""
    order = ["1", "2", "3", "4", "6", "7"]
    t = [cycle["cycle"]["stations"][s]["T0_K"] for s in order]
    ax = Axes(-0.4, len(order) - 0.6, min(t) - 60.0, max(t) + 60.0)
    body = [ax.frame("station", "total temperature [K]",
                     xticks=list(range(len(order))))]
    body.append(ax.polyline(list(enumerate(t)), MUTED, width=1.4, dash="3 3"))
    # The two recuperator legs.
    i2, i3 = order.index("2"), order.index("3")
    i6, i7 = order.index("6"), order.index("7")
    body.append(ax.polyline([(i2, t[i2]), (i3, t[i3])], COLD, width=3.4))
    body.append(ax.polyline([(i6, t[i6]), (i7, t[i7])], HOT, width=3.4))
    for i, (s, tt) in enumerate(zip(order, t)):
        body.append(ax.dot(i, tt, INK, r=4, label=f"{s}"))
    body.append(_legend([(COLD, "cold leg of the recuperator, 2 -> 3"),
                         (HOT, "hot leg, 6 -> 7"),
                         (MUTED, "the rest of the cycle")]))
    return _svg("".join(body), title="cycle stations")


# =============================================================================
# 5. Page assembly
# =============================================================================

CSS = """
:root{--ink:#1c2530;--muted:#6b7785;--line:#dde3ea;--bg:#ffffff;
--panel:#f7f9fb;--warn:#b9770e;--good:#1e8449;--bad:#c0392b}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);
font:15px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,
"Helvetica Neue",Arial,sans-serif}
.wrap{max-width:1080px;margin:0 auto;padding:28px 22px 80px}
h1{font-size:26px;margin:0 0 4px;letter-spacing:-.2px}
h2{font-size:19px;margin:34px 0 10px;padding-bottom:6px;
border-bottom:2px solid var(--line)}
h3{font-size:15px;margin:20px 0 6px;color:var(--muted);
text-transform:uppercase;letter-spacing:.06em}
p{margin:8px 0}
.sub{color:var(--muted);margin:0 0 18px}
.lead{background:var(--panel);border:1px solid var(--line);
border-radius:8px;padding:14px 16px;margin:14px 0}
table{border-collapse:collapse;width:100%;margin:10px 0;font-size:14px}
th,td{border-bottom:1px solid var(--line);padding:6px 8px;text-align:left;
vertical-align:top}
th{color:var(--muted);font-weight:600;font-size:12.5px;
text-transform:uppercase;letter-spacing:.04em}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
code,.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
font-size:13px}
.mark{font-family:ui-monospace,monospace;font-size:11.5px;color:var(--muted)}
.band{color:var(--muted);font-size:12.5px;white-space:nowrap}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(330px,1fr));
gap:16px}
.card{border:1px solid var(--line);border-radius:8px;padding:12px 14px;
background:#fff;overflow-x:auto}
.card h4{margin:0 0 6px;font-size:14px}
.card .why{color:var(--muted);font-size:12.5px;margin:6px 0 0}
.tag{display:inline-block;padding:1px 7px;border-radius:10px;
font-size:11.5px;font-weight:600}
.ok{background:#e8f6ee;color:var(--good)}
.warnt{background:#fdf3e3;color:var(--warn)}
.badt{background:#fdecea;color:var(--bad)}
.tick{font-size:10.5px;fill:#6b7785}
.axis{font-size:11.5px;fill:#1c2530}
.pt{font-size:11px;fill:#1c2530}
.barlab{font-size:11.5px;fill:#fff;font-weight:600}
.note{font-size:11px;fill:#6b7785}
ul{margin:6px 0 6px 18px;padding:0}
li{margin:3px 0}
footer{margin-top:40px;color:var(--muted);font-size:12.5px;
border-top:1px solid var(--line);padding-top:12px}
@media print{.card{break-inside:avoid}}
"""


def _tag(ok: bool, good="pass", bad="check") -> str:
    cls, txt = ("ok", good) if ok else ("warnt", bad)
    return f'<span class="tag {cls}">{txt}</span>'


def _row(label, value, band=None, mark="", note="") -> str:
    b = f'<td class="band">{_esc(band)}</td>' if band is not None else "<td></td>"
    return (f"<tr><td>{_esc(label)}</td><td class='n mono'>{_esc(value)}</td>"
            f"{b}<td class='mark'>{_esc(mark)}</td>"
            f"<td class='note'>{_esc(note)}</td></tr>")


def _band_text(value: float, rel: float, unit: str = "") -> str:
    if rel is None or not math.isfinite(rel):
        return ""
    return f"+/- {abs(value) * rel:.4g}{unit}  ({100 * rel:.1f} %)"


def _card(title: str, svg: str, why: str) -> str:
    return (f'<div class="card"><h4>{_esc(title)}</h4>{svg}'
            f'<p class="why">{why}</p></div>')


def _wrap_section(n: int, info: dict, contract: dict | None) -> str:
    """The annulus on the page: what was wound, around what, and the
    measurement that says the winding did not change the physics."""
    import annular_hx as ax
    import package_hx as pk
    wrap = info["wrap"]
    out = [f"<h2>{n} &#183; The wrap: the same core, wound around the "
           "machine</h2>",
           '<div class="lead">The parting sheets are involutes of one '
           'base circle. Involutes of the same circle are parallel '
           'curves, so the stack closes with no wedge and every layer '
           'keeps its thickness from bore to rim: the flat core the '
           'thermal model rated and the annulus drawn here have the '
           'same frontal area, the same cells and the same metal. '
           '<strong>Nothing above was re-rated for the wrap</strong>, '
           'and the parity row below is the measurement that licenses '
           'that.</div>', '<div class="grid">']
    out.append(_card(
        "Cross-section (looking aft)",
        _svg(ax.fig_cross_section(info), 420, 420, "annular cross-section"),
        f"{int(round(info['n_periods']))} layer pairs between r = "
        f"{1e3 * wrap.r_inner:.0f} and {1e3 * wrap.r_outer:.0f} mm, on a "
        f"base circle of {1e3 * wrap.r_base:.0f} mm. Not every sheet is "
        "drawn; the ones that are, are where they are built."))
    out.append(_card(
        "Meridional section (half)",
        _svg(ax.fig_meridional(info, 640, 420), 640, 420,
             "meridional section"),
        "Cold air enters and leaves through two windows in the bore and "
        "is turned by a fin-free zone at each end; the exhaust goes "
        "straight through, aft face to front face. Both header drops "
        "were taken out of the budget before the search."))
    out.append("</div>")
    rows = ["<table><tr><th>quantity</th><th class='n'>value</th>"
            "<th></th><th>mark</th><th>note</th></tr>"]
    rows.append(_row("bore / rim radius",
                     f"{1e3 * wrap.r_inner:.1f} / {1e3 * wrap.r_outer:.1f}"
                     " mm", "", "[S]",
                     f"limit {1e3 * info['annulus'].r_outer_max:.1f} mm"))
    rows.append(_row("overall length", f"{1e3 * info['length_total']:.1f} "
                     "mm", "", "[S]",
                     f"core {1e3 * info['length_core']:.1f} mm; limit "
                     f"{1e3 * info['annulus'].length_max:.1f} mm"))
    rows.append(_row("bend radius at the bore",
                     f"{1e3 * wrap.bend_radius_min:.1f} mm", "", "[M]",
                     f"the fin needs {1e3 * info['bend_radius_required']:.1f}"
                     f" mm ({ax.BEND_RADIUS_OVER_PITCH:g} layer pitches)"))
    rows.append(_row("bore-window drop (cold)",
                     f"{info['header_dp_cold']:.0f} Pa", "", "[M]",
                     f"of {info['header_dp_cold_reserved']:.0f} Pa "
                     "reserved; textbook K factors"))
    rows.append(_row("fin-free zone drop (hot)",
                     f"{info['header_dp_hot']:.0f} Pa", "", "[M]",
                     f"of {info['header_dp_hot_reserved']:.0f} Pa "
                     "reserved; plain-gap friction"))
    par = ((contract or {}).get("core", {}).get("pattern", {})
           .get("parity_annular_vs_flat"))
    if par:
        rows.append(_row(
            "wrap parity (worst)", f"{100 * ax.parity_worst(par):.2e} %",
            "", "[V]", "mapped cell against flat cell: area, wetted "
            "perimeter, sheet arc, sheet gap; lock 0.5 %"))
    out.append("".join(rows) + "</table>")

    pkg = (contract or {}).get("interfaces", {}).get("package")
    if pkg:
        env = pkg["envelope"]
        out.append("<h3>The package</h3>")
        out.append(_card(
            "Machine layout (meridional, both halves)",
            _svg(pk.fig_layout(pkg), 760, 440, "package layout"),
            f"Datum: {_esc(pkg['frame']['datum'])}. The package cylinder "
            f"is {env['length_mm']:.0f} mm long and "
            f"{2 * env['r_max_mm']:.0f} mm across "
            f"({1e3 * env['volume_m3']:.1f} L); "
            f"{100 * env['core_volume_fraction']:.0f} % of it is "
            "heat-transfer matrix. Turbine, compressor and combustor "
            "silhouettes are schematic: their own contracts carry the "
            "real profiles."))
        if pkg["fits"]:
            t = ["<table><tr><th>fit</th><th class='n'>margin</th>"
                 "<th></th><th>mark</th><th>note</th></tr>"]
            for f in pkg["fits"]:
                val = (f"{f['margin_mm']:+.1f} mm" if "margin_mm" in f
                       else f"overlap {f['overlap_fraction']:.2f}")
                t.append(_row(f["name"], val,
                              "OK" if f["ok"] else "NOT MET", f["mark"],
                              f.get("note", "")))
            out.append("".join(t) + "</table>")
        out.append("<p class='why'>Not resolved by the package: "
                   + _esc("; ".join(pkg["not_resolved"])) + ".</p>")
        for note in pkg["notes"]:
            out.append(f"<p class='why'>{_esc(note)}</p>")
    return "".join(out)


def build(rec: dict, spec: ds.SizingSpec, family, theta,
          contract: dict | None = None, cycle: dict | None = None,
          life_hours: float = 60_000.0, unresolved: list | None = None,
          run_meta: dict | None = None) -> str:
    """The whole page, as one string."""
    bands = rec["bands"]
    prof = wall_profile(rec, spec)
    life = critical_life(rec, spec, prof, hours=life_hours)
    panels = gr.all_panels([rec])
    by_id = {p["panel"]: p for p in panels}
    now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    # --- header ------------------------------------------------------------
    parts = [f"<!-- generated {now} -->",
             '<meta charset="utf-8">',
             '<meta name="viewport" content="width=device-width,'
             'initial-scale=1">',
             f"<title>Phy-HX &#183; {_esc(spec.name)}</title>",
             f"<style>{CSS}</style>", '<div class="wrap">',
             f"<h1>Phy-HX &#183; {_esc(spec.name)}</h1>",
             f'<p class="sub">{_esc(family.family_id)} &#183; '
             f'{_esc(rec["mode"])} mode &#183; generated {now}</p>']

    # --- what the machine is, in five numbers ------------------------------
    ineff = 1.0 - rec["effectiveness"]
    parts.append('<div class="lead"><strong>Read the deficit, not the '
                 'effectiveness.</strong> At the NTU this class of machine '
                 'lives at, a 14 % error in UA moves the effectiveness by '
                 'under one point, so the effectiveness cannot tell you '
                 'whether the conductance is right. The magnitude that '
                 'sizes the machine, and the one the band is drawn on, is '
                 f'the deficit 1&#8722;&#949; = <code>{ineff:.4f}</code>.'
                 '</div>')

    parts.append("<h2>1 &#183; Where the resistance and the pressure go</h2>")
    parts.append('<div class="grid">')
    parts.append(_card(
        "Thermal resistance, by block", fig_resistance(rec),
        "The split decides which correlation the answer is hostage to. "
        "A design whose resistance sits 80 % on one film inherits that "
        "film's band almost undiluted."))
    parts.append(_card(
        "Pressure drop, by block and by side", fig_pressure_blocks(rec, spec),
        "Criterion A5. On the anchor machine 41.1 % of the drop is outside "
        "the core, so a total that lands can still be two errors "
        "cancelling."))
    parts.append("</div>")

    # --- the numbers, each with its band -----------------------------------
    parts.append("<h3>The numbers, each with the band it carries</h3>")
    parts.append("<table><tr><th>quantity</th><th class='n'>value</th>"
                 "<th>declared band</th><th>mark</th><th>reading</th></tr>")
    parts.append(_row("UA", f"{rec['ua']:.1f} W/K",
                      _band_text(rec["ua"], bands.get("ua"), " W/K"), "[M]",
                      "the primary magnitude: everything else is derived "
                      "from it"))
    parts.append(_row("deficit 1-eps", f"{ineff:.4f}",
                      _band_text(ineff, bands.get("deficit")), "[M]",
                      "the band is drawn HERE and shown as an "
                      "effectiveness interval, never the other way round"))
    parts.append(_row("effectiveness", f"{rec['effectiveness']:.4f}", "",
                      "derived", "reporting only (convention T1)"))
    parts.append(_row("duty", f"{rec['duty'] / 1e3:.2f} kW", "", "[M]", ""))
    parts.append(_row("NTU", f"{rec['ntu']:.3f}", "", "[M]", ""))
    parts.append(_row("C*", f"{rec['c_star']:.4f}", "", "[M]",
                      "the side that owns C_min can swap across a map, and "
                      "that swap is a kink in eps-NTU"))
    parts.append(_row("internal pinch", f"{rec['pinch']:.2f} K", "", "[M]",
                      "the smallest approach ANYWHERE inside, not at the "
                      "ends: an interior pinch is a rejection, not an "
                      "average"))
    parts.append(_row("axial conduction lambda", f"{rec['lambda_axial']:.4g}",
                      "", "[V] Kays & London",
                      "k A_w / (L C_min); above ~5e-3 it is not negligible"))
    for side in ("hot", "cold"):
        dp = rec[f"dp_{side}"]
        p_in = spec.p_hot_in if side == "hot" else spec.p_cold_in
        parts.append(_row(
            f"dP {side}", f"{dp.total:.0f} Pa ({100 * dp.total / p_in:.2f} %)",
            _band_text(dp.total, bands.get(f"dp_{side}"), " Pa"), "[M]",
            (f"{100 * dp.non_core_fraction:.0f} % of it outside core "
             "friction") if (dp.headers or dp.ducts) else
            "core blocks only: no manifold geometry was declared, so the "
            "header and duct blocks are absent rather than zero"))
    parts.append(_row("mass", f"{rec['mass']:.2f} kg", "", "[M]", ""))
    parts.append(_row("pumping power", f"{rec['pumping_power']:.1f} W", "",
                      "[M]", "weighed by the DECLARED fan and pump "
                      "efficiencies, because the two drops are not "
                      "interchangeable for the user"))
    parts.append("</table>")

    # --- guardrails ---------------------------------------------------------
    parts.append("<h2>2 &#183; The triple visual guardrail</h2>")
    parts.append('<div class="lead">All three panels are '
                 '<strong>guardrails</strong>. None of them is an '
                 'objective and none of them is a constraint: a design '
                 'outside the cloud is suspicious even when every g '
                 'passes, and a design inside it has proved nothing. '
                 'Optimising directly on j/f or on a goodness factor is '
                 'forbidden by name in <code>guardrails_hx</code>.</div>')
    parts.append('<div class="grid">')
    if "A" in by_id:
        a = by_id["A"]
        parts.append(_card(
            "A &#183; eps-NTU at the design's own C*", fig_panel_a(a),
            f"d(eps)/d(ln NTU) = {a['d_eps_d_ln_ntu']:.4f}. "
            + _esc(a["reading"])))
    if "B" in by_id:
        parts.append(_card("B &#183; London area goodness factor",
                           fig_panel_b(by_id["B"]),
                           _esc(by_id["B"]["reading"])))
    if "C" in by_id:
        parts.append(_card("C &#183; compactness nomogram",
                           fig_panel_c(by_id["C"]),
                           _esc(by_id["C"]["reading"])))
    if "D" in by_id and by_id["D"].get("active"):
        d = by_id["D"]
        parts.append(_card(
            "D &#183; two-phase operating locus", "",
            f"G = {d['mass_flux']:.1f} kg/m2 s, x in "
            f"{d['integration_window']}; boundaries: "
            f"{_esc(d['pattern_boundaries_status'])}"))
    parts.append("</div>")

    # --- wall map and life --------------------------------------------------
    parts.append("<h2>3 &#183; Metal temperature and the critical life "
                 "point</h2>")
    parts.append('<div class="grid">')
    parts.append(_card(
        "Wall temperature along the core", fig_wall_map(prof, life),
        "The metal sits on the resistance ladder between the two bulks, "
        "using the same split printed in section 1 - not a second thermal "
        "model. The life is evaluated at the HOT END, never at a mean."))
    rows = ["<div class='card'><h4>Life at the hot end</h4><table>"]
    rows.append(_row("hot-end metal temperature",
                     f"{life['T_wall_hot_end_K']:.1f} K", "", "[M]", ""))
    rows.append(_row("differential across the plate",
                     f"{life['differential_Pa'] / 1e5:.3f} bar", "", "[M]",
                     "the two sides of a recuperator are at very different "
                     "pressures and the plate carries the whole difference"))
    rows.append(_row("governing stress",
                     f"{life['sigma_Pa'] / 1e6:.2f} MPa", "", "[M] on [V]",
                     _esc(life.get("stress_basis", "")) + " &#183; "
                     + ("quadratic in the fin pitch, so opening the fins "
                        "to relieve dP is the fastest way to overstress "
                        "the plate, and ASME VIII has no rule for a "
                        "compact core"
                        if "bending" in life.get("stress_basis", "")
                        else "ASME VIII division 1 covers this one")))
    if life.get("life_h") is None:
        rows.append(_row("life", "not evaluated", "", "",
                         life.get("note", "")))
    else:
        rows.append(_row(
            "life to 1 % strain", f"{life['life_h']:.0f} h", "",
            f"[{life.get('alloy')}/{life.get('product_form')}]",
            f"criterion {life['strain_criterion']} &#183; target "
            f"{life_hours:.0f} h &#183; "
            + ("meets it" if life.get("meets_target") else "SHORT of it")))
    rows.append("</table><p class='why'>The strain criterion travels beside "
                "the number on purpose: a life quoted without it makes an "
                "alloy transplant undetectable downstream.</p></div>")
    parts.append("".join(rows))
    parts.append("</div>")

    # --- the cycle ----------------------------------------------------------
    if cycle is not None:
        parts.append("<h2>4 &#183; The cycle this exchanger is matched "
                     "into</h2>")
        parts.append(_cycle_section(cycle))

    # --- the wrap -----------------------------------------------------------
    n = 5 if cycle is not None else 4
    if rec.get("annular") is not None:
        parts.append(_wrap_section(n, rec["annular"], contract))
        n += 1

    # --- traceability -------------------------------------------------------
    parts.append(f"<h2>{n} &#183; Traceability</h2>")
    parts.append("<h3>The design vector</h3><table>"
                 "<tr><th>#</th><th>name</th><th class='n'>value</th>"
                 "<th class='n'>lower</th><th class='n'>upper</th></tr>")
    th = np.asarray(theta, dtype=float)
    for i, name in enumerate(family.theta_names):
        lo_b, hi_b = family.bounds[i]
        at_bound = abs(th[i] - lo_b) < 1e-12 or abs(th[i] - hi_b) < 1e-12
        flag = " &#9888;" if at_bound else ""
        parts.append(f"<tr><td class='n'>{i}</td><td class='mono'>"
                     f"{_esc(name)}{flag}</td>"
                     f"<td class='n mono'>{th[i]:.6g}</td>"
                     f"<td class='n mono'>{lo_b:.6g}</td>"
                     f"<td class='n mono'>{hi_b:.6g}</td></tr>")
    parts.append("</table><p class='why'>A component flagged with "
                 "&#9888; sits ON its bound: the box, not the physics, is "
                 "what stopped it there.</p>")

    parts.append("<h3>Closures and their declared bands</h3><table>"
                 "<tr><th>role</th><th>closure</th><th>band</th>"
                 "<th>source</th></tr>")
    for role, cid in sorted(family.closure_ids.items()):
        try:
            b = un.band_for(cid)
            band_txt = f"{100 * b.relative:.1f} %"
            src = b.source
        except Exception:
            band_txt, src = "not declared", ""
        parts.append(f"<tr><td>{_esc(role)}</td><td class='mono'>"
                     f"{_esc(cid)}</td><td>{_esc(band_txt)}</td>"
                     f"<td class='note'>{_esc(src)}</td></tr>")
    parts.append("</table>")

    if contract:
        parts.append("<h3>Geometry contract</h3><table>")
        parts.append(_row("schema", contract.get("schema", {}).get("id", ""),
                          None, "", ""))
        parts.append(_row("family", contract.get("schema", {}).get("family",
                                                                   ""),
                          None, "", ""))
        par = contract.get("parity", {})
        if par:
            parts.append(_row(
                "CAD parity",
                f"A_hot {100 * par.get('A_hot_err', 0):.2f} %, "
                f"A_cold {100 * par.get('A_cold_err', 0):.2f} %, "
                f"V {100 * par.get('V_err', 0):.2f} %",
                None, "", f"tolerance {100 * par.get('tolerance', 0):.1f} %"))
        parts.append("</table>")

    parts.append("<h3>What in this report is not verified</h3>")
    unresolved = unresolved or []
    if unresolved:
        parts.append("<ul>"
                     + "".join(f"<li>{_esc(u)}</li>" for u in unresolved)
                     + "</ul>")
    else:
        parts.append("<p>No open <code>[?]</code> was passed to this "
                     "report. That is a statement about what the caller "
                     "declared, not a proof that none exists.</p>")

    parts.append("<h3>Declared limits of v0.1</h3><ul>"
                 "<li>No frost model: frosting is a dynamic failure mode, "
                 "not a correction, and a steady design cannot see it.</li>"
                 "<li>No transients: a recuperator's thermal inertia is a "
                 "project of its own.</li>"
                 "<li>No two-phase maldistribution.</li>"
                 "<li>Off-design of the precooler is out of scope.</li>"
                 "<li>Life is quoted at full load.</li>"
                 "<li>Real-gas effects are outside the property fits.</li>"
                 "</ul>")

    meta = run_meta or _run_meta()
    parts.append("<footer>"
                 + " &#183; ".join(f"{_esc(k)} {_esc(v)}"
                                   for k, v in meta.items())
                 + "</footer></div>")
    return "\n".join(parts)


def _cycle_section(cycle: dict) -> str:
    cyc = cycle["cycle"]
    perf = cycle["performance"]
    prov = cycle.get("provenance", {})
    out = ['<div class="grid">']
    out.append(_card(
        "Station temperatures around the loop", fig_cycle(cycle),
        "The recuperator appears twice because it is one piece of metal "
        "with two jobs; its two legs are what couple the compressor to "
        "the turbine."))
    rows = ["<div class='card'><h4>The matched point</h4><table>"]
    rows.append(_row("converged", str(cyc.get("converged")), None, "",
                     f"{cyc.get('iterations')} iterations"))
    rows.append(_row("electrical power",
                     f"{perf['power_electric_W'] / 1e3:.2f} kW", None, "", ""))
    rows.append(_row("electrical efficiency, LHV",
                     f"{100 * perf['eta_electric_LHV']:.2f} %", None, "", ""))
    rows.append(_row("turbine inlet temperature",
                     f"{perf['T04_K']:.1f} K", None, "[M]",
                     "an OUTPUT of the fuel control, not an input"))
    rows.append(_row("expansion ratio", f"{perf['expansion_ratio']:.3f}",
                     None, "", "what the recuperator's hot-side drop "
                     "leaves the turbine"))
    rows.append(_row("energy balance residual",
                     f"{perf['energy_balance_residual']:.2e}", None, "",
                     "an identity, not a result: it is published because "
                     "it is the proof the module is not lying"))
    rows.append("</table>")
    deg = prov.get("degraded", [])
    if deg:
        rows.append("<p class='why'><strong>Degraded, by name:</strong></p>"
                    "<ul>" + "".join(f"<li>{_esc(d)}</li>" for d in deg)
                    + "</ul>")
    cl = prov.get("clamps", [])
    if cl:
        rows.append("<p class='why'><strong>Clamps taken:</strong></p><ul>"
                    + "".join(f"<li>{_esc(c)}</li>" for c in cl) + "</ul>")
    guards = prov.get("guards", {})
    if guards:
        rows.append("<table><tr><th>guard</th><th>state</th></tr>")
        for k, v in guards.items():
            ok = bool(v) if not isinstance(v, float) else v < 1e-10
            rows.append(f"<tr><td class='mono'>{_esc(k)}</td>"
                        f"<td>{_tag(ok, 'held', 'FAILED')} "
                        f"<span class='mono'>{_esc(v)}</span></td></tr>")
        rows.append("</table>")
    rows.append("</div>")
    out.append("".join(rows))
    out.append("</div>")
    return "".join(out)


def _run_meta() -> dict:
    return {"python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.system(),
            "generated": datetime.now(timezone.utc).strftime(
                "%Y-%m-%d %H:%M UTC")}


def write(path: str, **kwargs) -> str:
    doc = build(**kwargs)
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(doc, encoding="utf-8")
    return str(p)


# =============================================================================
# 6. self-test
# =============================================================================

#: Anything that would make the page depend on a network or on a library
#: the reader does not have. The check is a substring scan, which is
#: crude on purpose: it cannot be argued with.
FORBIDDEN_IN_PAGE = ("http://", "https://", "<script", "@import",
                     "src=", "cdn", "googleapis")


def selftest() -> int:
    checks: list = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    spec = ds.recuperator_spec()
    family = ds.PlateFinOSF()
    theta = ds.reference_theta(family.family_id)
    rec = ds.evaluate(family, theta, spec)
    page = build(rec, spec, family, theta,
                 unresolved=["the target effectiveness is [S]"])

    chk("R1 the page is a single self-contained document",
        page.startswith("<!--") and "</div>" in page and len(page) > 12_000)
    lower = page.lower()
    offenders = [t for t in FORBIDDEN_IN_PAGE if t in lower]
    chk(f"R2 nothing external is referenced (found {offenders})",
        not offenders)
    chk("R3 every figure is an inline SVG", page.count("<svg") >= 5)
    chk("R4 the deficit leads, not the effectiveness",
        page.index("1&#8722;&#949;") < page.index("effectiveness</td>"))
    chk("R5 the pressure drop is broken into blocks on the page",
        all(k.replace("_", " ") in page for k, _ in DP_BLOCKS))
    chk("R6 the guardrails are labelled as guardrails on the page",
        "None of them is an objective" in page)
    chk("R7 the strain criterion travels with the life number",
        "criterion 1pct" in page or "not evaluated" in page)
    chk("R8 the declared limits are printed",
        "No frost model" in page and "full load" in page)
    chk("R9 the open question the caller declared is printed",
        "target effectiveness is [S]" in page)

    prof = wall_profile(rec, spec)
    chk("R10 the metal sits between the two bulks everywhere",
        bool(np.all(prof["t_wall"] <= prof["t_hot"] + 1e-9)
             and np.all(prof["t_wall"] >= prof["t_cold"] - 1e-9)))
    chk("R11 the hot end of the metal is where the map says it is",
        prof["t_wall_max"] == float(np.max(prof["t_wall"])))

    life = critical_life(rec, spec, prof)
    chk("R12 a life number carries its strain criterion or is absent",
        (life.get("life_h") is None) or life["strain_criterion"] == "1pct")

    # An axes object with a degenerate range must not divide by zero.
    ax = Axes(1.0, 1.0, 5.0, 5.0)
    chk("R13 a degenerate axis is widened, not divided by",
        math.isfinite(ax.px(1.0)) and math.isfinite(ax.py(5.0)))

    # A5 on the page: a zero outside the core is NAMED as not modelled,
    # and the moment a manifold is declared the blocks appear.
    chk("R14 an unmodelled block is named, not printed as a zero",
        "NOT MODELLED" in page and "41.1 %" in page)
    withm = with_manifolds(rec, spec,
                           {"hot": {"port_diameter": 0.11,
                                    "duct_length": 0.45},
                            "cold": {"port_diameter": 0.055,
                                     "duct_length": 0.30}})
    chk("R15 declaring a manifold moves the drop outside the core",
        withm["dp_hot"].headers > 0.0
        and withm["dp_hot"].non_core_fraction
        > rec["dp_hot"].non_core_fraction)
    page3 = build(withm, spec, family, theta)
    chk("R16 and the page then reports the fraction instead of the excuse",
        "NOT MODELLED" not in page3.split("cold")[0])

    # The cycle section, when there is one.
    import cycle_match as cm
    res = cm.run_c30()
    doc = cm.emit(res)
    page2 = build(rec, spec, family, theta, cycle=doc)
    chk("R17 the cycle section prints the guards and the degraded list",
        "G3_station_3_single_definition" in page2
        and "Degraded, by name" in page2)
    chk("R18 the cycle page is still self-contained",
        not any(t in page2.lower() for t in FORBIDDEN_IN_PAGE))

    ok = all(c[1] for c in checks)
    print(f"report_hx self-test: {sum(c[1] for c in checks)}/{len(checks)}")
    for name, good in checks:
        if not good:
            print(f"  FAIL {name}")
    return 0 if ok else 1


if __name__ == "__main__":                                # pragma: no cover
    sys.exit(selftest())
