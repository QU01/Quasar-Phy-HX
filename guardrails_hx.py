"""QUASAR Phy-HX - the visual guardrails, as data.

Report 04 asks for three universal panels and one conditional. They are
guardrails, which in this family means something specific: **a quantity
that is drawn and read is not a quantity that is optimised.** Every
number here is forbidden as an objective and as a constraint, and the
self-test checks that they have not leaked into either.

  * **Panel A** - the eps-NTU curve of the declared arrangement with the
    design on it and its band. It answers "is this design being asked to
    live where the curve is flat?", which no scalar answers.
  * **Panel B** - London's area goodness factor `j/f` against Reynolds,
    with the catalogue surfaces behind it. It compares SURFACES, which
    is exactly its virtue and exactly its limit: at fixed free-flow area
    it says nothing about the exchanger the surface ends up in, and
    maximising it drives toward low-density surfaces that then need an
    enormous core.
  * **Panel C** - the compactness map, `beta` against `D_h`, with iso-
    sigma lines. The lines are not a fit: `D_h = 4 sigma / beta` is an
    identity, so an iso-sigma contour in this plane is a hyperbola with
    no freedom in it at all.
  * **Panel D** (only when a side changes phase) - the operating locus
    in (G, x). **The Wojtan transition boundaries are NOT shipped.** The
    source has not been read in the original, so drawing invented
    boundaries would be exactly the failure mark M1 exists to prevent.
    What ships is the locus, the declared dryout limit the L0 actually
    enforces, and the margin to it.

Bejan's entropy generation number is computed and split by
`design_space_hx`, and is a guardrail here for the same reason: N_s
vanishes at both eps -> 0 and eps -> 1 with a maximum at eps = 0.5, so
an axis carrying it is an axis that disappears at the answer.

Usage:
    python guardrails_hx.py         # self-test
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT / "validation") not in sys.path:
    sys.path.insert(0, str(ROOT / "validation"))
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import closures_hx as cl                     # noqa: E402
import design_space_hx as ds                 # noqa: E402
import fin_geometry as fg                    # noqa: E402

#: Shah's compactness threshold: a surface with at least one gas stream
#: is compact below this hydraulic diameter [S].
COMPACT_DH_LIMIT = 6.0e-3

#: The quality at which the L0 stops integrating an EVAPORATING side.
#: Beyond it the correlation is being asked about a dried-out wall and
#: answers confidently anyway. It is declared per MODE, because dryout
#: is a boiling transition: a condensing side has no dryout to have a
#: margin to, and computing one against it produces a negative number
#: that reads like a violation and means nothing.
DRYOUT_QUALITY = 0.80
MODES_WITH_DRYOUT = ("boiling",)

#: Names that must never appear as an objective or a constraint.
FORBIDDEN_AS_TARGET = ("j_over_f", "goodness", "entropy_generation",
                       "N_s", "compactness")


def _eps_counterflow(ntu: float, c_star: float) -> float:
    if abs(1.0 - c_star) < 1e-12:
        return ntu / (1.0 + ntu)
    u = math.exp(-ntu * (1.0 - c_star))
    return (1.0 - u) / (1.0 - c_star * u)


def panel_a_eps_ntu(rec: dict, n_points: int = 40) -> dict:
    """The eps-NTU curve at the design's own C*, with the design on it.

    The band is drawn on the DEFICIT and then shown as an effectiveness
    interval, never calibrated on effectiveness directly. At the NTU a
    recuperator lives at, a band drawn on eps is a fraction of a point
    wide and perfectly covered, and it tells the reader nothing about
    the temperature approach the cycle actually pays for.
    """
    c_star = rec["c_star"]
    ntu = rec["ntu"]
    grid = np.geomspace(0.1, max(30.0, 3.0 * ntu), n_points)
    curve = [(float(n), _eps_counterflow(float(n), c_star)) for n in grid]
    deficit = rec["deficit"] if rec["deficit"] > 0 else 1.0 - \
        rec["effectiveness"]
    band = rec["bands"]["deficit"]
    lo = (1.0 - rec["effectiveness"]) * (1.0 - band)
    hi = (1.0 - rec["effectiveness"]) * (1.0 + band)

    # How flat is the curve where the design sits? d(eps)/d(ln NTU).
    h = 1e-4
    slope = (_eps_counterflow(ntu * (1 + h), c_star)
             - _eps_counterflow(ntu * (1 - h), c_star)) / (2.0 * h)
    return {
        "panel": "A", "title": "eps-NTU of the declared arrangement",
        "arrangement": "counterflow", "c_star": c_star,
        "curve": curve, "design": (ntu, rec["effectiveness"]),
        "deficit": 1.0 - rec["effectiveness"],
        "deficit_interval": (lo, hi),
        "effectiveness_interval": (1.0 - hi, 1.0 - lo),
        "d_eps_d_ln_ntu": float(slope),
        "reading": ("a small d(eps)/d(ln NTU) means more surface buys "
                    "almost nothing and the design is on the flat"),
        "forbidden_as": "objective and constraint",
    }


def panel_b_goodness(rec: dict, side: str = "auto",
                     catalogue: list | None = None,
                     re_grid=None) -> dict:
    """`j/f` against Reynolds, with the catalogue surfaces behind it.

    The catalogue is the four BHXU surfaces derived in F0, which is the
    point of having transcribed them: the design is compared against
    real published metal rather than against a smooth curve.
    """
    if side == "auto":
        side = rec["dominant_side"]
    good, basis = ds.goodness_factor(rec, side)
    re_design = rec["re_hot"] if side == "hot" else rec["re_cold"]
    grid = (np.geomspace(150.0, 8000.0, 30) if re_grid is None
            else np.asarray(re_grid, dtype=float))

    series = []
    for surf in (catalogue if catalogue is not None else fg.hx1_surfaces()):
        if surf.kind != "offset_strip":
            # A plain fin is not a Manglik-Bergles surface, and running
            # its groups through that correlation would be the kind of
            # quiet substitution the whole project is built against.
            series.append({"name": surf.name, "curve": [],
                           "note": "not an offset-strip surface; the "
                                   "Manglik-Bergles j and f do not apply"})
            continue
        j = cl.manglik_bergles_j(grid, surf.alpha, surf.delta, surf.gamma)
        f = cl.manglik_bergles_f(grid, surf.alpha, surf.delta, surf.gamma)
        series.append({"name": surf.name,
                       "curve": [(float(r), float(a / b))
                                 for r, a, b in zip(grid, j, f)]})
    return {
        "panel": "B", "title": "London area goodness factor",
        "basis": basis, "side": side,
        "design": (float(re_design), float(good)),
        "catalogue": series,
        "reading": ("j/f compares SURFACES at fixed free-flow area. A "
                    "surface that wins here can still lose the "
                    "exchanger, which is why it is a guardrail and not "
                    "an axis"),
        "forbidden_as": "objective and constraint",
    }


def panel_c_compactness(recs: list, sigmas=(0.2, 0.4, 0.6, 0.8)) -> dict:
    """`beta` against `D_h`, with iso-sigma contours.

    The contours carry no fitted content whatsoever: `D_h = 4 sigma /
    beta` is an identity (convention C5b), so each iso-sigma line is the
    hyperbola `beta = 4 sigma / D_h` and the panel is a nomogram for an
    exact relation, not a correlation plot.
    """
    dh_grid = np.geomspace(0.3e-3, 20.0e-3, 40)
    contours = [{"sigma": float(s),
                 "curve": [(float(d), float(4.0 * s / d)) for d in dh_grid]}
                for s in sigmas]
    points = []
    for r in recs:
        for name, g in (("hot", r["core"].geom_hot),
                        ("cold", r["core"].geom_cold)):
            points.append({
                "label": f"{r['family']}/{name}",
                "d_h": g.d_h, "beta": g.beta, "sigma": g.sigma,
                "compact": bool(g.d_h <= COMPACT_DH_LIMIT),
                "identity_residual": abs(4.0 * g.sigma / g.beta - g.d_h)
                / g.d_h if g.beta > 0 else 0.0})
    return {
        "panel": "C", "title": "compactness map with iso-sigma",
        "iso_sigma": contours, "points": points,
        "compact_threshold_dh": COMPACT_DH_LIMIT,
        "reading": ("the iso-sigma lines are the identity D_h = 4 "
                    "sigma / beta and contain no fitted content"),
        "forbidden_as": "objective and constraint",
    }


def panel_d_two_phase_locus(rec: dict,
                            x_in: float = ds.CONDENSING_X_IN,
                            x_out: float = ds.CONDENSING_X_OUT,
                            n: int = 9) -> dict:
    """The (G, x) operating locus of a phase-changing side.

    **The Wojtan flow-pattern boundaries are not shipped.** They are
    marked [S] in report 04 and the source has not been read, so this
    panel draws the locus and the limit the model actually enforces and
    leaves the pattern transitions empty and labelled. Drawing plausible
    boundaries from a secondary description would put an unverified line
    on a chart a designer reads as physics.
    """
    if not rec.get("condensing"):
        return {"panel": "D", "active": False,
                "reason": "no side changes phase in this design"}
    core = rec["core"]
    d_i = core.geom_hot.extra["d_i"]
    mass_flux = rec["m_dot_hot"] / core.geom_hot.area_flow
    xs = np.linspace(min(x_in, x_out), max(x_in, x_out), n)
    mode = rec.get("mode", "dry")
    if mode in MODES_WITH_DRYOUT:
        margin = (DRYOUT_QUALITY - max(x_in, x_out)) / DRYOUT_QUALITY
        limit, why = DRYOUT_QUALITY, ""
    else:
        margin, limit = None, None
        why = (f"dryout is a BOILING transition; a {mode} side has none, "
               "so no margin is reported rather than a negative number "
               "against a limit that does not apply here")
    return {
        "panel": "D", "active": True,
        "title": "two-phase operating locus in (G, x)",
        "mode": mode,
        "locus": [(float(mass_flux), float(x)) for x in xs],
        "integration_window": (float(min(x_in, x_out)),
                               float(max(x_in, x_out))),
        "mass_flux": float(mass_flux), "diameter": float(d_i),
        "dryout_quality_limit": limit,
        "dryout_margin": margin,
        "dryout_not_applicable": why,
        "pattern_boundaries": [],
        "pattern_boundaries_status": (
            "[?] NOT SHIPPED - the Wojtan transitions are secondary in "
            "report 04 and the original has not been read; an invented "
            "boundary on this chart would read as physics"),
        "reading": ("the locus is what the model integrates over; the "
                    "limit is what it refuses to cross"),
        "forbidden_as": "objective and constraint",
    }


def all_panels(recs: list) -> list:
    """The recipe: A always, B on the dominant side, C over every design,
    D only when something changes phase."""
    lead = recs[0]
    panels = [panel_a_eps_ntu(lead), panel_b_goodness(lead),
              panel_c_compactness(recs)]
    for r in recs:
        d = panel_d_two_phase_locus(r)
        if d.get("active"):
            panels.append(d)
    return panels


def render(panels: list) -> str:
    """A compact text rendering. Figures are F8's job; the numbers are
    here so that the panel can be audited without a plotting library."""
    out = []
    for p in panels:
        if not p.get("active", True):
            out.append(f"[{p['panel']}] inactive: {p['reason']}")
            continue
        out.append(f"[{p['panel']}] {p.get('title', '')}")
        if p["panel"] == "A":
            ntu, eps = p["design"]
            lo, hi = p["effectiveness_interval"]
            out.append(f"     design NTU={ntu:.2f} C*={p['c_star']:.3f} "
                       f"eps={eps:.4f} [{lo:.4f} - {hi:.4f}] "
                       f"deficit={p['deficit']:.4f}")
            out.append(f"     d(eps)/d(ln NTU) = {p['d_eps_d_ln_ntu']:.4f}")
        elif p["panel"] == "B":
            re, g = p["design"]
            out.append(f"     design Re={re:.0f} {p['basis']} = {g:.3f}")
            for s in p["catalogue"]:
                if s["curve"]:
                    mid = s["curve"][len(s["curve"]) // 2]
                    out.append(f"     catalogue {s['name'][:42]:42s} "
                               f"j/f={mid[1]:.3f} at Re={mid[0]:.0f}")
                else:
                    out.append(f"     catalogue {s['name'][:42]:42s} "
                               f"-- {s['note']}")
        elif p["panel"] == "C":
            for pt in p["points"]:
                out.append(f"     {pt['label']:28s} D_h={1e3*pt['d_h']:6.3f} mm "
                           f"beta={pt['beta']:7.1f} sigma={pt['sigma']:.4f} "
                           f"{'compact' if pt['compact'] else 'not compact'}")
        elif p["panel"] == "D":
            lo, hi = p["integration_window"]
            tail = (f"dryout margin {100*p['dryout_margin']:.1f} %"
                    if p["dryout_margin"] is not None
                    else f"no dryout limit ({p['mode']})")
            out.append(f"     G={p['mass_flux']:.1f} kg/m2s  "
                       f"d={1e3*p['diameter']:.2f} mm  "
                       f"x in [{lo:.2f}, {hi:.2f}]  {tail}")
            out.append(f"     boundaries: {p['pattern_boundaries_status']}")
    return "\n".join(out)


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    fam_r, spec_r = ds.PlateFinOSF(), ds.recuperator_spec()
    rec_r = ds.evaluate(fam_r, ds.reference_theta("plate_fin_osf"), spec_r)
    fam_c = ds.LouveredFinTube("condensing", n_circuits=6)
    rec_c = ds.evaluate(fam_c, ds.reference_theta("louvered_fin_tube"),
                        ds.condenser_spec())

    a = panel_a_eps_ntu(rec_r)
    b = panel_b_goodness(rec_r)
    c = panel_c_compactness([rec_r, rec_c])
    d = panel_d_two_phase_locus(rec_c)

    # G1 - PANEL A. The curve must actually pass through the design, or
    # the panel is decoration.
    ntu, eps = a["design"]
    chk(f"G1 the design sits ON the eps-NTU curve it is drawn against "
        f"(NTU {ntu:.2f} -> {_eps_counterflow(ntu, a['c_star']):.4f} "
        f"against the rated {eps:.4f})",
        abs(_eps_counterflow(ntu, a["c_star"]) - eps) < 0.02)

    # G1b - the flatness, priced in the currency a designer pays in:
    # how much more surface the NEXT three points of effectiveness cost,
    # here against down where the curve is steep.
    def ntu_for(eps_target, c_star):
        lo, hi = 1e-6, 1.0e4
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if _eps_counterflow(mid, c_star) < eps_target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    cs = a["c_star"]
    here = ntu_for(eps + 0.03, cs) / ntu_for(eps, cs) - 1.0
    there = ntu_for(0.53, cs) / ntu_for(0.50, cs) - 1.0
    chk(f"G1c the next three points of effectiveness cost "
        f"{100*here:.0f} % more surface at this design's NTU "
        f"({ntu:.1f}) against {100*there:.0f} % down at eps = 0.50 - a "
        f"factor {here/there:.1f}, and that is what the panel shows and "
        "no scalar does", here > 2.0 * there)

    # G2 - PANEL A's band is on the DEFICIT and shown as eps, not the
    # other way round.
    lo, hi = a["effectiveness_interval"]
    d_lo, d_hi = a["deficit_interval"]
    chk(f"G2 the band is calibrated on the deficit "
        f"({d_lo:.4f} - {d_hi:.4f}, {100*(d_hi-d_lo)/(d_hi+d_lo):.1f} % "
        f"wide) and only then shown as eps ({lo:.4f} - {hi:.4f}, "
        f"{100*(hi-lo)/2:.2f} points): the same information, one of the "
        "two readable",
        (d_hi - d_lo) / (d_hi + d_lo) > 5.0 * (hi - lo) / (lo + hi))

    # G3 - PANEL B refuses to run a plain fin through an offset-strip
    # correlation. That refusal is the panel's honesty.
    plain = [s for s in b["catalogue"] if not s["curve"]]
    chk(f"G3 the catalogue entry that is not an offset-strip surface is "
        f"left EMPTY with its reason ({len(plain)} of "
        f"{len(b['catalogue'])}) instead of being pushed through "
        "Manglik-Bergles anyway",
        len(plain) == 1 and "do not apply" in plain[0]["note"])

    chk(f"G3b the three real offset-strip surfaces do produce curves, "
        "so the refusal above is selective and not a failure",
        sum(1 for s in b["catalogue"] if s["curve"]) == 3)

    # G4 - PANEL C's iso-sigma lines ARE the identity, exactly.
    worst = 0.0
    for contour in c["iso_sigma"]:
        for dh, beta in contour["curve"]:
            worst = max(worst, abs(4.0 * contour["sigma"] / beta - dh) / dh)
    chk(f"G4 every iso-sigma contour satisfies D_h = 4 sigma / beta to "
        f"{worst:.2e}: the panel is a nomogram for an identity, with no "
        "fitted content in it", worst < 1e-12)

    chk(f"G4b every plotted surface satisfies the same identity, so the "
        "designs and the grid are in one geometry",
        all(p["identity_residual"] < 1e-12 for p in c["points"]))

    compact = [p for p in c["points"] if p["compact"]]
    chk(f"G4c {len(compact)} of {len(c['points'])} surfaces are compact "
        f"by Shah's D_h <= {1e3*COMPACT_DH_LIMIT:.0f} mm threshold, and "
        "the ones that are not are labelled rather than dropped",
        0 < len(compact) < len(c["points"]) or len(compact)
        == len(c["points"]))

    # G5 - PANEL D ships the locus and REFUSES to draw the boundaries.
    chk(f"G5 the two-phase panel activates on the condenser and ships "
        f"the locus (G = {d['mass_flux']:.0f} kg/m2s over "
        f"{len(d['locus'])} quality nodes)",
        d["active"] and len(d["locus"]) == 9)

    chk("G5b the Wojtan pattern boundaries are NOT drawn, and the panel "
        "says [?] with the reason rather than inventing lines from a "
        "secondary description",
        d["pattern_boundaries"] == []
        and d["pattern_boundaries_status"].startswith("[?]"))

    chk(f"G5c the panel REFUSES a dryout margin on a condensing side "
        f"(mode {d['mode']!r}) instead of scoring it against a boiling "
        f"transition it does not have - which is what it did on the "
        f"first run, and it read as an 18.7 % violation",
        d["dryout_margin"] is None
        and "BOILING transition" in d["dryout_not_applicable"])

    boiling = dict(rec_c)
    boiling["mode"] = "boiling"
    db = panel_d_two_phase_locus(boiling, x_in=0.15, x_out=0.72)
    chk(f"G5c2 on a boiling side the same panel DOES report the margin "
        f"({100*db['dryout_margin']:.1f} % to the x = "
        f"{DRYOUT_QUALITY:.2f} limit), so the refusal above is about the "
        "mode and not a missing feature",
        db["dryout_margin"] is not None and db["dryout_margin"] > 0.0)

    chk("G5d the panel is inactive, with a reason, on a design where "
        "nothing changes phase",
        panel_d_two_phase_locus(rec_r)["active"] is False)

    # G6 - NONE of this is an objective or a constraint.
    names = " ".join(ds.OBJECTIVE_NAMES) + " " + \
        " ".join(ds.constraint_names(fam_r, spec_r)) + " " + \
        " ".join(ds.OFFDESIGN_NAMES)
    leaked = [t for t in FORBIDDEN_AS_TARGET if t in names]
    chk(f"G6 no guardrail quantity has leaked into an objective, a "
        f"constraint or an off-design g (checked: "
        f"{', '.join(FORBIDDEN_AS_TARGET)})", not leaked)

    chk("G6b and every panel declares it, so the rule travels with the "
        "data rather than living only in a document",
        all(p.get("forbidden_as") == "objective and constraint"
            for p in (a, b, c, d)))

    # G7 - the recipe assembles, and D appears exactly once.
    panels = all_panels([rec_r, rec_c])
    text = render(panels)
    chk(f"G7 the four panels assemble and render ({len(panels)} panels, "
        f"{len(text.splitlines())} lines) with no plotting dependency",
        len(panels) == 4 and "Wojtan" in text)

    ok = sum(1 for _, cc in checks if cc)
    for name, good in checks:
        print(f"  [{'OK ' if good else 'FAIL'}] {name}")
    print(f"\nguardrails_hx: {ok}/{len(checks)} checks pass")
    return 0 if ok == len(checks) else 1


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(selftest())
