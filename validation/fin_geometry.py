"""QUASAR Phy-HX - derived geometry of offset-strip and plain fin surfaces.

The anchor case publishes fin height, fin pitch, fin thickness and offset
length, and **does not publish sigma, beta, D_h or any area** for any of
its four surfaces. Without those the case cannot be used at all: they are
what turns a mass flow into a Reynolds number.

So they are derived here, from the fin dimensions, with the formulas
written out and every result marked [M] - a derivation, not a reading.
The derivation is not free-standing arithmetic either: **the hydraulic
diameter must be the one the correlation was defined with** (convention
C10), so the definition implemented is Manglik & Bergles', because
theirs is the j/f correlation the offset-strip surfaces will be run with.

    D_h = 4 s h l / [ 2 (s l + h l + t h) + t s ]

That expression is exactly 4 A_c L / A for the offset-strip cell when A
counts the two fin side walls, the two plate strips, the two exposed
strip edges and the fin base. Writing it that way rather than copying
the closed form is what makes the identity D_h = 4 sigma / beta hold by
construction and therefore testable.

Nomenclature, all clear (flow) dimensions:
    t   fin thickness
    p   lateral fin pitch = 1 / fins-per-unit-length
    s   clear lateral spacing  = p - t
    b   plate spacing (between separator plates)
    h   clear fin height       = b - t
    l   offset (strip) length; for a plain fin, the flow length
    a   separator plate thickness

Usage:
    python validation/fin_geometry.py     # self-test, then the HX-1 table
"""

from __future__ import annotations

import json
from dataclasses import dataclass, asdict
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / "data"


@dataclass(frozen=True)
class FinSurface:
    """Derived geometry of one fin surface. All lengths in metres."""

    name: str
    t: float                 # fin thickness
    p: float                 # lateral pitch
    b: float                 # plate spacing
    l: float                 # offset length (or flow length for plain fin)
    a: float                 # separator plate thickness
    s: float                 # clear lateral spacing
    h: float                 # clear fin height
    d_h: float               # hydraulic diameter, Manglik-Bergles definition
    #: Free-flow fraction and area density **on the LAYER basis**: the
    #: reference volume is this fin layer plus one separator plate. This
    #: is NOT the number a Kays & London table prints - see
    #: :func:`core_basis`, which refers them to the whole stack. Keeping
    #: the basis in the field name is convention C10 applied to
    #: ourselves: a sigma without its reference is not a number.
    sigma_layer: float
    beta_layer: float
    area_per_length: float   # heat-transfer area per unit flow length, per cell
    ac_per_cell: float       # free-flow area per cell
    #: Manglik & Bergles dimensionless groups, the arguments of their j and f
    alpha: float             # s / h
    delta: float             # t / l
    gamma: float             # t / s
    kind: str = "offset_strip"

    @property
    def layer_pitch(self) -> float:
        """Height this layer occupies in the stack, plate included."""
        return self.b + self.a

    def as_report_row(self, stack_pitch: float | None = None) -> str:
        sig, bet = (self.sigma_layer, self.beta_layer)
        basis = "layer"
        if stack_pitch:
            sig, bet = core_basis(self, stack_pitch)
            basis = "core "
        return (f"{self.name:38s} D_h={1e3*self.d_h:5.3f} mm  "
                f"sigma[{basis}]={sig:.4f}  beta[{basis}]={bet:6.1f} m2/m3  "
                f"a={self.alpha:.4f} d={self.delta:.4f} g={self.gamma:.4f}")


def core_basis(surface: FinSurface, stack_pitch: float) -> tuple[float, float]:
    """Refer sigma and beta to the WHOLE stack instead of one layer.

    ``stack_pitch`` is the repeating height of the sandwich: for a
    two-sided plate-fin core it is hot layer + plate + cold layer +
    plate. This is the basis a Kays & London table uses, and the only
    one whose sigma can be compared against published values.

    D_h is invariant under the change of basis - sigma and beta are
    both scaled by the same factor - and that invariance is asserted in
    the self-test, because it is what proves the two bases describe one
    geometry rather than two.
    """
    if stack_pitch < surface.layer_pitch:
        raise ValueError("stack pitch cannot be smaller than its own layer")
    scale = surface.layer_pitch / stack_pitch
    return surface.sigma_layer * scale, surface.beta_layer * scale


def offset_strip_fin(name: str, fins_per_metre: float, plate_spacing: float,
                     fin_thickness: float, offset_length: float,
                     plate_thickness: float) -> FinSurface:
    """Derive the geometry of one offset-strip-fin surface.

    Every argument in SI. The caller converts from the units the source
    printed (validation/units.py), so that the US customary values never
    reach the geometry.
    """
    t = fin_thickness
    p = 1.0 / fins_per_metre
    s = p - t
    h = plate_spacing - t
    ell = offset_length
    a = plate_thickness
    if min(s, h, ell) <= 0.0:
        raise ValueError(f"{name}: degenerate fin (s={s}, h={h}, l={ell})")

    # Heat-transfer area of one cell over one offset length: two side
    # walls, two plate strips, two exposed strip edges, one fin base.
    area = 2.0 * (s * ell + h * ell + t * h) + t * s
    a_c = s * h
    d_h = 4.0 * a_c * ell / area

    # Frontal area and volume of the same cell, including its share of
    # one separator plate. beta is therefore per TOTAL volume, which is
    # the convention that makes D_h = 4 sigma / beta exact.
    frontal = (s + t) * (h + t + a)
    sigma = a_c / frontal
    beta = area / (frontal * ell)

    return FinSurface(
        name=name, t=t, p=p, b=plate_spacing, l=ell, a=a, s=s, h=h,
        d_h=d_h, sigma_layer=sigma, beta_layer=beta, area_per_length=area / ell,
        ac_per_cell=a_c, alpha=s / h, delta=t / ell, gamma=t / s,
        kind="offset_strip")


def plain_fin(name: str, fins_per_metre: float, plate_spacing: float,
              fin_thickness: float, flow_length: float,
              plate_thickness: float) -> FinSurface:
    """Plain rectangular fin: the same cell without the offset edges.

    Dropping the ``2 t h`` term is the whole difference, and it matters:
    on a short offset length that term is a few per cent of the area,
    which is why a plain-fin D_h must not be reused for an offset fin of
    the same pitch and height.
    """
    t = fin_thickness
    p = 1.0 / fins_per_metre
    s = p - t
    h = plate_spacing - t
    ell = flow_length
    a = plate_thickness
    if min(s, h, ell) <= 0.0:
        raise ValueError(f"{name}: degenerate fin (s={s}, h={h}, l={ell})")

    area = 2.0 * (s * ell + h * ell) + t * s
    a_c = s * h
    d_h = 4.0 * a_c * ell / area
    frontal = (s + t) * (h + t + a)

    return FinSurface(
        name=name, t=t, p=p, b=plate_spacing, l=ell, a=a, s=s, h=h,
        d_h=d_h, sigma_layer=a_c / frontal, beta_layer=area / (frontal * ell),
        area_per_length=area / ell, ac_per_cell=a_c,
        alpha=s / h, delta=t / ell, gamma=t / s, kind="plain")


# --- the four HX-1 surfaces --------------------------------------------------
# Dimensions as printed in CR-120816 Tables 2 and 3 (and identically in
# TM X-52844 Tables II and III - 0 of 21 and 0 of 15 fields differ), with
# the offset lengths recovered from Table 7 by matching fin pitch and
# plate spacing. The heat-sink liquid fin matches no Table 7 set, so its
# offset length is unknown and it is built as a plain fin with the note
# that this is a floor on D_h, not the value.

IN = 0.0254

#: Repeating height of the BHXU recuperator sandwich: hot layer (0.153 in
#: plate spacing) + separator (0.008 in) + cold layer (0.125 in) +
#: separator (0.008 in). This is what refers a layer sigma to the core.
BHXU_STACK_PITCH = (0.153 + 0.008 + 0.125 + 0.008) * IN


def hx1_surfaces() -> list[FinSurface]:
    """The four BHXU surfaces, derived. Every result is [M]."""
    return [
        offset_strip_fin(
            "recuperator hot (16 fpi, 0.153 in)",
            fins_per_metre=16.0 / IN, plate_spacing=0.153 * IN,
            fin_thickness=0.004 * IN, offset_length=(1.0 / 7.0) * IN,
            plate_thickness=0.008 * IN),
        offset_strip_fin(
            "recuperator cold (16 fpi, 0.125 in)",
            fins_per_metre=16.0 / IN, plate_spacing=0.125 * IN,
            fin_thickness=0.004 * IN, offset_length=(1.0 / 8.0) * IN,
            plate_thickness=0.008 * IN),
        offset_strip_fin(
            "heat sink gas (16 fpi, 0.125 in)",
            fins_per_metre=16.0 / IN, plate_spacing=0.125 * IN,
            fin_thickness=0.004 * IN, offset_length=(1.0 / 8.0) * IN,
            plate_thickness=0.008 * IN),
        plain_fin(
            "heat sink liquid (20 fpi, 0.05 in) [offset UNKNOWN]",
            fins_per_metre=20.0 / IN, plate_spacing=0.05 * IN,
            fin_thickness=0.002 * IN, flow_length=1.0 * IN,
            plate_thickness=0.008 * IN),
    ]


# --- self-test ---------------------------------------------------------------

def _close(a: float, b: float, tol: float = 1e-12) -> bool:
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))

    surfaces = hx1_surfaces()

    # G1 - the identity of convention C5b, on every derived surface. It
    # holds by construction here, which is the point: it proves the three
    # quantities were built from one consistent set of areas rather than
    # from three separate formulas that drifted apart.
    worst = max(abs(s.d_h - 4.0 * s.sigma_layer / s.beta_layer) / s.d_h
                for s in surfaces)
    chk(f"G1 D_h = 4 sigma / beta on all four surfaces "
        f"(worst {worst:.1e})", worst < 1e-14)

    # G2 - the offset edges are not decoration. Building the recuperator
    # hot fin as if it were plain, at the same pitch and height, changes
    # D_h by several per cent; a Reynolds number carries that error
    # straight into j and f.
    osf = surfaces[0]
    same_as_plain = plain_fin("same but plain", 16.0 / IN, 0.153 * IN,
                              0.004 * IN, (1.0 / 7.0) * IN, 0.008 * IN)
    diff = abs(osf.d_h / same_as_plain.d_h - 1.0)
    chk(f"G2 treating an offset fin as plain moves D_h by "
        f"{100 * diff:.2f} % [why the fin kind is contract data]",
        0.01 < diff < 0.20)

    # G3 - magnitudes are physical, ON THE CORE BASIS. Checking the
    # layer basis here would pass a sigma of 0.87, which is the
    # free-flow fraction inside one fin layer and not a number anybody
    # publishes; the exchanger only offers a stream every other layer.
    core = [core_basis(s, BHXU_STACK_PITCH) for s in surfaces[:3]]
    ok_mag = all(0.3e-3 < s.d_h < 4e-3 for s in surfaces) and all(
        0.30 < sig < 0.60 and 500.0 < bet < 3000.0 for sig, bet in core)
    chk(f"G3 core-basis sigma {core[0][0]:.3f}-{core[2][0]:.3f} and D_h "
        f"land in the compact-surface band", ok_mag)

    # G3b - the two bases describe ONE geometry: D_h is invariant under
    # the change, because sigma and beta scale together. If a future
    # edit lets them drift apart, the identity of C5b breaks here first.
    worst_inv = 0.0
    for s in surfaces[:3]:
        sig, bet = core_basis(s, BHXU_STACK_PITCH)
        worst_inv = max(worst_inv, abs(4.0 * sig / bet - s.d_h) / s.d_h)
    chk(f"G3b D_h is invariant between the layer and core bases "
        f"(worst {worst_inv:.1e})", worst_inv < 1e-14)

    # G3c - and the layer basis really is the larger one, by the ratio
    # of the layer to the stack. Stating it stops the two being confused
    # by anyone reading a number out of this module.
    ratio = surfaces[0].sigma_layer / core[0][0]
    chk(f"G3c the layer basis overstates sigma by {ratio:.2f}x versus "
        f"the core basis [why the basis is in the field name]",
        1.5 < ratio < 2.5)

    # G4 - the Manglik-Bergles groups fall inside the box their
    # correlation was fitted over (alpha 0.13-1.0, delta 0.01-0.32,
    # gamma 0.02-0.10). A surface outside the box is not an error, but it
    # must be labelled as extrapolation (convention C11), so knowing
    # where the anchor sits is a prerequisite.
    inside = [s.name for s in surfaces[:3]
              if 0.13 <= s.alpha <= 1.0 and 0.01 <= s.delta <= 0.32
              and 0.02 <= s.gamma <= 0.10]
    chk(f"G4 {len(inside)}/3 offset-strip surfaces sit inside the "
        f"Manglik-Bergles validity box", len(inside) == 3)

    # G5 - the two recuperator sides differ, and by enough to matter. If
    # a future edit accidentally builds both sides from one set of
    # dimensions, this catches it.
    hot, cold = surfaces[0], surfaces[1]
    chk(f"G5 the two recuperator sides are distinct surfaces "
        f"(D_h {1e3*hot.d_h:.3f} vs {1e3*cold.d_h:.3f} mm)",
        abs(hot.d_h / cold.d_h - 1.0) > 0.05)

    # G6 - degenerate fins are refused, not silently produced. A fin
    # thicker than its pitch has negative clear spacing.
    try:
        offset_strip_fin("impossible", 16.0 / IN, 0.153 * IN,
                         0.10 * IN, 0.01, 0.008 * IN)
        chk("G6 a fin thicker than its pitch is refused", False)
    except ValueError:
        chk("G6 a fin thicker than its pitch is refused", True)

    # G7 - scale invariance: doubling every length doubles D_h and leaves
    # sigma and the dimensionless groups untouched. Catches a stray
    # absolute constant.
    big = offset_strip_fin("scaled", 8.0 / IN, 0.306 * IN, 0.008 * IN,
                           (2.0 / 7.0) * IN, 0.016 * IN)
    chk("G7 scaling all lengths by 2 doubles D_h and preserves sigma",
        _close(big.d_h, 2.0 * hot.d_h, 1e-12)
        and _close(big.sigma_layer, hot.sigma_layer, 1e-12)
        and _close(big.alpha, hot.alpha, 1e-12))

    failed = [n for n, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\nfin_geometry.py: {len(checks) - len(failed)} OK / "
          f"{len(checks)} checks")
    return 1 if failed else 0


def main() -> int:
    rc = selftest()
    print("\nHX-1 derived surface geometry (all [M]: derived, not published)")
    print("-" * 78)
    for s in hx1_surfaces()[:3]:
        print("  " + s.as_report_row(BHXU_STACK_PITCH))
    print("  " + hx1_surfaces()[3].as_report_row())
    print("\nNote: CR-120816 and TM X-52844 publish fin height, pitch,")
    print("thickness and (via Table 7) offset length, but no area, no")
    print("sigma, no beta and no D_h for any of the four surfaces. These")
    print("are derived with the Manglik-Bergles hydraulic-diameter")
    print("definition so that they match the correlation they will be")
    print("used with (convention C10). The heat-sink liquid fin matches")
    print("no Table 7 set, so its offset length is unknown and it is")
    print("built as a plain fin: that D_h is a FLOOR, not the value.")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
