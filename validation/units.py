"""QUASAR Phy-HX - unit conversion for the validation dataset.

The anchor tables of this project are printed in US customary units
(lbm/s, degR, psia, in H2O, in, Btu/hr-ft2-F). CR-135158 says it plainly:
the measurements and the calculations were made in US customary units.
Convention U1 therefore stores every source value **in the units as
published** and converts on read.

That makes the converter part of the dataset, not a utility, and it gets
its own test (roadmap F0.2). Two traps are handled explicitly:

  1. **Absolute vs difference temperatures.** A temperature in degF
     converts with an offset; a temperature DIFFERENCE in degF converts
     with the ratio alone. They are different units here ("degF" and
     "delta_degF") and mixing them is an error, not a rounding issue.

  2. **Inch of water is not one unit.** The 4 degC definition and the
     60 degF definition differ by ~0.1 %, which is not negligible when
     the quantity being compared is a 4.11 % pressure-drop ratio. The
     definition in force is named in the unit string; bare "inH2O" is
     rejected.

Everything here is exact rational arithmetic where the defining standard
is exact (the international inch, the pound, the Btu_IT), so the numbers
below are definitions rather than measurements.

Usage:
    python units.py            # runs the self-test
"""

from __future__ import annotations

from typing import Iterable

# --- exact base definitions --------------------------------------------------
# International yard and pound agreement (1959) and the IT calorie.

INCH = 0.0254                      # m, exact by definition
FOOT = 12.0 * INCH                 # m, exact
POUND = 0.45359237                 # kg, exact by definition
GRAVITY = 9.80665                  # m/s2, standard, exact by definition
BTU_IT = 1055.05585262             # J, exact for the International Table Btu
HOUR = 3600.0                      # s, exact
RANKINE = 5.0 / 9.0                # K per degR, exact
POUND_FORCE = POUND * GRAVITY      # N, exact
PSI = POUND_FORCE / INCH**2        # Pa, exact
#: Water density used by the inH2O definitions, kg/m3. These two are
#: conventional values attached to the unit, not properties looked up at
#: runtime: the unit is *defined* by them.
RHO_H2O_4C = 999.972
RHO_H2O_60F = 999.012
#: Mercury density for inHg at 0 degC, kg/m3 (conventional).
RHO_HG_0C = 13595.1

# --- conversion table --------------------------------------------------------
# Each entry maps a published unit string to (factor, offset) such that
#   value_SI = value_published * factor + offset
# Offsets are non-zero only for absolute temperature scales.

_TABLE: dict[str, tuple[float, float]] = {
    # dimensionless
    "-": (1.0, 0.0),
    "": (1.0, 0.0),
    "frac": (1.0, 0.0),
    "pct": (0.01, 0.0),
    "percent": (0.01, 0.0),

    # length
    "m": (1.0, 0.0),
    "mm": (1e-3, 0.0),
    "cm": (1e-2, 0.0),
    "um": (1e-6, 0.0),
    "in": (INCH, 0.0),
    "ft": (FOOT, 0.0),
    "mil": (INCH / 1000.0, 0.0),

    # area
    "m2": (1.0, 0.0),
    "mm2": (1e-6, 0.0),
    "cm2": (1e-4, 0.0),
    "in2": (INCH**2, 0.0),
    "ft2": (FOOT**2, 0.0),

    # volume
    "m3": (1.0, 0.0),
    "cm3": (1e-6, 0.0),
    "in3": (INCH**3, 0.0),
    "ft3": (FOOT**3, 0.0),

    # area density (compactness beta)
    "m2/m3": (1.0, 0.0),
    "ft2/ft3": (1.0 / FOOT, 0.0),

    # mass and mass flow
    "kg": (1.0, 0.0),
    "g": (1e-3, 0.0),
    "lbm": (POUND, 0.0),
    "kg/s": (1.0, 0.0),
    "g/s": (1e-3, 0.0),
    "lbm/s": (POUND, 0.0),
    "lbm/hr": (POUND / HOUR, 0.0),

    # mass velocity
    "kg/m2s": (1.0, 0.0),
    "lbm/s-ft2": (POUND / FOOT**2, 0.0),
    "lbm/hr-ft2": (POUND / HOUR / FOOT**2, 0.0),

    # density
    "kg/m3": (1.0, 0.0),
    "lbm/ft3": (POUND / FOOT**3, 0.0),

    # pressure -- see the module docstring on inH2O
    "Pa": (1.0, 0.0),
    "kPa": (1e3, 0.0),
    "MPa": (1e6, 0.0),
    "bar": (1e5, 0.0),
    "atm": (101325.0, 0.0),
    "psi": (PSI, 0.0),
    "psia": (PSI, 0.0),
    "psid": (PSI, 0.0),
    "psf": (PSI / 144.0, 0.0),
    "inH2O_4C": (RHO_H2O_4C * GRAVITY * INCH, 0.0),
    "inH2O_60F": (RHO_H2O_60F * GRAVITY * INCH, 0.0),
    "inHg_0C": (RHO_HG_0C * GRAVITY * INCH, 0.0),

    # temperature -- absolute scales carry an offset
    "K": (1.0, 0.0),
    "degC": (1.0, 273.15),
    "degR": (RANKINE, 0.0),
    "degF": (RANKINE, 273.15 - 32.0 * RANKINE),
    # temperature DIFFERENCES -- ratio only, never an offset
    "delta_K": (1.0, 0.0),
    "delta_degC": (1.0, 0.0),
    "delta_degR": (RANKINE, 0.0),
    "delta_degF": (RANKINE, 0.0),

    # energy, power, heat flux
    "J": (1.0, 0.0),
    "kJ": (1e3, 0.0),
    "Btu": (BTU_IT, 0.0),
    "W": (1.0, 0.0),
    "kW": (1e3, 0.0),
    "MW": (1e6, 0.0),
    "hp": (745.6998715822702, 0.0),
    "Btu/hr": (BTU_IT / HOUR, 0.0),
    "Btu/s": (BTU_IT, 0.0),
    "W/m2": (1.0, 0.0),
    "W/cm2": (1e4, 0.0),
    "Btu/hr-ft2": (BTU_IT / HOUR / FOOT**2, 0.0),

    # thermal properties
    "J/kgK": (1.0, 0.0),
    "kJ/kgK": (1e3, 0.0),
    "Btu/lbm-F": (BTU_IT / POUND / RANKINE, 0.0),
    "W/mK": (1.0, 0.0),
    "Btu/hr-ft-F": (BTU_IT / HOUR / FOOT / RANKINE, 0.0),
    "W/m2K": (1.0, 0.0),
    "Btu/hr-ft2-F": (BTU_IT / HOUR / FOOT**2 / RANKINE, 0.0),
    "m2K/W": (1.0, 0.0),
    "hr-ft2-F/Btu": (HOUR * FOOT**2 * RANKINE / BTU_IT, 0.0),

    # conductance UA -- the primary magnitude of this project (T1)
    "W/K": (1.0, 0.0),
    "Btu/hr-F": (BTU_IT / HOUR / RANKINE, 0.0),
    "Btu/s-F": (BTU_IT / RANKINE, 0.0),

    # viscosity
    "Pa-s": (1.0, 0.0),
    "cP": (1e-3, 0.0),
    "lbm/ft-s": (POUND / FOOT, 0.0),
    "lbm/ft-hr": (POUND / FOOT / HOUR, 0.0),

    # velocity, rotation, time
    "m/s": (1.0, 0.0),
    "ft/s": (FOOT, 0.0),
    "s": (1.0, 0.0),
    "min": (60.0, 0.0),
    "hr": (HOUR, 0.0),
    "yr": (365.25 * 24.0 * HOUR, 0.0),
    "rpm": (1.0, 0.0),

    # counts, angles and electrical quantities that appear in the
    # sources (CR-1150 measures axial conduction by an
    # electrical-resistance analogy, so ohms are data here)
    "cycles": (1.0, 0.0),
    "deg": (1.0, 0.0),
    "ohm": (1.0, 0.0),
    "ohm-ft": (1.0 / FOOT, 0.0),
    "ohm-in": (INCH, 0.0),
    "1/m": (1.0, 0.0),
    "1/in": (1.0 / INCH, 0.0),
    "1/cm": (100.0, 0.0),

    # leak rate, as published in helium test practice
    "std-cc/s": (1.0, 0.0),
}

#: Spellings that mean exactly one of the entries above. Sources print
#: the same unit half a dozen ways ("lb/sec", "lbm/sec", "lbm/s"), and
#: refusing all but one spelling would be pedantry rather than safety -
#: the ambiguity that matters is between DIFFERENT quantities, not
#: between different renderings of the same one.
_ALIASES: dict[str, str] = {
    # separators and superscripts
    "m^2": "m2", "cm^2": "cm2", "mm^2": "mm2", "in^2": "in2",
    "ft^2": "ft2", "m^3": "m3", "cm^3": "cm3", "in^3": "in3",
    "ft^3": "ft3", "m2/m3": "m2/m3", "ft^2/ft^3": "ft2/ft3",
    "W/cm^2": "W/cm2", "W/(m^2 K)": "W/m2K", "W/m^2K": "W/m2K",
    "W/(m K)": "W/mK", "J/(kg K)": "J/kgK", "J/s.K": "W/K",
    "J/s-K": "W/K", "W/(m2 K)": "W/m2K",
    # mass flow spellings
    "lb/sec": "lbm/s", "lbm/sec": "lbm/s", "lb/s": "lbm/s",
    "lb/hr": "lbm/hr", "lbm/min": "lbm/min", "lb/min": "lbm/min",
    "kg/h": "kg/hr", "kg/hr": "kg/hr", "g/hr": "g/hr",
    "lbm/sec-ft2": "lbm/s-ft2", "lbm/sec.ft2": "lbm/s-ft2",
    "lb/sec-ft2": "lbm/s-ft2",
    # mass and force
    "lb": "lbm", "lbs": "lbm",
    # pressure spellings
    "kN/m2": "kPa", "kN/m^2": "kPa", "lb/ft^2": "psf", "lb/ft2": "psf",
    "N/m2": "Pa", "N/m^2": "Pa", "bara": "bar",
    # thermal
    "Btu/min-degF": "Btu/min-F", "Btu/min.degF": "Btu/min-F",
    "Btu/sec-degR": "Btu/s-F", "Btu/sec.degR": "Btu/s-F",
    "Btu/s-degR": "Btu/s-F", "Btu/lbm-degF": "Btu/lbm-F",
    "Btu/lbm.degF": "Btu/lbm-F", "Btu/(s ft^2)": "Btu/s-ft2",
    "Btu/(hr ft^2)": "Btu/hr-ft2",
    # dimensionless
    "%": "pct", "frac": "-", "ratio": "-", "count": "-", "none": "-",
    # length
    "inch": "in", "inches": "in", "meter": "m", "metre": "m",
    # electrical
    "ohm/ft": "ohm-ft", "ohm.in": "ohm-in", "ohm-inch": "ohm-in",
    "std cc/s": "std-cc/s",
}

# Derived entries that only exist to give the aliases above a target.
_TABLE.update({
    "kg/hr": (1.0 / HOUR, 0.0),
    "g/hr": (1e-3 / HOUR, 0.0),
    "lbm/min": (POUND / 60.0, 0.0),
    "Btu/min-F": (BTU_IT / 60.0 / RANKINE, 0.0),
    "Btu/min": (BTU_IT / 60.0, 0.0),
    "Btu/s-ft2": (BTU_IT / FOOT**2, 0.0),
})

#: A "point of effectiveness" is one percentage point of epsilon, which
#: is 0.01 on a quantity that runs from 0 to 1. It is spelled out here
#: rather than aliased silently because the whole campaign is scored in
#: these units and getting the factor wrong by 100 would be invisible.
_ALIASES["points of effectiveness"] = "pct"
_ALIASES["points"] = "pct"

#: Units whose published value is an absolute temperature. Anything that
#: is really a difference must use the delta_* spelling (trap 1).
ABSOLUTE_TEMPERATURE_UNITS = frozenset({"K", "degC", "degR", "degF"})

#: Ambiguous spellings that are refused on purpose, with the reason.
_REFUSED: dict[str, str] = {
    "inH2O": "ambiguous: use inH2O_4C or inH2O_60F (they differ ~0.1 %)",
    "in H2O": "ambiguous: use inH2O_4C or inH2O_60F",
    "inHg": "ambiguous: use inHg_0C",
    "F": "ambiguous: use degF (absolute) or delta_degF (difference)",
    "C": "ambiguous: use degC (absolute) or delta_degC (difference)",
    "R": "ambiguous: use degR (absolute) or delta_degR (difference)",
    "Btu/hr-ft2-degF": "spell it Btu/hr-ft2-F",
    "psig": "gauge pressure is a DIFFERENCE from ambient and must never "
            "be added to an absolute: store psia with the ambient "
            "stated, or psid if the quantity is genuinely a difference",
}


class UnitError(ValueError):
    """Unknown, ambiguous or misused unit. Typed on purpose (invariant 3)."""


class UnitIsProse(UnitError):
    """The unit field carries a sentence rather than a unit.

    Sources say things like "kN/m2 vs 4.33 predicted overall" or
    "percent of 0.006 in. sheet". That is a caption, and a caption in a
    unit field silently breaks every consumer downstream, so it gets its
    own error type and its own dataset audit rather than being folded in
    with an unknown unit.
    """


#: Words that never appear in a unit and always appear in a caption.
_PROSE_MARKERS = (" vs ", " at ", " of ", " above ", " below ", "predicted",
                  "overall", "sheet", "gauge", "effectiveness", "points",
                  "increase", "total")


def resolve(unit: str) -> str:
    """Canonical spelling of a unit string, or raise.

    Aliases are resolved here so that every other entry point - to_si,
    from_si, the dataset audit - agrees on what a string means.
    """
    key = unit.strip()
    key = _ALIASES.get(key, key)
    if key in _TABLE:
        return key
    if key in _REFUSED:
        raise UnitError(f"unit {unit!r} refused - {_REFUSED[key]}")
    low = f" {key.lower()} "
    if any(m in low for m in _PROSE_MARKERS) or len(key.split()) > 2:
        raise UnitIsProse(
            f"unit field {unit!r} is a caption, not a unit - move the "
            "qualifying words into src or a note and leave the unit bare")
    raise UnitError(f"unknown unit {unit!r}")


def to_si(value: float, unit: str) -> float:
    """Convert one published value to SI.

    Raises UnitError for unknown or deliberately ambiguous unit strings
    rather than guessing: a silently guessed unit is a wrong number with
    a confident face.
    """
    factor, offset = _TABLE[resolve(unit)]
    return value * factor + offset


def from_si(value: float, unit: str) -> float:
    """Inverse of :func:`to_si`, for reporting in source units."""
    factor, offset = _TABLE[resolve(unit)]
    return (value - offset) / factor


def convert(value: float, src: str, dst: str) -> float:
    """Convert between two units of the same kind, via SI."""
    return from_si(to_si(value, src), dst)


def quantity(entry: dict) -> float:
    """Read a dataset leaf ``{"value":..., "unit":...}`` and return SI.

    This is the only sanctioned way for the model to read case data, so
    that a case file can never leak US customary numbers into the core.
    """
    try:
        return to_si(float(entry["value"]), str(entry["unit"]))
    except KeyError as exc:                      # pragma: no cover - guard
        raise UnitError(f"malformed quantity {entry!r}") from exc


def known_units() -> Iterable[str]:
    return sorted(_TABLE)


def audit_dataset(data_dir=None) -> dict:
    """Census every unit string used by the transcribed cases.

    A converter that is correct in isolation and rejects half the data
    is not correct. This walks the case files and sorts their unit
    strings into accepted, ambiguous, prose and unknown, so that the
    mismatch between what the transcription writes and what the model
    can read is visible as a number rather than discovered in F1.
    """
    import json
    from collections import Counter
    from pathlib import Path

    data_dir = Path(data_dir or Path(__file__).resolve().parent / "data")
    used: Counter = Counter()

    def walk(node):
        if isinstance(node, dict):
            if "value" in node and "unit" in node:
                used[str(node["unit"])] += 1
            for sub in node.values():
                walk(sub)
        elif isinstance(node, list):
            for sub in node:
                walk(sub)

    for path in sorted(data_dir.glob("*.json")):
        if path.name == "MANIFEST.json":
            continue
        walk(json.loads(path.read_text(encoding="utf-8")))

    out = {"accepted": {}, "ambiguous": {}, "prose": {}, "unknown": {},
           "total_quantities": sum(used.values()),
           "distinct_units": len(used)}
    for unit, count in used.items():
        try:
            resolve(unit)
            out["accepted"][unit] = count
        except UnitIsProse:
            out["prose"][unit] = count
        except UnitError as exc:
            bucket = "ambiguous" if "refused" in str(exc) else "unknown"
            out[bucket][unit] = count
    return out


# --- self-test ---------------------------------------------------------------
# Grouped by what each group would catch. A converter test that only
# checks round-trips proves the table is self-consistent, not correct.

def _close(a: float, b: float, rtol: float = 1e-12) -> bool:
    return abs(a - b) <= rtol * max(1.0, abs(a), abs(b))


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))

    # U-1 defining identities: these are exact by standard, so they are
    # the only things in the file that may be asserted to machine zero.
    chk("inch is exactly 25.4 mm", to_si(1.0, "in") == 0.0254)
    chk("pound is exactly 0.45359237 kg", to_si(1.0, "lbm") == 0.45359237)
    chk("foot is 12 inches", _close(to_si(1.0, "ft"), 12 * 0.0254))

    # U-2 absolute temperature scales, at their tie points.
    chk("0 degR is 0 K", _close(to_si(0.0, "degR"), 0.0))
    chk("491.67 degR is 273.15 K", _close(to_si(491.67, "degR"), 273.15))
    chk("32 degF is 273.15 K", _close(to_si(32.0, "degF"), 273.15))
    chk("212 degF is 373.15 K", _close(to_si(212.0, "degF"), 373.15))
    chk("-459.67 degF is 0 K", _close(to_si(-459.67, "degF"), 0.0, 1e-10))
    chk("0 degC is 273.15 K", _close(to_si(0.0, "degC"), 273.15))

    # U-3 THE TRAP: a difference must not pick up the offset. A 100 degF
    # rise is 55.56 K, not 310.9 K.
    chk("100 delta_degF is 55.5556 K", _close(to_si(100.0, "delta_degF"),
                                              500.0 / 9.0))
    chk("delta and absolute degF differ", not _close(
        to_si(100.0, "delta_degF"), to_si(100.0, "degF")))
    chk("delta_degC is identity", to_si(7.0, "delta_degC") == 7.0)

    # U-4 dimensional consistency of the derived units against the base
    # ones. This is the group that catches a mistyped digit: every
    # composite must equal the product of its parts.
    chk("Btu/hr-ft2-F = Btu/hr / (ft2 * delta_degF)", _close(
        to_si(1.0, "Btu/hr-ft2-F"),
        to_si(1.0, "Btu/hr") / (to_si(1.0, "ft2") * to_si(1.0, "delta_degF"))))
    chk("Btu/hr-ft-F = Btu/hr / (ft * delta_degF)", _close(
        to_si(1.0, "Btu/hr-ft-F"),
        to_si(1.0, "Btu/hr") / (to_si(1.0, "ft") * to_si(1.0, "delta_degF"))))
    chk("Btu/lbm-F = Btu / (lbm * delta_degF)", _close(
        to_si(1.0, "Btu/lbm-F"),
        to_si(1.0, "Btu") / (to_si(1.0, "lbm") * to_si(1.0, "delta_degF"))))
    chk("Btu/hr-F = Btu/hr / delta_degF", _close(
        to_si(1.0, "Btu/hr-F"),
        to_si(1.0, "Btu/hr") / to_si(1.0, "delta_degF")))
    chk("UA conductance = h * area", _close(
        to_si(1.0, "Btu/hr-F"),
        to_si(1.0, "Btu/hr-ft2-F") * to_si(1.0, "ft2")))
    chk("fouling resistance inverts h", _close(
        to_si(1.0, "hr-ft2-F/Btu") * to_si(1.0, "Btu/hr-ft2-F"), 1.0))
    chk("psi = lbf / in2", _close(to_si(1.0, "psi"),
                                  POUND * GRAVITY / 0.0254**2))
    chk("psf is psi/144", _close(to_si(144.0, "psf"), to_si(1.0, "psi")))
    chk("lbm/s-ft2 = lbm/s / ft2", _close(
        to_si(1.0, "lbm/s-ft2"),
        to_si(1.0, "lbm/s") / to_si(1.0, "ft2")))
    chk("ft2/ft3 = ft2 / ft3", _close(
        to_si(1.0, "ft2/ft3"), to_si(1.0, "ft2") / to_si(1.0, "ft3")))

    # U-5 known reference values, to catch a table that is internally
    # consistent but wrong. Loose tolerances: these are the values as
    # rounded in handbooks.
    chk("1 psi ~ 6894.76 Pa", _close(to_si(1.0, "psi"), 6894.757, 2e-6))
    chk("1 atm ~ 14.696 psi", _close(convert(1.0, "atm", "psi"), 14.6959, 1e-4))
    chk("1 Btu/hr ~ 0.29307 W", _close(to_si(1.0, "Btu/hr"), 0.293071, 1e-5))
    chk("1 hp ~ 745.7 W", _close(to_si(1.0, "hp"), 745.6999, 1e-6))
    chk("1 lbm/ft3 ~ 16.0185 kg/m3",
        _close(to_si(1.0, "lbm/ft3"), 16.01846, 1e-6))
    chk("1 Btu/lbm-F ~ 4186.8 J/kgK",
        _close(to_si(1.0, "Btu/lbm-F"), 4186.8, 1e-6))
    chk("1 Btu/hr-ft-F ~ 1.7307 W/mK",
        _close(to_si(1.0, "Btu/hr-ft-F"), 1.730735, 1e-6))
    chk("1 Btu/hr-ft2-F ~ 5.6783 W/m2K",
        _close(to_si(1.0, "Btu/hr-ft2-F"), 5.678263, 1e-6))
    chk("1 in H2O (4 C) ~ 249.08 Pa",
        _close(to_si(1.0, "inH2O_4C"), 249.08, 1e-4))
    chk("1 in Hg (0 C) ~ 3386.4 Pa",
        _close(to_si(1.0, "inHg_0C"), 3386.38, 1e-4))

    # U-6 the inH2O definitions really do differ enough to matter: the
    # gap is ~0.1 %, which is not nothing next to a 4.11 % pressure-drop
    # ratio. This test exists so nobody "simplifies" them into one entry.
    gap = abs(to_si(1.0, "inH2O_4C") / to_si(1.0, "inH2O_60F") - 1.0)
    chk("inH2O definitions differ by ~1e-3", 5e-4 < gap < 2e-3)

    # U-7 round trips and the dataset-leaf reader.
    for unit in ("in", "psia", "degF", "delta_degF", "lbm/s", "Btu/hr-ft2-F"):
        chk(f"round trip {unit}", _close(from_si(to_si(3.7, unit), unit), 3.7))
    chk("quantity() reads a leaf", _close(
        quantity({"value": 1.0, "unit": "in", "mark": "V", "src": "p.1"}),
        0.0254))

    # U-8 typed refusal, not guessing.
    for bad, why in (("inH2O", "ambiguous water column"),
                     ("F", "ambiguous Fahrenheit"),
                     ("furlong", "unknown")):
        try:
            to_si(1.0, bad)
            chk(f"refuses {bad!r} ({why})", False)
        except UnitError:
            chk(f"refuses {bad!r} ({why})", True)

    failed = [n for n, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\nunits.py: {len(checks) - len(failed)} OK / {len(checks)} checks")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(selftest())
