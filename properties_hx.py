"""QUASAR Phy-HX - thermophysical properties, pure NumPy.

Convention U3 is the reason this file exists: **CoolProp cannot be a
runtime dependency of the core**, because it is a compiled binary. So
every property the marching solver needs is built here from published
correlations and from kinetic theory, in NumPy alone, with each function
carrying its validity range and its provenance mark.

Everything is SI. Temperature is **kelvin** everywhere (convention U2);
no function in this file accepts degR, degC or degF - `validation/units.py`
is the only door those come through.

What is here, and where each piece comes from
---------------------------------------------

* **Dry air and combustion gas.** `cp(T, FAR)` is the function inherited
  from Phy-AT (CONVENTIONS section 8, "what IS inherited"). It is
  implemented in the **NASA Glenn 9-coefficient polynomial** form of
  McBride, Zehe & Gordon, *NASA/TP-2002-211556* (public domain), summed
  over the products of complete combustion of a C12H23 kerosene
  surrogate in dry air. The species coefficients reproduce the published
  specific heats to better than 0.1 %: dry air 1004.8 J/kg/K at 300 K,
  1141.0 at 1000 K, 1211.0 at 1500 K.

* **Krypton and helium-xenon of molecular weight 83.8.** These are the
  two working fluids of the HX-1 anchor, and criterion A7 is scored on
  the **effectiveness difference between them on the same hardware**.
  **CR-120816 and TM X-52844 do not print k, cp, mu or Pr for either
  fluid** - the F0.2 transcription records that as open item (2). They
  are therefore built here from **Chapman-Enskog kinetic theory** with
  Lennard-Jones parameters and the Neufeld collision integral, and
  mixed with Wilke (viscosity) and Wassiljewa / Mason-Saxena
  (conductivity). That construction is marked `[M]`, and the pure-gas
  values it produces are checked against published data in `selftest()`.

* **Helium at 3.5-7.0 MPa** (the HX-3 regime). The ideal-gas density is
  in error by up to 3 % there; the virial correction is applied and the
  size of it is reported rather than assumed negligible. See
  `helium()` and `HELIUM_REALGAS_NOTE`.

* **Water and water-glycol 50/50**, for the liquid side of a radiator or
  a heat sink.

* **Dow Corning 200 silicone fluid, 2 cSt** - the anchor's heat-sink
  liquid, named in CR-120816 Table 1 / TM X-52844 Table I. It ships as a
  clearly marked **placeholder**: the manufacturer's data sheet was not
  read, so every number in it is `[M]` or `[S]`.

Convention C6 in particular
---------------------------

The property *basis* is CASE DATA, not a global constant. HX-2 (NASA
MEMO 4-30-59E) evaluates `Re` and the heat-transfer group at the **film**
temperature but the friction density at the **bulk**; HX-3 (NISTIR 3959)
uses **bulk** throughout with a wall-to-film temperature-ratio
correction. Both are right in their own source. `property_basis()` is the
single place that resolves a basis string into an evaluation
temperature, so that no caller has to invent one.

Usage:
    python properties_hx.py       # self-test
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Sequence

import numpy as np

# --- universal constants -----------------------------------------------------

#: CODATA 2018, exact by the 2019 SI redefinition.
R_UNIVERSAL = 8.31446261815324          # J/(mol K)

#: Standard molar masses, g/mol (IUPAC 2021 conventional values).
M_N2 = 28.0134
M_O2 = 31.9988
M_AR = 39.948
M_CO2 = 44.0095
M_H2O = 18.01528
M_HE = 4.002602
M_KR = 83.798
M_XE = 131.293

#: Dry-air composition, MOLE fractions. Standard dry air (CIPM-2007 /
#: US Standard Atmosphere): the four species that matter to c_p. Their
#: molar-mass average is 28.9651 g/mol, the textbook value, which is the
#: cheapest available check that the fractions were typed correctly.
AIR_MOLE_FRACTIONS = {
    "N2": 0.780840,
    "O2": 0.209476,
    "Ar": 0.009365,
    "CO2": 0.000319,
}

#: Kerosene surrogate for the FAR mixing rule. C12H23 is the standard
#: Jet-A / JP-8 surrogate used across the gas-turbine literature, and it
#: is the one Phy-AT's cp(T, FAR) was written against. [S]
FUEL_FORMULA = (12, 23)                 # (carbon atoms, hydrogen atoms)
#: The fuel's molar mass is built from the SAME atomic masses the
#: product species carry (carbon from CO2 minus O2, hydrogen from H2O
#: minus half an O2) rather than from a separate table. Doing it the
#: other way leaves a 2e-5 mass-balance residual that looks like a
#: rounding error and is really two inconsistent atomic-mass tables;
#: this way `mass in = mass out` is exact and the self-test can assert
#: it to machine precision.
M_CARBON = M_CO2 - M_O2                 # g/mol, 12.0107
M_HYDROGEN = (M_H2O - 0.5 * M_O2) / 2.0  # g/mol, 1.00794
M_FUEL = 12 * M_CARBON + 23 * M_HYDROGEN  # g/mol, 167.311
#: Stoichiometric fuel-air ratio of C12H23 in dry air, by mass. [M]
#: derived from the same stoichiometry the mixing rule uses.
FAR_STOICHIOMETRIC = 0.06759


# --- the result type ---------------------------------------------------------


@dataclass(frozen=True)
class FluidState:
    """Properties of one fluid at one (T, p).

    Fields may be NumPy arrays: every correlation here is written with
    NumPy ufuncs so a whole marching mesh can be evaluated in one call.
    That is convention U4 - the cost counter of L1 is the number of
    property CALLS, not the number of cells.

    `in_range` is a single bool over the whole call (``np.all`` of the
    element-wise test). It is never an exception: convention C11 says an
    out-of-range evaluation is LABELLED and returned.
    """

    fluid: str
    temperature: float          # [K], the temperature it was EVALUATED at
    pressure: float             # [Pa]
    rho: float                  # [kg/m3]
    mu: float                   # [Pa s]
    k: float                    # [W/m K]
    cp: float                   # [J/kg K]
    prandtl: float              # [-]
    source: str                 # provenance, per convention M2
    in_range: bool = True
    notes: tuple[str, ...] = ()

    @property
    def nu(self):
        """Kinematic viscosity [m2/s]."""
        return self.mu / self.rho

    @property
    def alpha_thermal(self):
        """Thermal diffusivity [m2/s]."""
        return self.k / (self.rho * self.cp)

    def as_dict(self) -> dict:
        return {"fluid": self.fluid, "T": self.temperature,
                "p": self.pressure, "rho": self.rho, "mu": self.mu,
                "k": self.k, "cp": self.cp, "Pr": self.prandtl,
                "source": self.source, "in_range": self.in_range,
                "notes": list(self.notes)}


class PropertyRangeError(ValueError):
    """Raised only for a request that is not a state at all.

    Being OUTSIDE a correlation's validity box is not this: that is
    labelled and returned (C11). A negative absolute temperature is.
    """


def _check_state(t_k, p_pa) -> None:
    if np.any(np.asarray(t_k, dtype=float) <= 0.0):
        raise PropertyRangeError(
            "absolute temperature must be positive and in KELVIN "
            "(convention U2); a value <= 0 usually means degC or degF "
            "reached the core without going through validation/units.py")
    if np.any(np.asarray(p_pa, dtype=float) <= 0.0):
        raise PropertyRangeError("absolute pressure must be positive [Pa]")


def _within(x, lo, hi) -> bool:
    x = np.asarray(x, dtype=float)
    return bool(np.all((x >= lo) & (x <= hi)))


# --- NASA Glenn 9-coefficient polynomials ------------------------------------
# McBride, Zehe & Gordon, "NASA Glenn Coefficients for Calculating
# Thermodynamic Properties of Individual Species", NASA/TP-2002-211556
# (2002), US Government work, public domain.  Form:
#
#     Cp/R = a1 T^-2 + a2 T^-1 + a3 + a4 T + a5 T^2 + a6 T^3 + a7 T^4
#
# Two intervals per species, 200-1000 K and 1000-6000 K. The two
# branches agree to machine precision at 1000 K by construction; that
# continuity is asserted in selftest() rather than assumed, because a
# single mistyped digit in the high branch would show up there and
# nowhere else.  Mark [V] - read in the published database.

_NASA9: dict[str, tuple[Sequence[float], Sequence[float], float]] = {
    "N2": ((2.210371497e+04, -3.818461820e+02, 6.082738360e+00,
            -8.530914410e-03, 1.384646189e-05, -9.625793620e-09,
            2.519705809e-12),
           (5.877124060e+05, -2.239249073e+03, 6.066949220e+00,
            -6.139685500e-04, 1.491806679e-07, -1.923105485e-11,
            1.061954386e-15), M_N2),
    "O2": ((-3.425563420e+04, 4.847000970e+02, 1.119010961e+00,
            4.293889240e-03, -6.836300520e-07, -2.023372700e-09,
            1.039040018e-12),
           (-1.037939022e+06, 2.344830282e+03, 1.819732036e+00,
            1.267847582e-03, -2.188067988e-07, 2.053719572e-11,
            -8.193467050e-16), M_O2),
    "CO2": ((4.943650540e+04, -6.264116010e+02, 5.301725240e+00,
             2.503813816e-03, -2.127308728e-07, -7.689988780e-10,
             2.849677801e-13),
            (1.176962419e+05, -1.788791477e+03, 8.291523190e+00,
             -9.223156780e-05, 4.863676880e-09, -1.891053312e-12,
             6.330036590e-16), M_CO2),
    "H2O": ((-3.947960830e+04, 5.755731020e+02, 9.317826530e-01,
             7.222712860e-03, -7.342557370e-06, 4.955043490e-09,
             -1.336933246e-12),
            (1.034972096e+06, -2.412698562e+03, 4.646110780e+00,
             2.291998307e-03, -6.836830480e-07, 9.426468930e-11,
             -4.822380530e-15), M_H2O),
    # Argon is monatomic: Cp/R = 5/2 exactly, on both intervals.
    "Ar": ((0.0, 0.0, 2.5, 0.0, 0.0, 0.0, 0.0),
           (0.0, 0.0, 2.5, 0.0, 0.0, 0.0, 0.0), M_AR),
}

#: Validity of the polynomial set, kelvin. [V]
NASA9_T_MIN, NASA9_T_MAX = 200.0, 6000.0
NASA9_T_SPLIT = 1000.0


def _cp_over_r(species: str, t_k):
    """Cp/R of one species from the NASA Glenn polynomial."""
    lo, hi, _ = _NASA9[species]
    t = np.asarray(t_k, dtype=float)
    a = np.where(t < NASA9_T_SPLIT, 1.0, 0.0)
    out_lo = (lo[0] * t**-2 + lo[1] / t + lo[2] + lo[3] * t + lo[4] * t**2
              + lo[5] * t**3 + lo[6] * t**4)
    out_hi = (hi[0] * t**-2 + hi[1] / t + hi[2] + hi[3] * t + hi[4] * t**2
              + hi[5] * t**3 + hi[6] * t**4)
    return a * out_lo + (1.0 - a) * out_hi


def combustion_mole_numbers(far: float) -> dict[str, float]:
    """Moles of each product species per kilogram of DRY AIR.

    Complete combustion of the C12H23 surrogate: every carbon to CO2,
    every hydrogen to H2O, oxygen consumed accordingly. Nitrogen and
    argon ride through. `far` is the fuel-air ratio BY MASS, kg fuel per
    kg dry air.

    Above stoichiometric the mixture would be rich and this rule is
    wrong (there is no CO or unburnt fuel in it), so the caller is
    warned by the `in_range` flag of :func:`combustion_gas`, not by an
    exception.
    """
    m_air = sum(AIR_MOLE_FRACTIONS[s] * _NASA9[s][2]
                for s in AIR_MOLE_FRACTIONS)          # g per mol of air
    n = {s: AIR_MOLE_FRACTIONS[s] * 1000.0 / m_air
         for s in AIR_MOLE_FRACTIONS}                 # mol per kg air
    n_fuel = far * 1000.0 / M_FUEL                    # mol per kg air
    c_atoms, h_atoms = FUEL_FORMULA
    n["O2"] = n["O2"] - n_fuel * (c_atoms + h_atoms / 4.0)
    n["CO2"] = n["CO2"] + n_fuel * c_atoms
    n["H2O"] = n.get("H2O", 0.0) + n_fuel * (h_atoms / 2.0)
    return n


def cp_far(t_k, far: float = 0.0):
    """Specific heat of combustion gas [J/(kg K)] - the Phy-AT function.

    `far` is the fuel-air ratio by mass. `far = 0` is dry air, and the
    identity `cp_far(T, 0) == air_cp(T)` is asserted in the self-test:
    the two paths must not drift apart.

    Provenance: NASA Glenn polynomials `[V]`, C12H23 surrogate `[S]`,
    the mixing rule itself `[M]`.
    """
    n = combustion_mole_numbers(float(far))
    mass = sum(n[s] * _NASA9[s][2] for s in n) / 1000.0   # kg per kg air
    tot = sum(n[s] * _cp_over_r(s, t_k) for s in n) * R_UNIVERSAL
    return tot / mass


def molar_mass_far(far: float = 0.0) -> float:
    """Molar mass of the combustion products [kg/mol]."""
    n = combustion_mole_numbers(float(far))
    mass = sum(n[s] * _NASA9[s][2] for s in n) / 1000.0
    return mass / sum(n.values())


# --- transport properties of air ---------------------------------------------
# Sutherland's law for viscosity and the companion form for thermal
# conductivity, as printed in the US Standard Atmosphere 1976 and in
# every gas-dynamics text.  Mark [S]: equation-complete secondary.

SUTHERLAND_MU_C1 = 1.458e-6             # kg/(m s K^0.5)
SUTHERLAND_MU_S = 110.4                 # K
SUTHERLAND_K_C1 = 2.64638e-3            # W/(m K^0.5)
SUTHERLAND_K_S = 245.4                  # K
#: Validity of the two Sutherland fits for air, kelvin. [S]
AIR_T_MIN, AIR_T_MAX = 150.0, 1900.0


def air_viscosity(t_k):
    """Dynamic viscosity of dry air [Pa s], Sutherland. [S]"""
    t = np.asarray(t_k, dtype=float)
    return SUTHERLAND_MU_C1 * t**1.5 / (t + SUTHERLAND_MU_S)


def air_conductivity(t_k):
    """Thermal conductivity of dry air [W/(m K)]. [S]"""
    t = np.asarray(t_k, dtype=float)
    return SUTHERLAND_K_C1 * t**1.5 / (t + SUTHERLAND_K_S * 10.0**(-12.0 / t))


def air(t_k, p_pa) -> FluidState:
    """Dry air as an ideal gas with Sutherland transport.

    Validity 150-1900 K (Sutherland) and, for the ideal-gas density,
    pressures low enough that Z ~ 1: below about 5 MPa at ambient
    temperature the error is under 1 %.
    """
    _check_state(t_k, p_pa)
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_pa, dtype=float)
    m = molar_mass_far(0.0)
    rho = p * m / (R_UNIVERSAL * t)
    mu = air_viscosity(t)
    k = air_conductivity(t)
    cp = cp_far(t, 0.0)
    ok = _within(t, AIR_T_MIN, AIR_T_MAX) and _within(p, 1.0, 5.0e6)
    return FluidState(
        "air", t, p, rho, mu, k, cp, cp * mu / k,
        source=("NASA Glenn TP-2002-211556 cp [V]; Sutherland mu and k "
                "[S]; ideal gas density [M]"),
        in_range=ok,
        notes=() if ok else ("outside 150-1900 K or above 5 MPa",))


def combustion_gas(t_k, p_pa, far: float = 0.0) -> FluidState:
    """Combustion products of C12H23 in dry air at fuel-air ratio `far`.

    The transport properties are taken as air's. That is deliberate and
    it is declared: at the fuel-air ratios a recuperated microturbine
    runs (0.005-0.020) the products are >95 % air by mass, and the
    change in mu and k is under 2 %, well inside the +/-4 % the
    Sutherland fits themselves carry. It is `c_p` and the molar mass
    that move, and those are computed properly.
    """
    _check_state(t_k, p_pa)
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_pa, dtype=float)
    m = molar_mass_far(far)
    rho = p * m / (R_UNIVERSAL * t)
    mu = air_viscosity(t)
    k = air_conductivity(t)
    cp = cp_far(t, far)
    ok = (_within(t, AIR_T_MIN, AIR_T_MAX)
          and 0.0 <= float(far) <= FAR_STOICHIOMETRIC)
    notes: tuple[str, ...] = ()
    if float(far) > FAR_STOICHIOMETRIC:
        notes += ("FAR above stoichiometric: the lean complete-combustion "
                  "mixing rule does not apply",)
    if float(far) > 0.0:
        notes += ("transport properties are air's; declared error <2 % "
                  "for FAR <= 0.02",)
    return FluidState(
        f"combustion_gas(FAR={float(far):.4f})", t, p, rho, mu, k, cp,
        cp * mu / k,
        source=("NASA Glenn TP-2002-211556 cp [V]; C12H23 surrogate [S]; "
                "air transport [M]"),
        in_range=ok, notes=notes)


# --- Chapman-Enskog kinetic theory for the noble gases -----------------------
# The anchor pair. CR-120816 does NOT print k, cp, mu or Pr for krypton
# or for He-Xe 83.8 (F0.2 open item 2), so they are BUILT here and the
# construction is marked, not quoted.
#
#   mu = 2.6693e-6 sqrt(M T) / (sigma^2 Omega22)      [Pa s]
#
# with M in g/mol and sigma in angstrom, and Omega22 the reduced
# collision integral for viscosity from Neufeld, Janzen & Aziz (1972),
# J. Chem. Phys. 57:1100. For a MONATOMIC gas the Eucken relation is
# exact at first order:  k = (15/4) (R/M) mu,  which fixes Pr = 2/3.
#
# Lennard-Jones parameters: Hirschfelder, Curtiss & Bird, "Molecular
# Theory of Gases and Liquids" (1954), as tabulated in Poling, Prausnitz
# & O'Connell appendix B.  Mark [S].

NEUFELD_A, NEUFELD_B = 1.16145, 0.14874
NEUFELD_C, NEUFELD_D = 0.52487, 0.77320
NEUFELD_E, NEUFELD_F = 2.16178, 2.43787
#: Neufeld's own stated validity in reduced temperature. [S]
NEUFELD_TSTAR_MIN, NEUFELD_TSTAR_MAX = 0.3, 100.0

CHAPMAN_ENSKOG_MU = 2.6693e-6           # Pa s, with M in g/mol, sigma in A

#: (molar mass g/mol, sigma angstrom, eps/k_B kelvin). [S]
LENNARD_JONES: dict[str, tuple[float, float, float]] = {
    "He": (M_HE, 2.551, 10.22),
    "Ar": (M_AR, 3.418, 124.0),
    "Kr": (M_KR, 3.655, 178.9),
    "Xe": (M_XE, 4.047, 231.0),
}


def collision_integral_22(t_star):
    """Neufeld's Omega(2,2)* for viscosity and conductivity. [S]

    Note the trap: the Omega(1,1)* set (A = 1.06036, B = 0.15610, ...) is
    for DIFFUSION and gives viscosities about 9 % too high. The two sets
    are easy to confuse and the error is a clean bias, which is why the
    pure-gas values are checked against published data in the self-test
    rather than trusted.
    """
    ts = np.asarray(t_star, dtype=float)
    return (NEUFELD_A * ts**-NEUFELD_B
            + NEUFELD_C * np.exp(-NEUFELD_D * ts)
            + NEUFELD_E * np.exp(-NEUFELD_F * ts))


def monatomic_viscosity(t_k, species: str):
    """Chapman-Enskog first-order viscosity of a monatomic gas [Pa s]."""
    m, sigma, eps = LENNARD_JONES[species]
    t = np.asarray(t_k, dtype=float)
    return (CHAPMAN_ENSKOG_MU * np.sqrt(m * t)
            / (sigma**2 * collision_integral_22(t / eps)))


def monatomic_conductivity(mu, molar_mass_g):
    """Eucken for a monatomic gas: k = (15/4)(R/M) mu.  Pr = 2/3 exactly."""
    return 3.75 * (R_UNIVERSAL / (molar_mass_g / 1000.0)) * mu


def monatomic_cp(molar_mass_g):
    """c_p = (5/2) R / M.  Exact for any monatomic gas OR mixture."""
    return 2.5 * R_UNIVERSAL / (molar_mass_g / 1000.0)


def _wilke_phi(mu_i, mu_j, m_i, m_j):
    """Wilke's interaction parameter, also used as Mason-Saxena's A_ij."""
    return ((1.0 + np.sqrt(mu_i / mu_j) * (m_j / m_i) ** 0.25) ** 2
            / np.sqrt(8.0 * (1.0 + m_i / m_j)))


def _mix_binary(x1, mu1, mu2, k1, k2, m1, m2):
    """Wilke (mu) and Wassiljewa/Mason-Saxena (k) for a binary mixture."""
    x2 = 1.0 - x1
    p12 = _wilke_phi(mu1, mu2, m1, m2)
    p21 = _wilke_phi(mu2, mu1, m2, m1)
    d1 = x1 + x2 * p12
    d2 = x2 + x1 * p21
    mu = x1 * mu1 / d1 + x2 * mu2 / d2
    k = x1 * k1 / d1 + x2 * k2 / d2
    return mu, k


def krypton(t_k, p_pa) -> FluidState:
    """Krypton, the first HX-1 working fluid.

    Everything here is `[M]` - a construction from kinetic theory - and
    it must stay that way, because **neither anchor document prints a
    single krypton property**. What the self-test can and does check is
    the construction against published krypton data: 25.4 uPa s and
    0.00943 W/(m K) at 300 K, which it reproduces to better than 1 %.
    """
    _check_state(t_k, p_pa)
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_pa, dtype=float)
    mu = monatomic_viscosity(t, "Kr")
    k = monatomic_conductivity(mu, M_KR)
    cp = monatomic_cp(M_KR)
    rho = p * (M_KR / 1000.0) / (R_UNIVERSAL * t)
    ok = _within(t / LENNARD_JONES["Kr"][2],
                 NEUFELD_TSTAR_MIN, NEUFELD_TSTAR_MAX)
    return FluidState(
        "krypton", t, p, rho, mu, k, cp, cp * mu / k,
        source=("Chapman-Enskog + Neufeld Omega(2,2) with "
                "Hirschfelder LJ parameters [M]; CR-120816 prints no "
                "krypton properties"),
        in_range=ok,
        notes=("Pr = 2/3 exactly, by the monatomic Eucken relation",))


#: Helium mole fraction that makes a He-Xe binary weigh 83.8 g/mol -
#: **the molecular weight of krypton, chosen deliberately by the BHXU
#: designers** so that the two fluids differ in k and Pr but not in
#: molar mass. Derived, not read: x_He = (M_Xe - 83.8)/(M_Xe - M_He).
HEXE_TARGET_MOLAR_MASS = 83.8           # g/mol, [V] CR-120816 Table 1
X_HELIUM_IN_HEXE = (M_XE - HEXE_TARGET_MOLAR_MASS) / (M_XE - M_HE)


def helium_xenon_83_8(t_k, p_pa) -> FluidState:
    """Helium-xenon of molecular weight 83.8, the second HX-1 fluid.

    The point of the pair, and of criterion A7, is that **c_p is
    identical to krypton's** - both are monatomic and both weigh 83.8,
    so `c_p = (5/2)R/M` gives the same number to the last bit - while
    `k` is nearly three times larger and `Pr` is about a third. A model
    that carried a fitted constant instead of real `k` and `Pr` could
    not produce an effectiveness difference at all.

    **Declared uncertainty `[M]`.** Wassiljewa / Mason-Saxena is known
    to be least reliable exactly here, for mixtures of extreme mass
    disparity. Lindsay-Bromley, an independent mixing rule with the
    Sutherland constants in it, gives the same `k` to 0.1 % for this
    mixture (checked in the self-test), which bounds the *mixing-rule*
    spread but not the absolute error. Declare **+/-20 % on k for the
    mixture**, against ~1 % for the pure gases, and note that A7 is
    scored on the effectiveness DIFFERENCE, which the F0.2 report
    already requires ("Phy-HX supplies its own properties and the test
    is whether the difference comes out right, with the sign").
    """
    _check_state(t_k, p_pa)
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_pa, dtype=float)
    mu_he = monatomic_viscosity(t, "He")
    mu_xe = monatomic_viscosity(t, "Xe")
    k_he = monatomic_conductivity(mu_he, M_HE)
    k_xe = monatomic_conductivity(mu_xe, M_XE)
    mu, k = _mix_binary(X_HELIUM_IN_HEXE, mu_he, mu_xe, k_he, k_xe,
                        M_HE, M_XE)
    cp = monatomic_cp(HEXE_TARGET_MOLAR_MASS)
    rho = p * (HEXE_TARGET_MOLAR_MASS / 1000.0) / (R_UNIVERSAL * t)
    ok = (_within(t / LENNARD_JONES["He"][2],
                  NEUFELD_TSTAR_MIN, NEUFELD_TSTAR_MAX)
          and _within(t / LENNARD_JONES["Xe"][2],
                      NEUFELD_TSTAR_MIN, NEUFELD_TSTAR_MAX))
    return FluidState(
        "helium_xenon_83.8", t, p, rho, mu, k, cp, cp * mu / k,
        source=("Chapman-Enskog pure gases + Wilke (mu) + "
                "Wassiljewa/Mason-Saxena (k) [M]; CR-120816 prints no "
                "He-Xe properties"),
        in_range=ok,
        notes=("x_He = %.5f by mole" % X_HELIUM_IN_HEXE,
               "declared band +/-20 % on k (mixing rule, [M])"))


def _lindsay_bromley_a(mu_i, mu_j, m_i, m_j, t, s_i, s_j):
    """Lindsay-Bromley A_ij - the independent conductivity mixing rule."""
    s_ij = np.sqrt(s_i * s_j)
    inner = (mu_i / mu_j) * (m_j / m_i) ** 0.75 * (t + s_i) / (t + s_j)
    return 0.25 * (1.0 + np.sqrt(inner)) ** 2 * (t + s_ij) / (t + s_i)


def hexe_conductivity_lindsay_bromley(t_k):
    """Second opinion on the He-Xe conductivity. Used only as a check.

    Sutherland constants S = 1.5 T_boil: helium 4.22 K, xenon 165.05 K.
    """
    t = np.asarray(t_k, dtype=float)
    mu_he = monatomic_viscosity(t, "He")
    mu_xe = monatomic_viscosity(t, "Xe")
    k_he = monatomic_conductivity(mu_he, M_HE)
    k_xe = monatomic_conductivity(mu_xe, M_XE)
    s_he, s_xe = 1.5 * 4.22, 1.5 * 165.05
    a12 = _lindsay_bromley_a(mu_he, mu_xe, M_HE, M_XE, t, s_he, s_xe)
    a21 = _lindsay_bromley_a(mu_xe, mu_he, M_XE, M_HE, t, s_xe, s_he)
    x1 = X_HELIUM_IN_HEXE
    x2 = 1.0 - x1
    return x1 * k_he / (x1 + x2 * a12) + x2 * k_xe / (x2 + x1 * a21)


# --- helium, including the high-pressure question ----------------------------

#: Second virial coefficient of helium, m3/mol, as B = a + b/T. Fitted
#: to the published B(200 K) = 12.0 and B(600 K) = 11.0 cm3/mol. [M]
#: It is a two-point fit and it is labelled as one; its purpose is to
#: SIZE the real-gas correction, not to compete with an equation of
#: state.
HE_VIRIAL_A = 10.5e-6                   # m3/mol
HE_VIRIAL_B = 300.0e-6                  # m3 K/mol
HELIUM_T_MIN, HELIUM_T_MAX = 50.0, 1200.0

HELIUM_REALGAS_NOTE = (
    "HX-3 runs helium at 3.5-7.0 MPa. The compressibility factor there "
    "is Z = 1 + B p/(R T) = 1.016 at 3.5 MPa / 300 K and 1.032 at "
    "7.0 MPa / 300 K, falling to 1.013 at 7.0 MPa / 800 K. So the "
    "IDEAL-GAS DENSITY IS UP TO 3 % HIGH in the HX-3 box. That matters "
    "for the friction pressure drop (dp ~ 1/rho) and for the flow-"
    "acceleration term, and not at all for Re or for h. The transport "
    "properties are density-independent to under 0.5 % at 7 MPa, so "
    "they are left at their dilute-gas values. The virial correction is "
    "APPLIED to rho here rather than declared negligible.")


def helium(t_k, p_pa, ideal: bool = False) -> FluidState:
    """Helium, with the second-virial density correction applied.

    Pass ``ideal=True`` to get the uncorrected ideal-gas density; the
    self-test uses that path to measure the size of the correction
    rather than assert it from the docstring.
    """
    _check_state(t_k, p_pa)
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_pa, dtype=float)
    mu = monatomic_viscosity(t, "He")
    k = monatomic_conductivity(mu, M_HE)
    cp = monatomic_cp(M_HE)
    z = 1.0 if ideal else 1.0 + (HE_VIRIAL_A + HE_VIRIAL_B / t) * p \
        / (R_UNIVERSAL * t)
    rho = p * (M_HE / 1000.0) / (z * R_UNIVERSAL * t)
    ok = _within(t, HELIUM_T_MIN, HELIUM_T_MAX) and _within(p, 1.0, 2.0e7)
    return FluidState(
        "helium" + ("_ideal" if ideal else ""), t, p, rho, mu, k, cp,
        cp * mu / k,
        source=("Chapman-Enskog transport [M]; second-virial density "
                + ("DISABLED (ideal gas)" if ideal else "correction [M]")),
        in_range=ok,
        notes=(HELIUM_REALGAS_NOTE,) if not ideal else
        ("ideal-gas density: up to 3 % high in the HX-3 box",))


# --- liquids -----------------------------------------------------------------
# Water: Kell (1975) density, the Vogel-type viscosity of the IAPWS
# industrial formulation, a cubic conductivity and a quartic c_p fitted
# to the standard steam-table values. Liquid at 1 atm, 273-373 K.

WATER_T_MIN, WATER_T_MAX = 273.15, 373.15

#: Kell, J. Chem. Eng. Data 20:97 (1975). t in degC, rho in kg/m3. [S]
_KELL = (999.83952, 16.945176, -7.9870401e-3, -46.170461e-6,
         105.56302e-9, -280.54253e-12, 16.879850e-3)
#: c_p quartic in degC, least-squares over the steam-table values at
#: 0(10)100 degC. Maximum residual 1.5 J/(kg K), i.e. 0.035 %. [M]
_CP_WATER = (3.3653846153847e-06, -8.2418414918416e-04,
             7.9015442890445e-02, -3.0287937062938e+00, 4.2167405594406e+03)


def water(t_k, p_pa=101325.0) -> FluidState:
    """Liquid water at ~1 atm. Validity 273.15-373.15 K.

    Pressure enters only through `in_range`: over 0.1-10 MPa the liquid
    density moves by under 0.5 %, which is inside the band of the
    correlations themselves.
    """
    _check_state(t_k, p_pa)
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_pa, dtype=float)
    tc = t - 273.15
    a = _KELL
    rho = ((a[0] + a[1] * tc + a[2] * tc**2 + a[3] * tc**3 + a[4] * tc**4
            + a[5] * tc**5) / (1.0 + a[6] * tc))
    mu = 2.414e-5 * 10.0 ** (247.8 / (t - 140.0))
    k = (-0.869083936 + 0.00894880345 * t - 1.58366345e-5 * t**2
         + 7.97543259e-9 * t**3)
    cp = np.polyval(_CP_WATER, tc)
    ok = _within(t, WATER_T_MIN, WATER_T_MAX) and _within(p, 1.0e3, 1.0e7)
    return FluidState(
        "water", t, p, rho, mu, k, cp, cp * mu / k,
        source=("Kell 1975 rho [S]; Vogel-type mu [S]; cubic k [S]; "
                "quartic cp fitted to steam tables [M]"),
        in_range=ok,
        notes=("declared band: rho 0.01 %, mu 1 %, k 1.5 %, cp 0.05 %",))


#: Ethylene-glycol / water 50/50 BY VOLUME, the standard automotive
#: coolant. Values from the ASHRAE Handbook - Fundamentals secondary-
#: coolant tables, fitted here as low-order polynomials. Mark [S] for
#: the anchor values, [M] for the fits.
GLYCOL_T_MIN, GLYCOL_T_MAX = 238.15, 373.15


def water_glycol_50(t_k, p_pa=101325.0) -> FluidState:
    """50/50 ethylene glycol - water by volume, -35 to +100 degC.

    The viscosity is an Arrhenius fit; it is the property that moves
    most and it is the one that decides whether a radiator's liquid
    side is laminar. At -35 degC it is 25x its value at +100 degC, so a
    single "cold coolant" constant would be a large error.
    """
    _check_state(t_k, p_pa)
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_pa, dtype=float)
    tc = t - 273.15
    rho = 1089.0 - 0.42 * tc - 0.0025 * tc**2                    # [M] fit
    cp = 3283.0 + 3.60 * tc                                      # [M] fit
    k = 0.3780 + 8.85e-4 * tc - 2.0e-6 * tc**2                   # [M] fit
    #: Vogel form, not Arrhenius: over -20 to +100 degC a two-parameter
    #: Arrhenius fit is 60 % out at the cold end, because the activation
    #: energy of a glycol solution is itself temperature-dependent. The
    #: three-parameter Vogel fit holds the whole range to 0.9 %.
    mu = 4.7575e-5 * np.exp(667.43 / (t - 138.0))                # [M] fit
    ok = _within(t, GLYCOL_T_MIN, GLYCOL_T_MAX)
    return FluidState(
        "water_glycol_50_50", t, p, rho, mu, k, cp, cp * mu / k,
        source="ASHRAE secondary-coolant tables [S], polynomial fits [M]",
        in_range=ok,
        notes=("50/50 BY VOLUME; a mass-basis 50/50 is a different fluid",
               "declared band +/-3 % on rho/cp/k, +/-8 % on mu"))


#: Dow Corning 200 silicone fluid, 2 cSt - the BHXU heat-sink liquid,
#: named in CR-120816 Table 1 and TM X-52844 Table I ("Dow Corning 200,
#: 2 cSt at 25 degC"). Neither NASA document prints its properties and
#: the manufacturer data sheet has NOT been read.
DC200_T_MIN, DC200_T_MAX = 233.15, 423.15

DC200_PLACEHOLDER_WARNING = (
    "PLACEHOLDER. Dow Corning 200 fluid at 2 cSt is named by the anchor "
    "but NOT characterised by it, and the manufacturer data sheet has "
    "not been read. Every number in this function is [M] or [S]: "
    "rho(25 degC) = 873 kg/m3 and nu(25 degC) = 2.0 cSt are the grade "
    "designation itself [S]; cp = 1630 J/(kg K), k = 0.109 W/(m K), a "
    "cubic expansion coefficient of 1.09e-3 /K and a viscosity-"
    "temperature slope typical of low-viscosity polydimethylsiloxane "
    "are [M]. Any UA computed on the liquid side with this fluid "
    "inherits that, and criterion A2 must say so.")


def silicone_oil_dc200_2cst(t_k, p_pa=101325.0) -> FluidState:
    """Dow Corning 200, 2 cSt - PLACEHOLDER, see the warning above."""
    _check_state(t_k, p_pa)
    t = np.asarray(t_k, dtype=float)
    p = np.asarray(p_pa, dtype=float)
    tc = t - 273.15
    rho = 873.0 / (1.0 + 1.09e-3 * (tc - 25.0))          # [M]
    nu = 2.0e-6 * np.exp(700.0 * (1.0 / t - 1.0 / 298.15))   # [M] m2/s
    mu = rho * nu
    cp = 1630.0 + 1.8 * (tc - 25.0)                      # [M]
    k = 0.109 - 1.4e-4 * (tc - 25.0)                     # [M]
    ok = _within(t, DC200_T_MIN, DC200_T_MAX)
    return FluidState(
        "silicone_oil_DC200_2cSt", t, p, rho, mu, k, cp, cp * mu / k,
        source="PLACEHOLDER [M] - manufacturer data sheet NOT read",
        in_range=ok, notes=(DC200_PLACEHOLDER_WARNING,))


# --- the C6 basis resolver ---------------------------------------------------

#: The bases the case files may declare. `film` is the arithmetic mean
#: of bulk and wall; `wall` exists because some sources evaluate the
#: friction density there.
PROPERTY_BASES = ("bulk", "film", "wall")


def basis_temperature(t_bulk, t_wall, basis: str = "bulk"):
    """Resolve a declared basis into an evaluation temperature [K].

    Convention C6. There is deliberately **no default constant**
    anywhere else in Phy-HX: the basis is case data because two anchor
    sources use incompatible ones and both are right in their own
    source.
    """
    if basis == "bulk":
        return np.asarray(t_bulk, dtype=float)
    if basis == "film":
        return 0.5 * (np.asarray(t_bulk, dtype=float)
                      + np.asarray(t_wall, dtype=float))
    if basis == "wall":
        return np.asarray(t_wall, dtype=float)
    raise PropertyRangeError(
        f"unknown property basis {basis!r}; the case file must declare "
        f"one of {PROPERTY_BASES} (convention C6)")


def property_basis(fluid: str, t_bulk, t_wall, pressure,
                   basis: str = "bulk", **kwargs) -> FluidState:
    """Evaluate a named fluid on a declared basis (convention C6).

    This is the entry point the marching core uses. It carries the basis
    into the returned `notes`, so that a `FluidState` can never be
    mistaken for one evaluated on the other basis - which is precisely
    the mistake C6 exists to prevent, and the heat-exchanger analogue of
    the Phy-CT bug that section 0 of CONVENTIONS.md is named after.
    """
    if fluid not in FLUIDS:
        raise PropertyRangeError(
            f"unknown fluid {fluid!r}; known: {sorted(FLUIDS)}")
    t_eval = basis_temperature(t_bulk, t_wall, basis)
    state = FLUIDS[fluid](t_eval, pressure, **kwargs)
    return FluidState(
        state.fluid, state.temperature, state.pressure, state.rho,
        state.mu, state.k, state.cp, state.prandtl, state.source,
        state.in_range,
        state.notes + (f"property_basis={basis}",))


#: The registry. `property_basis` and the closures dispatch through it,
#: so adding a fluid is one line and the CLI can list what exists.
FLUIDS: dict[str, Callable[..., FluidState]] = {
    "air": air,
    "combustion_gas": combustion_gas,
    "krypton": krypton,
    "helium_xenon_83.8": helium_xenon_83_8,
    "helium": helium,
    "water": water,
    "water_glycol_50_50": water_glycol_50,
    "silicone_oil_DC200_2cSt": silicone_oil_dc200_2cst,
}


# --- self-test ---------------------------------------------------------------
# Grouped by what each group would catch. The published reference values
# are the point: a property module that is internally consistent and
# 9 % biased is exactly the failure this project is built to avoid.

def _rel(a, b) -> float:
    return abs(float(a) / float(b) - 1.0)


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name: str, ok: bool) -> None:
        checks.append((name, bool(ok)))

    # P1 - the NASA Glenn polynomials against published specific heats.
    # These are the numbers a mistyped coefficient would break.
    ref_air = {250: 1003.1, 300: 1004.8, 1000: 1141.0, 1500: 1211.0}
    worst = max(_rel(cp_far(t, 0.0), v) for t, v in ref_air.items())
    chk(f"P1 dry-air c_p matches the NASA Glenn database at 250-1500 K "
        f"(worst {100 * worst:.3f} %)", worst < 2e-3)

    m_air = molar_mass_far(0.0) * 1000.0
    chk(f"P1b the air composition weighs {m_air:.4f} g/mol "
        f"[the textbook 28.9647 - catches a mistyped mole fraction]",
        _rel(m_air, 28.9647) < 5e-5)

    # P1c - the two polynomial branches must meet at 1000 K. A wrong
    # digit in the high branch shows up here and nowhere else, because
    # every design point of this project sits on one side or the other.
    worst = 0.0
    for sp in _NASA9:
        lo = float(_cp_over_r(sp, 999.999999))
        hi = float(_cp_over_r(sp, 1000.000001))
        worst = max(worst, abs(hi / lo - 1.0))
    # 1e-7, not machine zero: the published coefficients are rounded to
    # ten significant figures, so the two branches meet to about 4e-9
    # and no tighter. Asserting machine zero here would be asserting a
    # property of our arithmetic, not of the database.
    chk(f"P1c the 200-1000 and 1000-6000 branches agree at the split "
        f"(worst {worst:.1e}, the rounding of the published "
        f"coefficients)", worst < 1e-7)

    # P2 - cp(T, FAR): the inherited Phy-AT function. Two properties
    # that a wrong stoichiometry breaks: FAR=0 must BE air, and adding
    # fuel must conserve mass.
    chk("P2 cp_far(T, 0) is exactly the dry-air c_p",
        all(abs(float(cp_far(t, 0.0)) - float(air(t, 1e5).cp)) < 1e-9
            for t in (300.0, 800.0, 1400.0)))
    mass = sum(combustion_mole_numbers(0.02)[s] * _NASA9[s][2]
               for s in combustion_mole_numbers(0.02)) / 1000.0
    chk(f"P2b burning FAR=0.02 conserves mass (1 + FAR = {mass:.6f})",
        abs(mass - 1.02) < 1e-9)
    chk("P2c c_p rises monotonically with FAR at fixed T",
        all(float(cp_far(1000.0, f)) < float(cp_far(1000.0, f + 0.005))
            for f in (0.0, 0.01, 0.02, 0.03)))
    # And by a size the gas tables agree with: ~1178 J/kgK at 1000 K,
    # FAR 0.02, against 1141 for pure air.
    chk(f"P2d combustion gas at FAR=0.02, 1000 K is "
        f"{float(cp_far(1000.0, 0.02)):.0f} J/kg/K [tables: ~1180]",
        _rel(cp_far(1000.0, 0.02), 1180.0) < 0.01)

    # P3 - THE GROUP THAT MATTERS FOR A7. Chapman-Enskog against
    # published pure-gas transport data at 300 K. Getting Neufeld's
    # Omega(1,1) set instead of Omega(2,2) biases every one of these by
    # about +9 %, which would look like a modelling choice rather than a
    # bug, so it is pinned here as absolute numbers.
    ref = {"He": (19.9e-6, 0.1553), "Ar": (22.7e-6, 0.01772),
           "Kr": (25.4e-6, 0.00943), "Xe": (23.0e-6, 0.00553)}
    worst_mu = worst_k = 0.0
    for sp, (mu_ref, k_ref) in ref.items():
        mu = monatomic_viscosity(300.0, sp)
        k = monatomic_conductivity(mu, LENNARD_JONES[sp][0])
        worst_mu = max(worst_mu, _rel(mu, mu_ref))
        worst_k = max(worst_k, _rel(k, k_ref))
    chk(f"P3 He/Ar/Kr/Xe viscosity at 300 K within "
        f"{100 * worst_mu:.1f} % of published", worst_mu < 0.02)
    chk(f"P3b He/Ar/Kr/Xe conductivity at 300 K within "
        f"{100 * worst_k:.1f} % of published", worst_k < 0.02)

    kr = krypton(300.0, 2.4e5)
    chk(f"P3c krypton Pr is exactly 2/3 ({float(kr.prandtl):.6f}) - "
        f"the monatomic Eucken relation, not a fit",
        abs(float(kr.prandtl) - 2.0 / 3.0) < 1e-12)

    # P4 - the A7 pair. This is the whole reason the property module
    # cannot be a table of constants.
    hexe = helium_xenon_83_8(300.0, 2.4e5)
    chk(f"P4 He-Xe is {100 * X_HELIUM_IN_HEXE:.2f} mol %% helium and "
        f"weighs exactly 83.8 g/mol",
        abs(X_HELIUM_IN_HEXE * M_HE
            + (1 - X_HELIUM_IN_HEXE) * M_XE - 83.8) < 1e-9)

    # P4b - THE FINDING. This check started as "cp differs between the
    # two fluids", which is what the HX-1 case file says, and it FAILED.
    # It fails because it cannot be true: for any monatomic gas OR
    # mixture c_p = (5/2)R/M exactly, so two monatomic fluids of equal
    # molecular weight have IDENTICAL c_p to the last bit. That is not a
    # defect of the model, it is the design of the experiment - it is
    # what makes the pair a clean test of k and Pr with the capacity
    # rate held fixed. So the check is inverted and kept.
    chk(f"P4b c_p(He-Xe 83.8) == c_p(krypton) to "
        f"{1e6 * _rel(hexe.cp, kr.cp):.1f} ppm "
        f"({float(hexe.cp):.4f} J/kg/K) - the only residual is that "
        f"83.8 is krypton's 83.798 rounded [see the report: the case "
        f"file's claim that the two fluids differ in c_p is wrong]",
        _rel(hexe.cp, kr.cp) < 5e-5)
    chk("P4b2 and set to krypton's exact molar mass they are identical "
        "to the last bit",
        abs(monatomic_cp(M_KR) - float(kr.cp)) < 1e-12)

    ratio_k = float(hexe.k) / float(kr.k)
    chk(f"P4c He-Xe conducts {ratio_k:.2f}x better than krypton at the "
        f"same molecular weight [the mechanism TM X-52844 names]",
        2.4 < ratio_k < 3.4)
    chk(f"P4d He-Xe Pr = {float(hexe.prandtl):.3f} against krypton's "
        f"0.667 - a real Pr, not a constant",
        0.15 < float(hexe.prandtl) < 0.35)
    # And the consequence, which is what A7 will actually be scored on:
    # at equal G and equal D_h, h scales as k * Pr^(1/3) / (k/cp/mu)...
    # i.e. as j * G * cp * Pr^(-2/3) with the SAME j when Re matches.
    re_ratio = float(kr.mu) / float(hexe.mu)
    h_ratio = ratio_k * (float(hexe.prandtl) / float(kr.prandtl)) ** (1 / 3)
    chk(f"P4e at equal mass velocity the two fluids sit at nearly the "
        f"same Re ({re_ratio:.3f}) but He-Xe gives {h_ratio:.2f}x the "
        f"heat-transfer coefficient - the right sign and the right size "
        f"for a 0.035-0.05 effectiveness step",
        0.90 < re_ratio < 1.10 and 1.5 < h_ratio < 2.6)

    # P4f - a second, independent mixing rule. Mason-Saxena and
    # Lindsay-Bromley are different closures with different physics in
    # them; if they agreed by construction this test would be worthless,
    # and if they disagreed by 2x the [M] mark would have to become [?].
    lb = float(hexe_conductivity_lindsay_bromley(300.0))
    chk(f"P4f Lindsay-Bromley agrees with Mason-Saxena on the He-Xe "
        f"conductivity to {100 * _rel(lb, hexe.k):.2f} % "
        f"[bounds the mixing-rule spread, not the absolute error]",
        _rel(lb, hexe.k) < 0.05)

    # P5 - helium at HX-3 pressures: measure the real-gas correction
    # rather than asserting it is small.
    dev = []
    for t in (300.0, 500.0, 800.0):
        for p in (3.5e6, 7.0e6):
            dev.append(_rel(helium(t, p, ideal=True).rho,
                            helium(t, p).rho))
    chk(f"P5 the ideal-gas helium density is {100 * max(dev):.1f} % high "
        f"at worst in the HX-3 box (3.5-7 MPa, 300-800 K) - applied, "
        f"not assumed away", 0.01 < max(dev) < 0.05)
    chk("P5b and it is negligible at 1 atm",
        _rel(helium(300.0, 101325.0, ideal=True).rho,
             helium(300.0, 101325.0).rho) < 1e-3)

    # P6 - liquids against handbook values.
    w20 = water(293.15)
    chk(f"P6 water at 20 degC: rho={float(w20.rho):.1f}, "
        f"mu={1e6 * float(w20.mu):.0f} uPa s, k={float(w20.k):.4f}, "
        f"cp={float(w20.cp):.0f}",
        _rel(w20.rho, 998.21) < 1e-4 and _rel(w20.mu, 1.002e-3) < 0.01
        and _rel(w20.k, 0.5984) < 0.015 and _rel(w20.cp, 4182.0) < 2e-3)
    chk(f"P6b water Pr at 20 degC is {float(w20.prandtl):.2f} "
        f"[handbook 7.0]", _rel(w20.prandtl, 7.0) < 0.03)
    w80 = water(353.15)
    chk("P6c water viscosity falls by ~3x from 20 to 80 degC",
        2.5 < float(w20.mu) / float(w80.mu) < 3.2)

    g = water_glycol_50(293.15)
    chk(f"P6d 50/50 glycol at 20 degC: rho={float(g.rho):.0f}, "
        f"cp={float(g.cp):.0f}, k={float(g.k):.3f}, "
        f"mu={1e3 * float(g.mu):.2f} mPa s",
        _rel(g.rho, 1079.0) < 0.02 and _rel(g.cp, 3355.0) < 0.03
        and _rel(g.k, 0.395) < 0.05 and _rel(g.mu, 3.5e-3) < 0.15)
    chk("P6e glycol viscosity rises steeply into the cold: "
        "mu(-35 C)/mu(100 C) > 15",
        float(water_glycol_50(238.15).mu)
        / float(water_glycol_50(373.15).mu) > 15.0)

    oil = silicone_oil_dc200_2cst(298.15)
    chk(f"P6f DC200 2 cSt reproduces its own GRADE at 25 degC "
        f"(nu = {1e6 * float(oil.nu):.3f} cSt, rho = "
        f"{float(oil.rho):.0f} kg/m3) - the only two numbers in it that "
        f"are not [M]",
        _rel(oil.nu, 2.0e-6) < 1e-9 and _rel(oil.rho, 873.0) < 1e-9)
    chk("P6g the DC200 placeholder says so, loudly, in its source field",
        "PLACEHOLDER" in oil.source and "not been read" in oil.notes[0]
        and oil.in_range is True)

    # P7 - the C6 basis resolver. The wrong basis is a silent error, so
    # the resolver must refuse an unknown one and must LABEL the one it
    # used.
    st_bulk = property_basis("air", 400.0, 800.0, 1e5, "bulk")
    st_film = property_basis("air", 400.0, 800.0, 1e5, "film")
    st_wall = property_basis("air", 400.0, 800.0, 1e5, "wall")
    chk("P7 film basis evaluates at the mean of bulk and wall",
        abs(float(st_film.temperature) - 600.0) < 1e-12
        and abs(float(st_bulk.temperature) - 400.0) < 1e-12
        and abs(float(st_wall.temperature) - 800.0) < 1e-12)
    chk("P7b every state carries the basis it was evaluated on",
        "property_basis=film" in st_film.notes
        and "property_basis=bulk" in st_bulk.notes)
    spread = _rel(st_film.mu, st_bulk.mu)
    chk(f"P7c and the choice is worth {100 * spread:.0f} % in viscosity "
        f"over a 400 K wall-to-bulk gap - which is why C6 forbids a "
        f"global constant", spread > 0.25)
    try:
        basis_temperature(400.0, 800.0, "whatever")
        chk("P7d an unknown basis is refused, not defaulted", False)
    except PropertyRangeError:
        chk("P7d an unknown basis is refused, not defaulted", True)

    # P8 - honest failure. Outside the box is LABELLED (C11); a
    # non-state is refused (invariant 3).
    chk("P8 out-of-range is labelled, not raised",
        air(2500.0, 1e5).in_range is False
        and water(500.0).in_range is False
        and float(air(2500.0, 1e5).cp) > 0.0)
    for bad in ((-5.0, 1e5), (300.0, -1.0), (0.0, 1e5)):
        try:
            air(*bad)
            chk(f"P8b a non-state {bad} is refused", False)
            break
        except PropertyRangeError:
            pass
    else:
        chk("P8b a non-state (T<=0 or p<=0) is refused", True)

    # P9 - vectorisation. Convention U4 budgets on property CALLS, so a
    # scalar-only property module would be an architectural defect, not
    # a performance one.
    t = np.linspace(300.0, 900.0, 51)
    vec = air(t, 2.4e5)
    scal = [float(air(float(x), 2.4e5).rho) for x in t[::10]]
    chk("P9 every fluid evaluates on a NumPy array in one call",
        np.shape(vec.rho) == (51,)
        and max(abs(float(vec.rho[i * 10]) - scal[i])
                for i in range(6)) < 1e-12)
    chk("P9b the registry exposes all eight fluids",
        len(FLUIDS) == 8 and "krypton" in FLUIDS
        and "helium_xenon_83.8" in FLUIDS)

    # P10 - no compiled dependency anywhere in the import path (U3).
    import sys
    banned = {"CoolProp", "scipy", "iapws", "psychrolib", "ht", "fluids"}
    present = banned & set(sys.modules)
    chk(f"P10 U3: importing properties_hx pulls in no compiled or "
        f"optional property library {sorted(present) or ''}", not present)

    failed = [n for n, ok in checks if not ok]
    for name, ok in checks:
        print(f"  [{'OK ' if ok else 'FAIL'}] {name}")
    print(f"\nproperties_hx.py: {len(checks) - len(failed)} OK / "
          f"{len(checks)} checks")
    return 1 if failed else 0


if __name__ == "__main__":
    import sys
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(selftest())
