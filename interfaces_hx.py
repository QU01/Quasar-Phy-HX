"""QUASAR Phy-HX - the interfaces every layer codes against.

This module exists so that the core, the closures, the properties and the
structural check can be written independently without drifting apart. It
holds types and protocols only: **no physics, no correlations, no
constants**. If something here needs a number, it belongs somewhere else.

The two decisions frozen in these shapes come from report 04, and both
overrule what the mandate originally assumed:

  * **The core is an enthalpy marcher, not an eps-NTU engine.** eps-NTU
    is the single-segment, constant-property degenerate case, and it is
    the oracle (V-HX-0) rather than the machinery. A global eps-NTU
    cannot see an internal pinch, and an internal pinch is the thing
    that separates a feasible design from an impossible one.

  * **A closure is asked for `(h, dp/dz)` at a local state, not for
    `j(Re), f(Re)`.** The j/f route is one implementation of a closure -
    the usual one for a dry single-phase surface - but j and f are not
    defined during boiling or condensation, so freezing them into the
    interface would have forced a rewrite at the first evaporator.

Everything is SI. Nothing here converts units: the case files carry
their own, and `validation/units.py` is the only door they come through.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Protocol, runtime_checkable

# --- geometry ----------------------------------------------------------------


@dataclass(frozen=True)
class SurfaceGeometry:
    """One side's surface, as the closures and the marcher need it.

    `d_h`, `sigma` and `beta` are not independent: `d_h = 4*sigma/beta`
    (convention C5b). They are carried together anyway because sources
    publish different pairs, and the identity is asserted rather than
    assumed.
    """

    name: str
    d_h: float               # hydraulic diameter [m], with ITS definition
    d_h_definition: str      # e.g. "Manglik-Bergles offset-strip"
    sigma: float             # free-flow / frontal, on the CORE basis
    beta: float              # heat-transfer area / total volume [m2/m3]
    area_htx: float          # total heat-transfer area of this side [m2]
    area_flow: float         # minimum free-flow area [m2]
    area_frontal: float      # frontal area seen by this stream [m2]
    length_flow: float       # flow length [m]
    fin_efficiency: float = 1.0     # eta_0, a DECLARED parameter (C8)
    wall_thickness: float = 0.0     # separating wall [m]
    wall_conductivity: float = 0.0  # [W/m K]
    #: Free-form geometric parameters a closure may need (louver pitch,
    #: offset length, tube pitch ratios...). Keys are closure-specific
    #: and each closure documents the ones it reads.
    extra: dict = field(default_factory=dict)

    def mass_velocity(self, m_dot: float) -> float:
        """G = mdot / A_c, on the MINIMUM free-flow area (convention C5)."""
        return m_dot / self.area_flow


# --- local thermodynamic state -----------------------------------------------


@dataclass(frozen=True)
class LocalState:
    """The state a closure is evaluated at, on one side, in one segment.

    `quality` is NaN for single phase. Property values are supplied by
    the caller rather than looked up here, because the property basis is
    CASE DATA (convention C6): two anchor sources use incompatible bases
    and both are right in their own source.
    """

    fluid: str
    m_dot: float             # [kg/s] on this side
    pressure: float          # [Pa]
    temperature: float       # [K], bulk unless the basis says otherwise
    wall_temperature: float  # [K]
    quality: float           # [-] vapour quality, NaN if single phase
    rho: float               # [kg/m3]
    mu: float                # [Pa s]
    k: float                 # [W/m K]
    cp: float                # [J/kg K]
    prandtl: float           # [-]
    property_basis: str = "bulk"   # "bulk" | "film" | source-specific


# --- what a closure returns --------------------------------------------------


@dataclass(frozen=True)
class ClosureResult:
    """Heat-transfer coefficient and friction gradient at a local state.

    `in_range` is False when the state sits outside the correlation's
    validity box. That is NOT an error: convention C11 says an
    out-of-range evaluation is LABELLED and returned, never rejected,
    so that a design near a boundary degrades visibly instead of
    disappearing.
    """

    h_conv: float            # [W/m2 K], referred to area_htx of the side
    dpdz_friction: float     # [Pa/m], positive is a loss
    source: str              # the correlation, by name and year
    in_range: bool = True
    #: Multiplicative correction hooks, initialised to unity and only
    #: moved by the calibration flywheel (convention K2).
    hook_h: float = 1.0
    hook_f: float = 1.0
    notes: tuple[str, ...] = ()


@runtime_checkable
class Closure(Protocol):
    """A side closure: local state and geometry in, (h, dp/dz) out."""

    name: str

    def evaluate(self, state: LocalState,
                 geom: SurfaceGeometry) -> ClosureResult:
        ...


# --- pressure drop, always broken down ---------------------------------------


@dataclass(frozen=True)
class PressureDrop:
    """The four terms, plus the blocks outside the core.

    Never collapsed into a single number in the report: 41.1 % of the
    anchor's pressure drop is outside the core, and criterion A5 exists
    so that a model cannot hit the total with a 3.5 % core and zero
    manifolds (convention C7).
    """

    entrance: float = 0.0    # [Pa], Kc
    core_friction: float = 0.0
    acceleration: float = 0.0
    exit: float = 0.0        # [Pa], Ke (may be a recovery, i.e. negative)
    headers: float = 0.0
    ducts: float = 0.0

    @property
    def total(self) -> float:
        return (self.entrance + self.core_friction + self.acceleration
                + self.exit + self.headers + self.ducts)

    @property
    def non_core_fraction(self) -> float:
        tot = self.total
        return 0.0 if tot == 0.0 else 1.0 - self.core_friction / tot

    def as_dict(self) -> dict:
        return {"entrance": self.entrance, "core_friction": self.core_friction,
                "acceleration": self.acceleration, "exit": self.exit,
                "headers": self.headers, "ducts": self.ducts,
                "total": self.total}


# --- what the core returns ---------------------------------------------------


@dataclass(frozen=True)
class Segment:
    """One marching segment, kept so the pinch can be pointed at."""

    index: int
    t_hot_in: float
    t_hot_out: float
    t_cold_in: float
    t_cold_out: float
    duty: float              # [W]
    ua: float                # [W/K]
    delta_t_min: float       # [K] approach inside this segment


@dataclass(frozen=True)
class ExchangerResult:
    """The outcome of a rating pass.

    `ua` is the primary magnitude and `effectiveness` is derived and for
    reporting only (convention T1): at the NTU this project lives at, a
    14 % error in UA moves effectiveness by under a point.
    """

    ua: float                # [W/K]
    duty: float              # [W]
    t_hot_out: float
    t_cold_out: float
    effectiveness: float     # derived, reporting only
    ntu: float
    c_star: float
    dp_hot: PressureDrop
    dp_cold: PressureDrop
    segments: tuple[Segment, ...]
    pinch: float             # [K] smallest approach anywhere INSIDE
    converged: bool
    iterations: int
    #: Every degradation taken, named. Silent degradation is a defect of
    #: the same severity as a wrong number (convention M2).
    provenance: tuple[str, ...] = ()

    @property
    def ineffectiveness(self) -> float:
        """1 - eps: the magnitude uncertainty is reported on (T2)."""
        return 1.0 - self.effectiveness


# --- typed failures ----------------------------------------------------------


class PhyHXError(Exception):
    """Base of the typed failures. Honest failure, invariant 3."""


class InfeasibleDesign(PhyHXError):
    """Physically impossible, not numerically difficult.

    A temperature cross inside the core is the archetype: it is a design
    answer, so it is raised with the location, never averaged away
    (convention T7).
    """

    def __init__(self, message: str, *, where: str = "", value: float = 0.0):
        super().__init__(message)
        self.where = where
        self.value = value


class NotConverged(PhyHXError):
    """The solver ran out of iterations. Reported, never papered over."""


class ContractError(PhyHXError):
    """The inputs violate a frozen convention, e.g. hot colder than cold."""
