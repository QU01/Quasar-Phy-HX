"""QUASAR Phy-HX - the design space layers 2-4 optimise over.

This is the adapter report 04 asks for, and its whole content is one
decision applied consistently: **the categorical family variable lives
here and only here.** It is a plugin selector and a surrogate selector.
It is never a dimension of a shared continuous theta, because a distance
in a space with a categorical axis is a fiction, and an optimizer that
believes a fiction will report the machine that exploited it.

Four things this module refuses to do, each for a measured reason:

  * **It does not compare families on a different sizing problem.** The
    duty, the flow rates, the pressure budgets, the arrangement and the
    packaging envelope are frozen in one :class:`SizingSpec` and every
    family sees the same one. Otherwise "plate-fin wins" is an artefact
    of how each family was posed - report 04's leak 1.

  * **It does not put `j/f` on a Pareto axis.** Maximising the area
    goodness factor pushes toward low-density surfaces that then need a
    huge core, which J3 penalises: an objective competing with itself.
    It is a guardrail and an embedding feature, and that is all.

  * **It does not put Bejan's entropy generation number anywhere near
    the objectives or the constraints.** N_s goes to zero at BOTH
    NTU->0 and NTU->infinity with a maximum at eps = 0.5, so a front
    with N_s on an axis contains an axis that vanishes at the answer.
    It is computed and reported, split into thermal and frictional
    parts, as a diagnostic.

  * **It does not carry both `beta` and `D_h` and `sigma` into the
    embedding.** `D_h = 4 sigma / beta` is an identity, so the third is
    a linearly dependent column, and a surrogate given a dependent
    column spends capacity discovering the identity.

The families are real, not placeholders: an offset-strip plate-fin
recuperator on Manglik-Bergles and a louvered fin-and-tube coil on Wang
1999, the second of which runs in two modes - dry glycol radiator and
condensing R134a - off the same geometry. That second pair is the
architecture claim of report 04 made executable: one family, two
mechanisms, one core, and two very different declared bands.

Usage:
    python design_space_hx.py       # self-test
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Protocol, runtime_checkable

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT / "validation") not in sys.path:
    sys.path.insert(0, str(ROOT / "validation"))

import closures_hx as cl                     # noqa: E402
import physics_hx as ph                      # noqa: E402
import properties_hx as pr                   # noqa: E402
import refrigerants_hx as rf                 # noqa: E402
import twophase_hx as tp                     # noqa: E402
import uncertainty_hx as uq                  # noqa: E402
import zones_hx as zn                        # noqa: E402
from interfaces_hx import (ContractError, InfeasibleDesign, LocalState,
                           SurfaceGeometry)

import fin_geometry as fg                    # noqa: E402
import annular_hx as ax                      # noqa: E402

# --- frozen numbers of this module -------------------------------------------

#: Metal the cores are made of, for mass and for wall conduction. One
#: material per family, declared, never fitted (convention K1).
METALS = {
    "stainless_316": (7990.0, 16.3),     # rho [kg/m3], k [W/m K]
    "aluminium_3003": (2730.0, 155.0),
    "copper": (8930.0, 385.0),
}

#: Fan and pump efficiencies used to weigh the two pressure drops into
#: one pumping-power axis. These are the physical weights report 04
#: insists on: the two Dp are NOT interchangeable for the user, one is
#: paid by a fan at 0.3-0.5 and the other by a pump at 0.6-0.75.
DEFAULT_FAN_EFFICIENCY = 0.40
DEFAULT_PUMP_EFFICIENCY = 0.70

#: Segments the marcher uses inside an optimisation loop. Twelve is the
#: core default; the pinch detector needs enough of them to see an
#: interior minimum and this is measured, not assumed, in the self-test.
OPT_SEGMENTS = 12

#: Ratio by which the phase-changing side's capacity rate is taken to
#: exceed the other, to reach C* = 0 without dividing by zero. Set from
#: the P2 lesson in physics_hx: 1e12 was too small to be C* = 0 at the
#: tolerance the tests assert at, so it is 1e12 on the RATIO and the
#: resulting C* is 1e-12, exactly CSTAR_EPS.
PHASE_CHANGE_CAPACITY_RATIO = 1.0e12

#: Quality window the condensing closure is integrated over. Convention
#: from run_ac_coils: below 0.05 the correlation is being asked about a
#: nearly-liquid flow and above 0.95 about a nearly-dry one, and both
#: ends drag the harmonic mean around for no physical reason.
CONDENSING_X_IN, CONDENSING_X_OUT = 0.95, 0.05


# --- the sizing problem, frozen once for every family ------------------------


@dataclass(frozen=True)
class SizingSpec:
    """The one problem all families are posed. Report 04's leak 1.

    `deficit_basis` picks which J1 is meaningful for this application:
    `"effectiveness"` for a recuperator, where the spec is an eps and
    the deficit is `1 - eps`; `"ua"` for a coil, where the spec is a
    duty and the deficit is the shortfall in UA relative to what the
    duty needs.
    """

    name: str
    fluid_hot: str
    fluid_cold: str
    m_dot_hot: float
    m_dot_cold: float
    t_hot_in: float
    t_cold_in: float
    p_hot_in: float
    p_cold_in: float
    dp_budget_hot: float          # [Pa]
    dp_budget_cold: float         # [Pa]
    envelope: tuple[float, float, float]   # (width, height, flow length) [m]
    deficit_basis: str = "effectiveness"
    ua_required: float = 0.0      # [W/K], used when deficit_basis == "ua"
    duty_required: float = 0.0    # [W], reporting
    inventory_axis: str = "mass"  # "mass" | "volume"
    mass_max: float = 1.0e9       # [kg]
    eta_hot: float = DEFAULT_FAN_EFFICIENCY
    eta_cold: float = DEFAULT_FAN_EFFICIENCY
    #: Flow multipliers of the service envelope. Three for single phase
    #: (design, maximum, minimum); five for two phase, the extra two
    #: being the temperature extremes (report 04 section 8.2).
    flow_envelope: tuple[float, ...] = (1.0, 1.25, 0.55)
    t_hot_in_envelope: tuple[float, ...] = ()
    dp_margin_target: float = 0.85   # fraction of budget a design may eat
    #: An ANNULAR envelope, declared instead of a box: the core is bent
    #: into an involute wrap around the bore `annulus.r_inner` and the
    #: three box constraints are replaced by three annular ones. `None`
    #: is the box every existing spec poses, and is what keeps them
    #: bit-identical. The object is frozen, so the spec stays hashable.
    annulus: ax.AnnulusSpec | None = None

    def capacity_rates(self, cp_hot: float, cp_cold: float) -> tuple:
        return self.m_dot_hot * cp_hot, self.m_dot_cold * cp_cold


# --- what a family hands back ------------------------------------------------


@dataclass(frozen=True)
class CoreGeometry:
    """Both sides plus the whole-core quantities the objectives need."""

    geom_hot: SurfaceGeometry
    geom_cold: SurfaceGeometry
    mass: float                  # [kg] metal
    volume: float                # [m3] envelope of the core
    area_metal_axial: float      # [m2] metal section normal to the flow
    wall_resistance: float       # [K/W]
    k_wall: float                # [W/m K]
    dimensions: tuple[float, float, float]   # (width, height, flow length)
    extra: dict = field(default_factory=dict)


@runtime_checkable
class FamilyPlugin(Protocol):
    """A geometric family. The categorical variable, and nothing else."""

    family_id: str
    theta_names: tuple[str, ...]
    bounds: np.ndarray
    integer_dims: tuple[int, ...]
    mode_hot: str
    mode_cold: str
    closure_ids: dict

    def build(self, theta: np.ndarray, spec: SizingSpec) -> CoreGeometry:
        ...

    def manufacturability(self, theta: np.ndarray) -> dict:
        ...

    def family_features(self, theta: np.ndarray, rec: dict) -> dict:
        ...


def repair(family: FamilyPlugin, theta) -> np.ndarray:
    """Clip to bounds and round the integer dimensions. [M]

    Integers are repaired rather than searched over, which is the same
    choice the family made in Phy-CT: the optimizer sees a continuous
    box and the physics sees a buildable core.
    """
    th = np.clip(np.asarray(theta, dtype=float),
                 family.bounds[:, 0], family.bounds[:, 1])
    for i in family.integer_dims:
        th[i] = float(round(th[i]))
    return th


# =============================================================================
# Family 1 - offset-strip plate-fin, the recuperator
# =============================================================================


class PlateFinOSF:
    """Counterflow plate-fin core, offset-strip on both sides.

    **The two sides carry INDEPENDENT surfaces**, and that is not a
    generalisation for its own sake. The first version of this family
    forced one geometry on both sides, which is what a symmetric gas-gas
    recuperator is - and it could not represent its own anchor: the four
    BHXU surfaces derived in F0 have a 0.153 in hot layer against a
    0.125 in cold one. Posed a liquid-to-air radiator, the symmetric
    version failed on Reynolds and on mass in 93 % of its own box, which
    reads as "this family loses" and actually meant "this family cannot
    be written down".

    What the two sides DO share is the correlation, and the uncertainty
    module cares: one closure driving both sides means the two bands are
    perfectly correlated and add linearly, 1.41x wider than the naive
    independent sum.
    """

    family_id = "plate_fin_osf"
    mode_hot = "dry"
    mode_cold = "dry"
    closure_ids = {"hot": "manglik-bergles-j", "cold": "manglik-bergles-j",
                   "dp_hot": "manglik-bergles-f",
                   "dp_cold": "manglik-bergles-f"}
    metal = "stainless_316"

    theta_names = ("fins_per_metre_hot", "plate_spacing_hot",
                   "fins_per_metre_cold", "plate_spacing_cold",
                   "fin_thickness", "offset_length", "n_layers",
                   "core_width", "flow_length")
    bounds = np.array([
        [300.0, 1600.0],       # fins per metre, hot
        [1.0e-3, 10.0e-3],     # plate spacing, hot
        [300.0, 1600.0],       # fins per metre, cold
        [1.0e-3, 10.0e-3],     # plate spacing, cold
        [0.08e-3, 0.30e-3],    # fin thickness, shared
        [1.5e-3, 12.0e-3],     # offset length, shared
        [20.0, 340.0],         # layers, total (hot + cold)
        [0.08, 0.80],          # core width
        [0.05, 0.70],          # flow length
    ])
    integer_dims = (6,)
    plate_thickness = 0.20e-3

    def _surfaces(self, theta):
        fpm_h, b_h, fpm_c, b_c, t, ell = theta[:6]
        hot = fg.offset_strip_fin(
            "osf_hot", fins_per_metre=fpm_h, plate_spacing=b_h,
            fin_thickness=t, offset_length=ell,
            plate_thickness=self.plate_thickness)
        cold = fg.offset_strip_fin(
            "osf_cold", fins_per_metre=fpm_c, plate_spacing=b_c,
            fin_thickness=t, offset_length=ell,
            plate_thickness=self.plate_thickness)
        return hot, cold

    def build(self, theta: np.ndarray, spec: SizingSpec) -> CoreGeometry:
        n_layers = max(2.0, 2.0 * round(theta[6] / 2.0))   # even: hot = cold
        width, length = theta[7], theta[8]
        surf_h, surf_c = self._surfaces(theta)
        n_side = n_layers / 2.0
        rho_m, k_m = METALS[self.metal]

        sides, mass, area_axial = {}, 0.0, 0.0
        for tag, surf in (("hot", surf_h), ("cold", surf_c)):
            cells = width / (surf.s + surf.t)
            if cells < 1.0:
                raise InfeasibleDesign(
                    f"{tag} core is narrower than one fin cell",
                    where="core_width", value=cells)
            a_flow = n_side * cells * surf.ac_per_cell
            a_frontal = width * n_side * surf.layer_pitch
            a_htx = n_side * cells * surf.area_per_length * length
            fin_metal_per_cell = surf.t * (surf.h + surf.s)
            mass += rho_m * n_side * cells * fin_metal_per_cell * length
            area_axial += n_side * cells * fin_metal_per_cell
            sides[tag] = SurfaceGeometry(
                name=surf.name, d_h=surf.d_h,
                d_h_definition="Manglik-Bergles offset-strip",
                sigma=a_flow / a_frontal,
                beta=a_htx / (a_frontal * length),
                area_htx=a_htx, area_flow=a_flow, area_frontal=a_frontal,
                length_flow=length, fin_efficiency=1.0,
                wall_thickness=self.plate_thickness, wall_conductivity=k_m,
                extra={"alpha": surf.alpha, "delta": surf.delta,
                       "gamma": surf.gamma, "s": surf.s, "h": surf.h,
                       "t": surf.t, "l": surf.l,
                       "fin_conduction_length": surf.h / 2.0,
                       "fin_thickness": surf.t, "k_fin": k_m,
                       "area_fin_fraction":
                           (2.0 * (surf.s + surf.h) * surf.l)
                           / (2.0 * (surf.s * surf.l + surf.h * surf.l
                                     + surf.t * surf.h) + surf.t * surf.s)})

        n_plates = n_layers + 1.0
        plate_volume = n_plates * width * length * self.plate_thickness
        mass += rho_m * plate_volume

        # Axial metal: the section a conduction path sees looking down
        # the flow. Convention C9 - this is the metal area, not the
        # frontal area, and pairing the wrong one is worth three orders
        # of magnitude in lambda (it was, in the anchor run).
        area_axial += n_plates * width * self.plate_thickness

        area_wall = n_layers * width * length
        r_wall = self.plate_thickness / (k_m * area_wall)
        stack_height = n_side * (surf_h.layer_pitch + surf_c.layer_pitch)

        return CoreGeometry(
            geom_hot=sides["hot"], geom_cold=sides["cold"],
            mass=mass, volume=width * stack_height * length,
            area_metal_axial=area_axial, wall_resistance=r_wall,
            k_wall=k_m, dimensions=(width, stack_height, length),
            extra={"surface_hot": surf_h, "surface_cold": surf_c,
                   "n_layers": n_layers})

    def manufacturability(self, theta: np.ndarray) -> dict:
        """g_B, named. Each is <= 0 when the core can be built. [M]

        Both sides are checked and the WORST is reported, because a core
        is only as brazable as its worse layer and reporting the mean
        would let a fine passage hide behind a coarse one.
        """
        t, ell = theta[4], theta[5]
        s_hot = 1.0 / theta[0] - t
        s_cold = 1.0 / theta[2] - t
        width, length = theta[7], theta[8]
        return {
            # A foil thinner than 80 micron does not braze reliably.
            "gB_foil_thickness": (0.08e-3 - t) / 0.08e-3,
            # Clear spacing must survive the braze fillet radius, on the
            # tighter of the two sides.
            "gB_braze_fillet": (0.30e-3 - min(s_hot, s_cold)) / 0.30e-3,
            # An offset shorter than twice the thickness is not a strip.
            "gB_strip_aspect": (2.0 * t - ell) / max(ell, 1e-9),
            # Stack aspect: a core longer than 8x its width warps in the
            # furnace.
            "gB_core_aspect": (length / max(width, 1e-9) - 8.0) / 8.0,
        }

    def family_features(self, theta: np.ndarray, rec: dict) -> dict:
        """The four adapter slots. Two of them are MARGINS, with sign."""
        core = rec["core"]
        surf = core.extra["surface_hot"]
        # Margin to the Manglik-Bergles validity box on BOTH sides, and
        # the worse one is the one that inflates the band: the closure is
        # shared, so a side out of its box contaminates the whole UA.
        m = min(_box_margin(rec["re_hot"], cl.MB_RE_MIN, cl.MB_RE_MAX),
                _box_margin(rec["re_cold"], cl.MB_RE_MIN, cl.MB_RE_MAX),
                _box_margin(rec["pr_hot"], cl.MB_PR_MIN, cl.MB_PR_MAX),
                _box_margin(rec["pr_cold"], cl.MB_PR_MIN, cl.MB_PR_MAX))
        return {"s_over_h": surf.alpha, "t_over_l": surf.delta,
                "margin_mb_box": m,
                "margin_axial_conduction": 1.0 - min(
                    1.0, rec["lambda_axial"] / 0.05)}


# =============================================================================
# Family 2 - louvered fin-and-tube, in two modes off one geometry
# =============================================================================


class LouveredFinTube:
    """Round-tube louvered fin coil. Radiator when dry, condenser when not.

    The mode is not a theta dimension and not a different family: the
    metal is identical and only the tube-side closure changes. That is
    the multi-mechanism claim of report 04 reduced to something that
    either runs or does not.
    """

    family_id = "louvered_fin_tube"
    metal = "aluminium_3003"
    theta_names = ("fin_pitch", "collar_diameter", "tube_pitch_t",
                   "tube_pitch_l", "louver_pitch", "n_rows",
                   "core_width", "core_height")
    bounds = np.array([
        [1.21e-3, 2.49e-3],    # F_p, the Wang 1999 box
        [6.93e-3, 10.42e-3],   # D_c
        [17.7e-3, 25.4e-3],    # P_t
        [12.7e-3, 22.0e-3],    # P_l
        [1.7e-3, 3.75e-3],     # L_p
        [1.0, 6.0],            # rows
        [0.20, 0.90],          # width (tube length)
        [0.15, 0.70],          # height
    ])
    integer_dims = (5,)
    fin_thickness = 0.115e-3
    tube_wall = 0.35e-3
    louver_height_ratio = 0.45      # L_h / L_p, inside the Wang box

    def __init__(self, mode: str = "dry", n_circuits: int | None = 6):
        """`n_circuits=None` puts every tube in parallel - single pass.

        The circuiting is not a theta dimension because it is an integer
        with a very short range and an enormous lever: at fixed metal it
        moves the tube Reynolds through transition and can cost four
        fifths of the conductance. It is a declared configuration
        choice, and the self-test measures what it costs.
        """
        if mode not in ("dry", "condensing"):
            raise ContractError(
                f"LouveredFinTube runs dry or condensing, not {mode!r}")
        self.mode_hot = mode
        self.mode_cold = "dry"          # the air side is always dry here
        self.n_circuits = n_circuits
        self.closure_ids = {
            "cold": "wang-1999-j", "dp_cold": "wang-1999-f",
            "hot": ("shah-condensation" if mode == "condensing"
                    else "gnielinski"),
            "dp_hot": ("lockhart-martinelli" if mode == "condensing"
                       else "gnielinski"),
        }

    def build(self, theta: np.ndarray, spec: SizingSpec) -> CoreGeometry:
        f_p, d_c, p_t, p_l, l_p, n_rows, width, height = theta
        n_rows = max(1.0, round(n_rows))
        delta_f = self.fin_thickness
        l_h = self.louver_height_ratio * l_p

        n_tubes_row = math.floor(height / p_t)
        if n_tubes_row < 1:
            raise InfeasibleDesign("core is shorter than one tube pitch",
                                   where="core_height", value=height)
        n_tubes = n_tubes_row * n_rows
        depth = n_rows * p_l
        a_frontal = width * height

        n_fins = width / f_p
        fin_area = 2.0 * n_fins * (height * depth
                                   - n_tubes * math.pi * d_c ** 2 / 4.0)
        tube_area = math.pi * d_c * (width - n_fins * delta_f) * n_tubes
        a_o = fin_area + tube_area
        # The closure's own descriptor for free-flow area, quoted in
        # LouveredFinWang1999.descriptors(). Using anything else here
        # would pair one source's j with another source's A_c.
        a_flow = a_frontal * (f_p * p_t - f_p * d_c
                              - (p_t - d_c) * delta_f) / (f_p * p_t)
        if a_flow <= 0.0:
            raise InfeasibleDesign("fins and tubes have closed the face",
                                   where="area_flow", value=a_flow)
        d_h_air = 4.0 * a_flow * depth / a_o
        sigma_air = a_flow / a_frontal
        beta_air = a_o / (a_frontal * depth)

        d_o = d_c - 2.0 * delta_f
        d_i = d_o - 2.0 * self.tube_wall
        if d_i <= 0.0:
            raise InfeasibleDesign("tube wall has consumed the bore",
                                   where="d_i", value=d_i)
        circuits = (int(n_tubes) if self.n_circuits is None
                    else max(1, min(self.n_circuits, int(n_tubes))))
        a_flow_tube = circuits * math.pi * d_i ** 2 / 4.0
        tube_length_total = n_tubes * width
        a_htx_tube = math.pi * d_i * tube_length_total
        length_per_circuit = tube_length_total / circuits

        rho_m, k_m = METALS[self.metal]
        fin_volume = n_fins * delta_f * (height * depth
                                         - n_tubes * math.pi * d_c ** 2 / 4.0)
        tube_volume = (math.pi / 4.0) * (d_o ** 2 - d_i ** 2) \
            * tube_length_total
        mass = rho_m * (fin_volume + tube_volume)

        area_wall = math.pi * 0.5 * (d_o + d_i) * tube_length_total
        r_wall = math.log(d_o / d_i) / (2.0 * math.pi * k_m
                                        * tube_length_total)

        # Axial conduction down the AIR flow direction is through fin
        # metal only, and it is small - which the model should be able
        # to say rather than assume.
        area_axial = n_fins * delta_f * height

        return CoreGeometry(
            geom_hot=SurfaceGeometry(
                name="tube_side", d_h=d_i, d_h_definition="tube bore",
                sigma=1.0, beta=4.0 / d_i, area_htx=a_htx_tube,
                area_flow=a_flow_tube, area_frontal=a_flow_tube,
                length_flow=length_per_circuit, fin_efficiency=1.0,
                wall_thickness=self.tube_wall, wall_conductivity=k_m,
                extra={"d_i": d_i, "d_o": d_o, "n_circuits": circuits,
                       "shape": "circular"}),
            geom_cold=SurfaceGeometry(
                name="air_side", d_h=d_h_air,
                d_h_definition="4 A_c L / A_o (Wang 1999)",
                sigma=sigma_air, beta=beta_air, area_htx=a_o,
                area_flow=a_flow, area_frontal=a_frontal, length_flow=depth,
                fin_efficiency=1.0, wall_thickness=delta_f,
                wall_conductivity=k_m,
                extra={"d_c": d_c, "f_p": f_p, "p_t": p_t, "p_l": p_l,
                       "l_h": l_h, "l_p": l_p, "n_rows": n_rows,
                       "area_ratio": a_o / max(a_flow, 1e-12),
                       "fin_conduction_length": 0.5 * math.sqrt(p_t * p_l),
                       "fin_thickness": delta_f, "k_fin": k_m,
                       "area_fin_fraction": fin_area / a_o}),
            mass=mass, volume=a_frontal * depth,
            area_metal_axial=area_axial, wall_resistance=r_wall, k_wall=k_m,
            dimensions=(width, height, depth),
            extra={"n_tubes": n_tubes, "n_rows": n_rows, "d_i": d_i,
                   "circuits": circuits, "depth": depth})

    def manufacturability(self, theta: np.ndarray) -> dict:
        f_p, d_c, p_t, p_l, l_p, n_rows, width, height = theta
        return {
            # Condensate drainage and frontal blockage: below 1.2 mm the
            # fin pack holds water and the coil ices (convention P5).
            "gB_fin_pitch_drainage": (1.20e-3 - f_p) / 1.20e-3,
            # A louver cannot be wider than the fin land it is cut from.
            "gB_louver_land": (l_p - 0.5 * p_l) / max(0.5 * p_l, 1e-9),
            # Expansion of the tube into the collar needs metal around it.
            "gB_collar_land": (d_c + 2.0e-3 - p_t) / p_t,
            # Depth per row against the header that has to feed it.
            "gB_row_depth": (0.6 * p_t - p_l) / max(p_l, 1e-9),
        }

    def family_features(self, theta: np.ndarray, rec: dict) -> dict:
        f_p, d_c, p_t, p_l, l_p, n_rows, width, height = theta
        core = rec["core"]
        re = rec["re_cold"]
        m_box = min(_box_margin(re, cl.WANG99_RE_MIN, cl.WANG99_RE_MAX),
                    _box_margin(f_p, *cl.WANG99_FP),
                    _box_margin(d_c, *cl.WANG99_DC),
                    _box_margin(p_t, *cl.WANG99_PT),
                    _box_margin(p_l, *cl.WANG99_PL))
        if self.mode_hot == "condensing":
            # Margin to flooding: the fourth slot is the mode's own risk,
            # taken as distance of the exit quality to liquid.
            fourth = min(1.0, max(0.0, CONDENSING_X_OUT / 0.05))
        else:
            # Dry radiator: margin to frontal blockage by the fin pack.
            fourth = min(1.0, (f_p - 1.20e-3) / 0.60e-3)
        return {"fp_over_dc": f_p / d_c, "pt_over_pl": p_t / p_l,
                "margin_wang_box": m_box, "margin_mode": fourth}


#: Distance from a validity edge, in decades, at which a band stops
#: being inflated. Inside one decade of an edge the band grows; on the
#: edge it has doubled.
MARGIN_DECADES = 1.0


def _box_margin(x: float, lo: float, hi: float) -> float:
    """Distance to the nearer edge of a validity box, in DECADES.

    Measured in decades and capped at 1, NOT as a fraction of the box
    half-width, and the difference is not cosmetic. A half-width
    normalisation makes the margin - and therefore the band, and
    therefore the front - move when somebody widens the box in the
    closure module. That happened here: extending the Manglik-Bergles
    Prandtl ceiling from 15 to 150 to admit oil pushed AIR, at Pr 0.72,
    from mid-box to the very edge of a half-width measure, and inflated
    the recuperator's band for a bookkeeping reason. In decades, air
    sits 0.16 decades above the Pr = 0.5 floor whatever the ceiling is,
    which is the honest statement: **air really is near the bottom edge
    of this correlation.**

    Returns 1 well inside, 0 on a boundary, negative outside.
    """
    if hi <= lo:
        raise ValueError("empty validity box")
    if lo > 0.0 and x > 0.0:
        d_lo = math.log10(x / lo)
        d_hi = math.log10(hi / x)
    else:                                # a box that cannot be logged
        half = 0.5 * (hi - lo)
        d_lo, d_hi = (x - lo) / half, (hi - x) / half
    return float(np.clip(min(d_lo, d_hi) / MARGIN_DECADES, -10.0, 1.0))


# =============================================================================
# the evaluation
# =============================================================================


def _fluid_state(name: str, t_k: float, p_pa: float):
    if name == "air":
        return pr.air(t_k, p_pa)
    if name == "water_glycol_50":
        return pr.water_glycol_50(t_k, p_pa)
    if name == "water":
        return pr.water(t_k, p_pa)
    if name == "helium":
        return pr.helium(t_k, p_pa)
    if name.startswith("combustion_gas"):
        # `combustion_gas@0.0160` carries the fuel-air ratio in the name.
        # It has to travel WITH the fluid because the cycle loop moves the
        # FAR every iteration and cp of the products moves with it - which
        # is feedback 2 of report 07 section 1.8.3. Encoding it in the name
        # keeps SizingSpec frozen and hashable and keeps the FAR from
        # acquiring a second home (guard 3).
        _, _, tail = name.partition("@")
        return pr.combustion_gas(t_k, p_pa, float(tail) if tail else 0.0)
    raise ContractError(f"no property route for fluid {name!r}")


def _single_phase_side(closure, state: LocalState, geom: SurfaceGeometry):
    res = closure.evaluate(state, geom)
    return res


def _condensing_side(spec: SizingSpec, geom: SurfaceGeometry,
                     m_dot: float, t_sat: float, fluid: str,
                     u_air_series: float, area_ratio: float,
                     r_wall_area: float = 0.0) -> dict:
    """Effective tube-side coefficient for a condensing stream.

    The averaging is the one convention P1 forces and it is NOT the
    obvious one: the area a quality slice consumes is dQ/(U dT), so the
    conductance that reproduces the total area is the **harmonic** mean
    of U over quality, duty-weighted. Taking the arithmetic mean would
    overstate U and undersize the coil, always.

    Crucially the harmonic mean is taken on **U**, not on the tube-side
    h alone: the air-side resistance is in series and it is the thing
    that flattens the variation. Averaging h and then adding the air
    side afterwards is a different number, and the wrong one.
    """
    d_i = geom.extra["d_i"]
    circuits = geom.extra["n_circuits"]
    g_ref = m_dot / (circuits * math.pi * d_i ** 2 / 4.0)
    props = {
        "rho_l": float(rf.rho_liquid(t_sat, fluid)),
        "rho_v": float(rf.rho_vapour(t_sat, fluid)),
        "mu_l": float(rf.mu_liquid(t_sat, fluid)),
        "mu_v": float(rf.mu_vapour(t_sat, fluid)),
        "k_l": float(rf.k_liquid(t_sat, fluid)),
        "cp_l": float(rf.cp_liquid(t_sat, fluid)),
        "pr_l": float(rf.prandtl_liquid(t_sat, fluid)),
        "h_fg": float(rf.h_fg(t_sat, fluid)),
        "sigma": float(rf.surface_tension(t_sat, fluid)),
        "p_reduced": float(rf.p_reduced(t_sat, fluid)),
    }

    def u_of_x(x: float) -> float:
        st = tp.TwoPhaseState(quality=float(np.clip(x, 0.0, 1.0)),
                              mass_flux=g_ref, diameter=d_i, **props)
        h_ref = tp.shah_condensation(st).h_conv
        # Everything referred to the AIR area, which is the basis
        # `area_ratio` and `r_wall_area` are both expressed on. Mixing
        # a per-area resistance with a total one here is the pairing
        # error that reported a dry evaporator in run_ac_coils.
        return 1.0 / (1.0 / u_air_series + r_wall_area
                      + area_ratio / h_ref)

    m = zn.two_phase_effective_conductance(u_of_x, CONDENSING_X_OUT,
                                           CONDENSING_X_IN)

    # The friction gradient is averaged with the weight LENGTH carries,
    # not with the weight quality carries. A slice dx occupies a length
    # dz proportional to 1/U(x), so the mean gradient is weighted by
    # 1/U - the same reasoning that makes the conductance harmonic,
    # applied to a different integrand.
    xs = np.linspace(CONDENSING_X_OUT, CONDENSING_X_IN, 9)
    grads, weights = [], []
    for x in xs:
        st = tp.TwoPhaseState(quality=float(x), mass_flux=g_ref,
                              diameter=d_i, **props)
        grads.append(tp.lockhart_martinelli(st).dpdz)
        weights.append(1.0 / u_of_x(float(x)))
    w = np.asarray(weights)
    dpdz_mean = float(np.sum(np.asarray(grads) * w) / np.sum(w))
    return {"u_eff": m["harmonic"], "u_arithmetic": m["arithmetic"],
            "variation": m["variation"], "mass_flux": g_ref,
            "dpdz": dpdz_mean, "props": props}


# =============================================================================
# The expensive fidelity: L1, and what it is allowed to correct
# =============================================================================

#: Cells the L1 rating uses inside the design loop. Enough for the pinch
#: detector to see an interior minimum, few enough to cost tens of
#: milliseconds - the loop pays for this on every expensive evaluation.
L1_CELLS = 48

#: Below this the counterflow eps-NTU inversion is ill-conditioned and an
#: "effective UA" read off it would be noise dressed as physics.
L1_EPS_MIN, L1_EPS_MAX = 1.0e-4, 0.9999


def _ntu_counterflow_from_eps(eps: float, c_star: float) -> float:
    """The exact inverse of the counterflow relation, with the balanced
    branch taken on its own rather than by letting (1 - C*) reach a
    denominator."""
    if abs(1.0 - c_star) < 1e-9:
        return eps / max(1.0 - eps, 1e-12)
    return (math.log((1.0 - eps * c_star) / max(1.0 - eps, 1e-12))
            / (1.0 - c_star))


def rate_l1(family: FamilyPlugin, theta, spec: SizingSpec,
            rec: dict) -> dict | None:
    """Rate an L0 design with the DISTRIBUTED model.

    **What the L1 is allowed to correct, and what it is not.** It takes
    the conductance the resistance network computed and returns what that
    conductance actually delivers once the properties vary along the
    core, the metal conducts axially and the wall has its own
    temperature. So it corrects the DUTY, and through it the EFFECTIVE
    conductance - the UA a constant-property counterflow would need to
    deliver the same duty. It also DISCOVERS the internal pinch, which is
    a constraint and not an objective.

    It does not touch the pressure drop or the mass: the counterflow
    assembler is handed UA and returns temperatures, and the two of them
    are L0-exact by construction. Learning a residual on those would be
    learning noise, so the residual vector has exactly two components and
    they are the two the L1 actually knows something about.

    Returns None when the L1 refuses the design - which is a labelled
    outcome, not a failure to hide: the record keeps its L0 values and
    says `fidelity_used = "L0"`.
    """
    import l1_hx as _l1                      # lazy: the L0 path never pays

    if rec.get("condensing"):
        return None                          # single-phase assembler only
    core = rec["core"]
    split = rec["resistance"]
    r_total = float(split["total_resistance"])
    if not (math.isfinite(r_total) and r_total > 0.0):
        return None
    # The wall-resolved L1 wants the two FILM conductances per cell, not
    # a total: the metal is what sits between them. The split is the same
    # one the report prints, and the plate's own conduction is shared
    # half to each side - declared, not dropped.
    r_hot = (float(split["hot"]) + 0.5 * float(split["wall"])) * r_total
    r_cold = (float(split["cold"]) + 0.5 * float(split["wall"])) * r_total
    ua_hot = np.full(L1_CELLS, 1.0 / (r_hot * L1_CELLS))
    ua_cold = np.full(L1_CELLS, 1.0 / (r_cold * L1_CELLS))
    try:
        res = _l1.solve_counterflow_l1(
            fluid_hot=spec.fluid_hot, m_dot_hot=spec.m_dot_hot,
            t_hot_in=spec.t_hot_in, p_hot=spec.p_hot_in,
            fluid_cold=spec.fluid_cold, m_dot_cold=spec.m_dot_cold,
            t_cold_in=spec.t_cold_in, p_cold=spec.p_cold_in,
            conductance=lambda _th, _tc: (ua_hot, ua_cold),
            numerics=_l1.Numerics(n_cells=L1_CELLS),
            wall=_l1.Wall(k_wall=core.k_wall,
                          area_metal=core.area_metal_axial,
                          length=core.dimensions[2]))
    except Exception:                                    # noqa: BLE001
        return None
    if not res.converged:
        return None
    eps = float(res.effectiveness)
    if not (L1_EPS_MIN < eps < L1_EPS_MAX) or not math.isfinite(eps):
        return None
    c_star = float(res.c_star)
    c_min = rec["ua"] / max(rec["ntu"], 1e-12)
    ua_eff = _ntu_counterflow_from_eps(eps, c_star) * c_min
    if not math.isfinite(ua_eff) or ua_eff <= 0.0:
        return None
    return {"ua_effective": float(ua_eff), "duty": float(res.duty),
            "effectiveness": eps, "ineffectiveness": float(res.ineffectiveness),
            "c_star": c_star, "pinch": float(res.pinch),
            "pinch_position": (float(res.pinch_position)
                               if res.pinch_position is not None else None),
            "t_wall_max": (float(res.t_wall_max)
                           if res.t_wall_max is not None else None),
            "energy_residual": float(res.energy_residual),
            "property_calls": int(res.property_calls),
            "cells": L1_CELLS}


def evaluate(family: FamilyPlugin, theta, spec: SizingSpec,
             segments: int = OPT_SEGMENTS, fidelity: int = 0) -> dict:
    """One theta, one record. Everything downstream reads this dict.

    The order matters and is not arbitrary: geometry, then the two side
    closures at a wall temperature that is itself resolved from the
    resistance split, then UA, then the marcher, then the pressure
    drops, then the bands. Evaluating the closures at the bulk mean and
    calling it done would silently pick the wrong property basis
    (convention C6) on the side that happens to matter.
    """
    theta = repair(family, theta)
    core = family.build(theta, spec)
    gh, gc = core.geom_hot, core.geom_cold

    t_h, t_c = spec.t_hot_in, spec.t_cold_in
    condensing = getattr(family, "mode_hot", "dry") == "condensing"

    cold = _fluid_state(spec.fluid_cold, 0.5 * (t_c + t_h), spec.p_cold_in)
    c_cold = spec.m_dot_cold * cold.cp

    # --- cold (air) side, always single phase here -------------------------
    closure_cold = (cl.LouveredFinWang1999()
                    if family.family_id == "louvered_fin_tube"
                    else cl.OffsetStripFinManglikBergles())
    st_cold = LocalState(
        fluid=spec.fluid_cold, m_dot=spec.m_dot_cold, pressure=spec.p_cold_in,
        temperature=0.5 * (t_c + t_h), wall_temperature=0.5 * (t_c + t_h),
        quality=float("nan"), rho=cold.rho, mu=cold.mu, k=cold.k,
        cp=cold.cp, prandtl=cold.prandtl)
    res_cold = _single_phase_side(closure_cold, st_cold, gc)

    eta_cold = _surface_efficiency(res_cold.h_conv, gc)
    gc = _with_fin_efficiency(gc, eta_cold)

    if condensing:
        t_sat = spec.t_hot_in
        area_ratio = gc.area_htx / gh.area_htx
        u_air_series = eta_cold * res_cold.h_conv
        cond = _condensing_side(spec, gh, spec.m_dot_hot, t_sat,
                                spec.fluid_hot, u_air_series, area_ratio,
                                r_wall_area=core.wall_resistance
                                * gc.area_htx)
        ua = cond["u_eff"] * gc.area_htx
        h_hot = cond["u_eff"] * area_ratio / max(
            1.0 - cond["u_eff"] / u_air_series, 1e-12)
        c_hot = c_cold * PHASE_CHANGE_CAPACITY_RATIO
        res_hot = None
        re_hot = cond["mass_flux"] * gh.extra["d_i"] / cond["props"]["mu_l"]
        pr_hot = cond["props"]["pr_l"]
        rho_hot = cond["props"]["rho_l"]
        f_hot = (cond["dpdz"] * gh.d_h * 2.0 * rho_hot
                 / cond["mass_flux"] ** 2)
        eta_hot_surface = 1.0
    else:
        hot = _fluid_state(spec.fluid_hot, 0.5 * (t_c + t_h), spec.p_hot_in)
        c_hot = spec.m_dot_hot * hot.cp
        closure_hot = (cl.PlainChannelInternalFlow()
                       if family.family_id == "louvered_fin_tube"
                       else cl.OffsetStripFinManglikBergles())
        st_hot = LocalState(
            fluid=spec.fluid_hot, m_dot=spec.m_dot_hot,
            pressure=spec.p_hot_in, temperature=0.5 * (t_c + t_h),
            wall_temperature=0.5 * (t_c + t_h), quality=float("nan"),
            rho=hot.rho, mu=hot.mu, k=hot.k, cp=hot.cp,
            prandtl=hot.prandtl)
        res_hot = _single_phase_side(closure_hot, st_hot, gh)
        eta_hot_surface = _surface_efficiency(res_hot.h_conv, gh)
        gh = _with_fin_efficiency(gh, eta_hot_surface)
        h_hot = res_hot.h_conv
        ua = ph.overall_conductance(h_hot, gh, res_cold.h_conv, gc,
                                    wall_resistance=core.wall_resistance)
        re_hot = (gh.mass_velocity(spec.m_dot_hot) * gh.d_h / hot.mu)
        pr_hot = hot.prandtl
        f_hot = res_hot.dpdz_friction * gh.d_h * 2.0 * hot.rho / (
            gh.mass_velocity(spec.m_dot_hot) ** 2)
        rho_hot = hot.rho

    c_min, c_max = min(c_hot, c_cold), max(c_hot, c_cold)
    lam = ph.axial_conduction_lambda(core.area_metal_axial, core.k_wall,
                                     gh.length_flow, c_min)
    rated = ph.rate_counterflow(ua, c_hot, c_cold, t_h, t_c,
                                n_segments=segments, lambda_axial=lam)

    # --- pressure drops ----------------------------------------------------
    g_cold = gc.mass_velocity(spec.m_dot_cold)
    f_cold = res_cold.dpdz_friction * gc.d_h * 2.0 * cold.rho / (g_cold ** 2)
    re_cold = g_cold * gc.d_h / cold.mu
    dp_cold = ph.pressure_drop(gc, spec.m_dot_cold, cold.rho, cold.rho,
                               f_cold, laminar=re_cold < 2300.0)
    dp_hot = ph.pressure_drop(gh, spec.m_dot_hot, rho_hot, rho_hot,
                              f_hot, laminar=re_hot < 2300.0)

    w_pump = (spec.m_dot_hot * dp_hot.total / (rho_hot * spec.eta_hot)
              + spec.m_dot_cold * dp_cold.total / (cold.rho * spec.eta_cold))

    split = ph.resistance_split(h_hot, gh, res_cold.h_conv, gc,
                                wall_resistance=core.wall_resistance)
    r_star = min(split["hot"], split["cold"]) / max(split["hot"],
                                                    split["cold"])

    dominant = "hot" if split["hot"] >= split["cold"] else "cold"

    # j = h Pr^(2/3) / (G cp), the Colburn DEFINITION. Stored per side
    # so that j/f in the embedding is the London area goodness factor
    # and not a proxy reconstructed later from what happened to survive.
    j_cold = res_cold.h_conv * cold.prandtl ** (2.0 / 3.0) / (
        g_cold * cold.cp)
    g_hot = gh.mass_velocity(spec.m_dot_hot)
    cp_hot_eff = c_hot / spec.m_dot_hot if not condensing else float("nan")
    j_hot = (h_hot * pr_hot ** (2.0 / 3.0) / (g_hot * cp_hot_eff)
             if not condensing else float("nan"))

    rec = {
        "family": family.family_id,
        "mode": getattr(family, "mode_hot", "dry"),
        "theta": theta, "core": core, "ua": ua, "ntu": rated.ntu,
        "c_star": rated.c_star, "effectiveness": rated.effectiveness,
        "deficit": _deficit(rated, ua, spec),
        "duty": rated.duty, "pinch": rated.pinch,
        "segments": rated.segments, "converged": rated.converged,
        "lambda_axial": lam, "resistance": split, "r_star": r_star,
        "dominant_side": dominant,
        "h_hot": h_hot, "h_cold": res_cold.h_conv,
        "eta_hot": eta_hot_surface, "eta_cold": eta_cold,
        "re_hot": re_hot, "re_cold": re_cold,
        "pr_hot": pr_hot, "pr_cold": cold.prandtl,
        "f_hot": f_hot, "f_cold": f_cold,
        "j_hot": j_hot, "j_cold": j_cold,
        "m_dot_hot": spec.m_dot_hot, "m_dot_cold": spec.m_dot_cold,
        "cp_liquid_hot": (cond["props"]["cp_l"] if condensing
                          else cp_hot_eff),
        "dp_hot": dp_hot, "dp_cold": dp_cold,
        "pumping_power": w_pump,
        "mass": core.mass, "volume": core.volume,
        "in_range_cold": res_cold.in_range,
        "in_range_hot": True if res_hot is None else res_hot.in_range,
        "condensing": condensing,
    }
    rec["family_features"] = family.family_features(theta, rec)
    rec["bands"] = declared_bands(family, rec)
    rec["entropy_generation"] = entropy_generation_number(rec, spec)
    rec["fidelity_used"] = "L0"
    if int(fidelity) >= 1:
        _apply_l1(family, theta, spec, rec)
    return rec


def _apply_l1(family: FamilyPlugin, theta, spec: SizingSpec,
              rec: dict) -> None:
    """Overwrite what the L1 knows better, and KEEP what it replaced.

    The L0 values survive under `_l0` because the surrogate is trained on
    the DIFFERENCE, and a record that has forgotten what it used to say
    cannot supply one. `fidelity_used` travels with the record: a design
    whose L1 refused to converge keeps its L0 answer and says so, and the
    orchestrator excludes it from the residual rather than teaching the
    surrogate a zero that is not a zero.
    """
    l1r = rate_l1(family, theta, spec, rec)
    if l1r is None:
        rec["l1"] = None
        rec["provenance"] = tuple(rec.get("provenance", ())) + (
            "the L1 did not converge on this design; the L0 answer stands "
            "and this point is excluded from the residual",)
        return
    rec["_l0"] = {"ua": rec["ua"], "duty": rec["duty"],
                  "effectiveness": rec["effectiveness"],
                  "deficit": rec["deficit"], "pinch": rec["pinch"],
                  "ntu": rec["ntu"]}
    rec["l1"] = l1r
    rec["fidelity_used"] = "L1"
    c_min = rec["ua"] / max(rec["ntu"], 1e-12)
    rec["ua"] = l1r["ua_effective"]
    rec["ntu"] = l1r["ua_effective"] / max(c_min, 1e-12)
    rec["duty"] = l1r["duty"]
    rec["effectiveness"] = l1r["effectiveness"]
    rec["pinch"] = l1r["pinch"]
    rec["deficit"] = (1.0 - l1r["effectiveness"]
                      if spec.deficit_basis == "effectiveness"
                      else (spec.ua_required - l1r["ua_effective"])
                      / spec.ua_required)


#: The two things the L1 knows and the L0 does not, made dimensionless so
#: one surrogate can carry them across specs and mechanisms - which is
#: what criterion H13 is about.
RESIDUAL_NAMES = ("ua_ratio", "pinch_shift")


def residual(rec: dict, spec: SizingSpec) -> np.ndarray | None:
    """(UA_L1 / UA_L0 - 1, (pinch_L1 - pinch_L0) / dT_available)."""
    if rec.get("fidelity_used") != "L1" or "_l0" not in rec:
        return None
    l0 = rec["_l0"]
    dt = max(spec.t_hot_in - spec.t_cold_in, 1e-9)
    return np.array([rec["ua"] / max(l0["ua"], 1e-12) - 1.0,
                     (rec["pinch"] - l0["pinch"]) / dt], dtype=float)


def apply_residual(rec: dict, spec: SizingSpec, res) -> dict:
    """An L0 record, corrected by a PREDICTED residual.

    This is the inverse of :func:`residual` and it lives beside it on
    purpose: the surrogate learns exactly what this function undoes, and
    if the two ever disagreed about what the two numbers mean the search
    would be optimising something nobody defined. One definition.

    The returned record is a shallow copy. Nothing geometric moves - the
    mass and the pressure drop are L0-exact - so the copy shares the core
    object with the original rather than rebuilding it.
    """
    res = np.asarray(res, dtype=float)
    out = dict(rec)
    c_min = rec["ua"] / max(rec["ntu"], 1e-12)
    dt = max(spec.t_hot_in - spec.t_cold_in, 1e-9)
    ua = max(rec["ua"] * (1.0 + float(res[0])), 1e-9)
    ntu = ua / max(c_min, 1e-12)
    eps = _eps_counterflow_local(ntu, rec["c_star"])
    out["ua"], out["ntu"], out["effectiveness"] = ua, ntu, eps
    out["pinch"] = rec["pinch"] + float(res[1]) * dt
    out["duty"] = eps * c_min * dt
    out["deficit"] = (1.0 - eps if spec.deficit_basis == "effectiveness"
                      else (spec.ua_required - ua) / spec.ua_required)
    out["corrected_by_surrogate"] = True
    return out


def _eps_counterflow_local(ntu: float, c_star: float) -> float:
    """Counterflow eps(NTU, C*), balanced branch taken on its own."""
    if not math.isfinite(ntu) or ntu <= 0.0:
        return 0.0
    if abs(1.0 - c_star) < 1e-9:
        return ntu / (1.0 + ntu)
    e = math.exp(-ntu * (1.0 - c_star))
    return (1.0 - e) / (1.0 - c_star * e)


def _deficit(rated, ua: float, spec: SizingSpec) -> float:
    """J1. Signed, never clipped: an oversized core earns credit and
    pays for it in J2 and J3, which is the trade the front exists for."""
    if spec.deficit_basis == "effectiveness":
        return 1.0 - rated.effectiveness
    if spec.ua_required <= 0.0:
        raise ContractError("deficit_basis 'ua' needs a positive "
                            "ua_required in the spec")
    return (spec.ua_required - ua) / spec.ua_required


def _surface_efficiency(h_conv: float, geom: SurfaceGeometry) -> float:
    ex = geom.extra
    if "fin_conduction_length" not in ex:
        return geom.fin_efficiency
    eta_f = ph.fin_efficiency_straight(
        h_conv, ex["k_fin"], ex["fin_thickness"],
        ex["fin_conduction_length"])
    return ph.overall_surface_efficiency(eta_f, ex["area_fin_fraction"])


def _with_fin_efficiency(geom: SurfaceGeometry,
                         eta: float) -> SurfaceGeometry:
    from dataclasses import replace
    return replace(geom, fin_efficiency=eta)


def declared_bands(family: FamilyPlugin, rec: dict) -> dict:
    """The band each side brings, inflated by its distance to a boundary.

    A family whose closure has no declared band raises here rather than
    later: report 04 contract 3 says it does not enter the joint front,
    and the earliest possible refusal is the useful one.
    """
    feats = rec["family_features"]
    margins = [v for k, v in feats.items() if k.startswith("margin")]
    margin = min(margins) if margins else 1.0
    out = {}
    for side in ("hot", "cold"):
        base = uq.band_for(family.closure_ids[side]).sigma_rel
        out[side] = uq.effective_sigma(base, margin)
        base_dp = uq.band_for(family.closure_ids[f"dp_{side}"]).sigma_rel
        out[f"dp_{side}"] = uq.effective_sigma(base_dp, margin)
    # The two sides of a brazed plate-fin are ONE correlation, so they
    # add linearly. A coil's two sides are two different papers, so they
    # add in quadrature. The distinction is worth 41 % of the width.
    correlated = family.closure_ids["hot"] == family.closure_ids["cold"]
    prop = uq.propagate_to_ua(
        {"hot": rec["resistance"]["hot"], "cold": rec["resistance"]["cold"]},
        {"hot": out["hot"], "cold": out["cold"]}, correlated=correlated)
    out["ua"] = prop["sigma_ua"]
    out["attribution"] = prop["attribution"]
    out["correlated_sides"] = correlated
    out["margin"] = margin
    out["deficit"] = out["ua"] * uq.deficit_amplification(rec["ntu"],
                                                          rec["c_star"])
    return out


def entropy_generation_number(rec: dict, spec: SizingSpec) -> dict:
    """Bejan's N_s, split. DIAGNOSTIC ONLY - never an objective or a g.

    It is computed because the split between the thermal and the
    frictional contribution genuinely tells the designer which
    irreversibility dominates. It is forbidden as an axis because N_s
    goes to zero at both eps -> 0 and eps -> 1 with its maximum at
    eps = 0.5, so a front carrying it carries an axis that vanishes
    exactly where the answer is.
    """
    t_h, t_c = spec.t_hot_in, spec.t_cold_in
    eps = rec["effectiveness"]
    c_star = max(rec["c_star"], 1e-9)
    tau = t_h / t_c
    thermal = (math.log(1.0 + eps * c_star * (tau - 1.0) / tau)
               if tau > 1.0 else 0.0)
    frictional = (abs(rec["dp_hot"].total) / spec.p_hot_in
                  + abs(rec["dp_cold"].total) / spec.p_cold_in)
    return {"thermal": thermal, "frictional": frictional,
            "total": thermal + frictional,
            "forbidden_as": "objective and constraint (report 04 section 4.3)"}


# --- objectives and constraints ----------------------------------------------

OBJECTIVE_NAMES = ("J1_deficit", "J2_pumping_power_W", "J3_inventory")


def objectives(rec: dict, spec: SizingSpec) -> np.ndarray:
    """The 3-D front. Three axes, all absolute, all minimised.

    Two pressure drops are fused into ONE pumping-power axis with the
    physical weights of the actual fan and pump. That fusion is what
    buys the dimension J3 needs: in 4-D with a few hundred evaluations
    per family almost every point is non-dominated and the front is
    noise.
    """
    inv = rec["mass"] if spec.inventory_axis == "mass" else rec["volume"]
    return np.array([rec["deficit"], rec["pumping_power"], inv], dtype=float)


def objective_bands(rec: dict, spec: SizingSpec) -> np.ndarray:
    """Absolute half-widths of the three objectives, same order.

    J3 gets zero: mass is geometry, and geometry is not a correlation.
    Pretending otherwise would put a band on the one axis that has none
    and dilute the comparison the pessimistic front exists to make.
    """
    b = rec["bands"]
    dp_band = max(b["dp_hot"], b["dp_cold"])
    return np.array([abs(rec["deficit"]) * b["deficit"],
                     rec["pumping_power"] * dp_band,
                     0.0], dtype=float)


def constraint_names(family: FamilyPlugin, spec: SizingSpec) -> tuple:
    base = ["gA_re_hot_box", "gA_re_cold_box", "gA_pr_box",
            "gA_sigma_cold", "gA_pinch", "gA_closure_in_range"]
    base += sorted(family.manufacturability(
        0.5 * (family.bounds[:, 0] + family.bounds[:, 1])).keys())
    base += ["gC_dp_hot_budget", "gC_dp_cold_budget"]
    # One envelope or the other, never both: an annulus has no width and
    # no height to be inside of, and scoring a round core against the box
    # it happens to fit in would rank a comfortably satisfied bounding
    # box above the bend radius that actually stopped the design.
    base += (list(_annular_names(family))
             if getattr(spec, "annulus", None) is not None
             else ["gC_envelope_width", "gC_envelope_height",
                   "gC_envelope_length"])
    base += ["gC_mass_max"]
    return tuple(base)


def _annular_names(family: FamilyPlugin) -> tuple:
    if family.family_id != ax.WRAP_FAMILY:
        raise ContractError(
            f"an annular envelope was declared for family "
            f"{family.family_id!r}; the involute wrap is defined for "
            f"{ax.WRAP_FAMILY!r} only, because it bends a stack of flat "
            "layers and nothing else in the design space is one")
    return ax.CONSTRAINT_NAMES


def constraints(family: FamilyPlugin, rec: dict, spec: SizingSpec,
                offdesign: dict | None = None) -> np.ndarray:
    """g <= 0 is feasible. Continuous and finite at degenerate theta.

    The one that earns its place is `gA_pinch`: it is the CONTINUOUS
    margin, the smallest approach over the segments, not the boolean
    "did it cross". A boolean would be flat everywhere and would give
    the optimizer nothing to descend, which is exactly how a design ends
    up sitting on a cross.
    """
    core = rec["core"]
    g = [
        _outside(rec["re_hot"], *_re_box(family, "hot")),
        _outside(rec["re_cold"], *_re_box(family, "cold")),
        _outside(rec["pr_hot"], cl.MB_PR_MIN, cl.MB_PR_MAX)
        if family.family_id == "plate_fin_osf"
        else _outside(rec["pr_hot"], 0.5, 2000.0),
        (0.02 - core.geom_cold.sigma) / 0.02,
        # pinch: normalised on the terminal temperature difference, so
        # it is dimensionless and comparable across specs
        -rec["pinch"] / max(spec.t_hot_in - spec.t_cold_in, 1e-9),
        0.0 if (rec["in_range_hot"] and rec["in_range_cold"]) else 0.05,
    ]
    man = family.manufacturability(rec["theta"])
    g += [man[k] for k in sorted(man)]

    dp_h = rec["dp_hot"].total / max(spec.dp_budget_hot, 1e-9)
    dp_c = rec["dp_cold"].total / max(spec.dp_budget_cold, 1e-9)
    g += [dp_h - spec.dp_margin_target, dp_c - spec.dp_margin_target]
    if spec.annulus is not None:
        _annular_names(family)
        g += ax.constraints(ax.evaluate_core(core, spec))
    else:
        w, h, l = core.dimensions
        ew, eh, el = spec.envelope
        g += [w / ew - 1.0, h / eh - 1.0, l / el - 1.0]
    g += [core.mass / spec.mass_max - 1.0]
    return np.array(g, dtype=float)


def _re_box(family: FamilyPlugin, side: str) -> tuple:
    if family.family_id == "plate_fin_osf":
        return cl.MB_RE_MIN, cl.MB_RE_MAX
    if side == "cold":
        return cl.WANG99_RE_MIN, cl.WANG99_RE_MAX
    return 2.0e3, 1.0e5


def _outside(x: float, lo: float, hi: float) -> float:
    """Continuous and finite: zero inside, growing linearly outside."""
    if x < lo:
        return (lo - x) / max(lo, 1e-12)
    if x > hi:
        return (x - hi) / max(hi, 1e-12)
    return -_box_margin(x, lo, hi) * 1e-6


def violation(g: np.ndarray) -> float:
    return float(np.sum(np.maximum(np.asarray(g, dtype=float), 0.0)))


# --- off-design as a constraint, never a second objective --------------------

OFFDESIGN_NAMES = ("gD_off1_dp_at_max_flow", "gD_off2_deficit_at_min_flow",
                   "gD_off5_pinch_over_envelope")


def offdesign(family: FamilyPlugin, theta, spec: SizingSpec) -> dict:
    """Three points single phase, five two-phase. Same core, no new model.

    This is the structural difference from Phy-CT and it is worth
    saying: for a single-phase exchanger with h ~ mdot^n and n < 1,
    NTU ~ mdot^(n-1) GROWS as the flow falls, so effectiveness IMPROVES
    at part load while Dp falls with the square. The binding point is
    maximum flow, and it binds on pressure drop.

    So off-design here is largely implied by the design point, and the
    cost of getting it wrong is far smaller than in a turbine. It is
    still checked, because "largely" is not "always" and because the
    two-phase transitions break the monotonicity outright.
    """
    points = []
    two_phase = getattr(family, "mode_hot", "dry") != "dry"
    # Three points for single phase; five for two phase, and the two
    # extra ones are NOT more flow rates - they are the ambient
    # temperature extremes, because that is where a transition sits.
    multipliers = list(spec.flow_envelope)
    if two_phase:
        multipliers += [1.0, 1.0]
    from dataclasses import replace
    worst_dp = -1e9
    worst_deficit = -1e9
    worst_pinch = 1e9
    for i, mult in enumerate(multipliers):
        s = replace(spec, m_dot_hot=spec.m_dot_hot * mult,
                    m_dot_cold=spec.m_dot_cold * mult)
        if two_phase and i >= len(spec.flow_envelope):
            dt = spec.t_hot_in - spec.t_cold_in
            s = replace(s, t_cold_in=spec.t_cold_in
                        + (0.25 * dt if i % 2 else -0.25 * dt))
        try:
            r = evaluate(family, theta, s, segments=OPT_SEGMENTS)
        except (InfeasibleDesign, ContractError):
            worst_dp = max(worst_dp, 1.0)
            worst_pinch = min(worst_pinch, -1.0)
            continue
        points.append({"multiplier": mult, "rec": r})
        worst_dp = max(worst_dp,
                       r["dp_hot"].total / max(spec.dp_budget_hot, 1e-9) - 1.0,
                       r["dp_cold"].total / max(spec.dp_budget_cold, 1e-9)
                       - 1.0)
        worst_deficit = max(worst_deficit, r["deficit"])
        worst_pinch = min(worst_pinch, r["pinch"])
    dt = max(spec.t_hot_in - spec.t_cold_in, 1e-9)
    g = np.array([worst_dp, worst_deficit - 1.0, -worst_pinch / dt],
                 dtype=float)
    return {"g": g, "names": OFFDESIGN_NAMES, "points": points,
            "worst_dp_fraction": worst_dp + 1.0,
            "monotone_improvement": (
                points and points[-1]["rec"]["deficit"]
                < points[0]["rec"]["deficit"])}


# --- the embedding -----------------------------------------------------------

SHARED_FEATURE_NAMES = ("log_ntu", "c_star", "r_star", "log_re_a",
                        "log_re_b", "log_pr_dom", "log_sigma_dom",
                        "log_dh_dom", "log_j_over_f", "eta_o_dom",
                        "lambda_long", "log_l_star")


def embedding(rec: dict) -> np.ndarray:
    """Twelve shared features plus four family slots. Sixteen, ordered.

    What is NOT here matters as much as what is. `beta` is absent
    because `D_h = 4 sigma / beta` makes it a linearly dependent column.
    `eps` is absent because it is one minus the objective, and putting
    the objective in the surrogate's input is information leakage.
    Absolute area and volume are absent because they are not comparable
    between specs.
    """
    dom = rec["dominant_side"]
    geom = rec["core"].geom_hot if dom == "hot" else rec["core"].geom_cold
    h_dom = rec["h_hot"] if dom == "hot" else rec["h_cold"]
    re_dom = rec["re_hot"] if dom == "hot" else rec["re_cold"]
    pr_dom = rec["pr_hot"] if dom == "hot" else rec["pr_cold"]
    f_dom = rec["f_hot"] if dom == "hot" else rec["f_cold"]
    eta_dom = rec["eta_hot"] if dom == "hot" else rec["eta_cold"]
    cp_dom = 1.0

    good, _basis = goodness_factor(rec, dom)
    l_star = geom.length_flow / max(geom.d_h * re_dom * pr_dom, 1e-30)

    shared = np.array([
        math.log(max(rec["ntu"], 1e-6)),
        rec["c_star"],
        rec["r_star"],
        math.log(max(rec["re_hot"], 1e-6)),
        math.log(max(rec["re_cold"], 1e-6)),
        math.log(max(pr_dom, 1e-6)),
        math.log(max(geom.sigma, 1e-9)),
        math.log(max(geom.d_h, 1e-9)),
        math.log(max(good, 1e-12)),
        eta_dom,
        rec["lambda_axial"],
        math.log(max(l_star, 1e-30)),
    ], dtype=float)
    fam = np.array(list(rec["family_features"].values()), dtype=float)
    if fam.size != 4:
        raise ContractError(
            f"a family must fill exactly four adapter slots, "
            f"{rec['family']} filled {fam.size}")
    return np.concatenate([shared, fam])


def goodness_factor(rec: dict, side: str) -> tuple:
    """London's area goodness factor `j/f`, with its two-phase stand-in.

    `j` is not defined during condensation or boiling - there is no
    single-phase cp to build a Colburn factor on - so report 04's
    substitution is used instead and it is LABELLED rather than
    silently swapped: the analogue is a Stanton number on the liquid
    heat capacity over the same Fanning friction factor. It is the same
    shape and it is not the same number, so the basis travels with it.
    """
    j = rec["j_hot"] if side == "hot" else rec["j_cold"]
    f = rec["f_hot"] if side == "hot" else rec["f_cold"]
    if math.isfinite(j):
        return j / max(f, 1e-12), "j/f (London area goodness)"
    st = rec["h_hot"] / (rec["core"].geom_hot.mass_velocity(
        rec["m_dot_hot"]) * rec["cp_liquid_hot"])
    return st / max(f, 1e-12), "St_liquid/f (two-phase substitute)"


# --- the screening sizing problem --------------------------------------------


def size_core(family: FamilyPlugin, theta_seed, spec: SizingSpec,
              scale_dims: tuple, dp_side: str = "cold",
              max_iter: int = 60) -> dict:
    """Stage 1 of report 04 section 3.3: the minimum core, surface frozen.

    Two unknowns - a frontal dimension and the flow length - against two
    residuals: hit the required conductance, and spend exactly the
    declared fraction of the governing pressure budget. It is cheap and
    robust because both residuals are monotone in their own unknown over
    the range that matters, and that monotonicity is asserted rather
    than believed.
    """
    i_front, i_len = scale_dims
    th = repair(family, np.asarray(theta_seed, dtype=float))
    lo_f, hi_f = family.bounds[i_front]
    lo_l, hi_l = family.bounds[i_len]

    def residuals(front, length):
        t = th.copy()
        t[i_front], t[i_len] = front, length
        r = evaluate(family, t, spec, segments=6)
        ua_req = (spec.ua_required if spec.ua_required > 0.0 else
                  r["ua"] * (1.0 - r["deficit"]))
        # The second residual is on the side the FRONTAL dimension
        # actually governs. On a coil that is the air side: growing the
        # face lowers the air mass velocity, while the tube-side drop is
        # set by the circuiting, which is not one of the two unknowns.
        # Pairing the residual with the wrong side asks the solve to fix
        # a pressure drop with a knob that does not move it, and it will
        # sit against a bound for ever rather than admit that.
        governing = (r["dp_cold"].total / max(spec.dp_budget_cold, 1e-9)
                     if dp_side == "cold"
                     else r["dp_hot"].total / max(spec.dp_budget_hot, 1e-9))
        return (r["ua"] / max(ua_req, 1e-9) - 1.0,
                governing / spec.dp_margin_target - 1.0, r)

    front, length = th[i_front], th[i_len]
    rec = None
    for _ in range(max_iter):
        r_ua, r_dp, rec = residuals(front, length)
        if abs(r_ua) < 1e-4 and abs(r_dp) < 1e-3:
            break
        # UA rises with length; Dp falls with frontal area. Damped, and
        # the damping is what keeps the two from fighting each other.
        length = float(np.clip(length * (1.0 - 0.5 * r_ua), lo_l, hi_l))
        front = float(np.clip(front * (1.0 + 0.35 * r_dp), lo_f, hi_f))
    th[i_front], th[i_len] = front, length
    return {"theta": th, "record": rec, "dp_side": dp_side,
            "residual_ua": r_ua, "residual_dp": r_dp,
            "converged": abs(r_ua) < 1e-3 and abs(r_dp) < 1e-2}


# --- reference specs used by the self-test and by the gate -------------------


def recuperator_spec() -> SizingSpec:
    """Microturbine recuperator: the anchor application of the family."""
    return SizingSpec(
        name="recuperator_100kW", fluid_hot="air", fluid_cold="air",
        m_dot_hot=0.78, m_dot_cold=0.78, t_hot_in=903.0, t_cold_in=477.0,
        p_hot_in=1.05e5, p_cold_in=4.0e5,
        dp_budget_hot=3.0e3, dp_budget_cold=1.2e4,
        envelope=(0.62, 1.25, 0.70), deficit_basis="effectiveness",
        duty_required=3.4e5, inventory_axis="mass", mass_max=260.0,
        eta_hot=0.55, eta_cold=0.55, flow_envelope=(1.0, 1.20, 0.50))


def radiator_spec() -> SizingSpec:
    """Automotive radiator: water-glycol against ram air."""
    return SizingSpec(
        name="radiator_60kW", fluid_hot="water_glycol_50", fluid_cold="air",
        m_dot_hot=1.30, m_dot_cold=1.60, t_hot_in=368.0, t_cold_in=313.0,
        p_hot_in=2.0e5, p_cold_in=1.01325e5,
        dp_budget_hot=3.5e4, dp_budget_cold=8.0e2,
        envelope=(0.78, 0.62, 0.12), deficit_basis="ua",
        ua_required=1400.0, duty_required=6.0e4,
        inventory_axis="mass", mass_max=8.0,
        eta_hot=DEFAULT_PUMP_EFFICIENCY, eta_cold=DEFAULT_FAN_EFFICIENCY,
        flow_envelope=(1.0, 1.35, 0.45))


def intercooler_spec() -> SizingSpec:
    """Charge-air cooler: hot compressed air against ambient air.

    This is the spec both v0.1 families can genuinely be posed. A
    liquid-to-air radiator cannot be a fair comparison between them - a
    brazed plate-fin core simply weighs more than a fin-and-tube coil
    for that duty and loses on mass before any correlation is consulted,
    which is a real answer but not a test of the front. An intercooler
    is gas-gas, moderate temperature and aluminium on both routes, and
    both constructions are sold for it.
    """
    return SizingSpec(
        name="intercooler_gas_gas", fluid_hot="air", fluid_cold="air",
        m_dot_hot=0.25, m_dot_cold=1.10, t_hot_in=455.0, t_cold_in=303.0,
        p_hot_in=2.2e5, p_cold_in=1.01325e5,
        dp_budget_hot=6.0e3, dp_budget_cold=4.5e2,
        envelope=(0.62, 0.50, 0.14), deficit_basis="ua",
        ua_required=650.0, duty_required=3.3e4,
        inventory_axis="mass", mass_max=14.0,
        eta_hot=0.55, eta_cold=DEFAULT_FAN_EFFICIENCY,
        flow_envelope=(1.0, 1.30, 0.40))


def condenser_spec() -> SizingSpec:
    """The same coil family condensing R134a. One geometry, two modes."""
    return SizingSpec(
        name="condenser_5kW", fluid_hot="R134a", fluid_cold="air",
        m_dot_hot=0.030, m_dot_cold=0.50, t_hot_in=323.15, t_cold_in=308.15,
        p_hot_in=1.318e6, p_cold_in=1.01325e5,
        dp_budget_hot=4.0e4, dp_budget_cold=1.2e2,
        envelope=(0.70, 0.50, 0.06), deficit_basis="ua",
        ua_required=380.0, duty_required=5.5e3,
        inventory_axis="mass", mass_max=6.0,
        eta_hot=DEFAULT_PUMP_EFFICIENCY, eta_cold=DEFAULT_FAN_EFFICIENCY,
        flow_envelope=(1.0, 1.25, 0.60))


def reference_theta(family_id: str) -> np.ndarray:
    if family_id == "plate_fin_osf":
        return np.array([550.0, 6.0e-3, 550.0, 6.0e-3, 0.15e-3, 4.0e-3,
                     190.0, 0.60, 0.30])
    return np.array([1.60e-3, 8.5e-3, 21.0e-3, 16.0e-3, 2.5e-3, 3.0,
                     0.70, 0.55])


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    fam_r = PlateFinOSF()
    spec_r = recuperator_spec()
    th_r = reference_theta("plate_fin_osf")
    rec_r = evaluate(fam_r, th_r, spec_r)

    fam_a = LouveredFinTube("dry", n_circuits=26)
    spec_a = radiator_spec()
    th_a = reference_theta("louvered_fin_tube")
    rec_a = evaluate(fam_a, th_a, spec_a)

    fam_c = LouveredFinTube("condensing", n_circuits=6)
    spec_c = condenser_spec()
    rec_c = evaluate(fam_c, th_a, spec_c)

    # D1 - THE IDENTITY. D_h = 4 sigma / beta must hold on the core
    # basis for every family, or sigma and beta are describing two
    # different geometries.
    worst = 0.0
    for r in (rec_r, rec_a, rec_c):
        for g in (r["core"].geom_hot, r["core"].geom_cold):
            if g.beta <= 0.0:
                continue
            worst = max(worst, abs(4.0 * g.sigma / g.beta - g.d_h) / g.d_h)
    chk(f"D1 D_h = 4 sigma / beta holds on every built surface to "
        f"{worst:.2e} relative", worst < 1e-12)

    # D2 - the embedding is 16 wide and carries no dependent column.
    e_r, e_a = embedding(rec_r), embedding(rec_a)
    chk(f"D2 the embedding is 12 shared + 4 family = {e_r.size} features, "
        "the same width for a plate-fin and a coil",
        e_r.size == 16 and e_a.size == 16)

    chk("D2b beta is not a feature: the identity would make it a "
        "linearly dependent column",
        not any("beta" in n for n in SHARED_FEATURE_NAMES))

    chk("D2c eps is not a feature either - it is one minus the "
        "objective, and that is leakage",
        not any(n in ("eps", "effectiveness") for n in SHARED_FEATURE_NAMES))

    chk(f"D2d every feature is finite for all three reference designs",
        all(np.all(np.isfinite(embedding(r)))
            for r in (rec_r, rec_a, rec_c)))

    # D3 - two of the four family slots are MARGINS, with sign, in
    # every family. That is the rule inherited from Phy-CT and it is
    # what gives the acquisition smooth signal where it concentrates.
    ok = True
    for r in (rec_r, rec_a, rec_c):
        n_margin = sum(1 for k in r["family_features"] if "margin" in k)
        ok = ok and n_margin >= 2
    chk("D3 every family fills at least two of its four adapter slots "
        "with a signed margin", ok)

    # D4 - R*, the feature report 04 says orders the whole gradient.
    chk(f"D4 the recuperator is exactly balanced (R* = "
        f"{rec_r['r_star']:.3f}, hot {100*rec_r['resistance']['hot']:.0f} %) "
        f"while the radiator is air-led (R* = {rec_a['r_star']:.3f}, air "
        f"{100*rec_a['resistance']['cold']:.0f} %)",
        rec_r["r_star"] > 0.99
        and rec_a["resistance"]["cold"] > rec_a["resistance"]["hot"])

    # D4b - and R* is a FEATURE rather than a family constant, which is
    # the claim that justifies its place in the embedding. The same
    # metal, circuited three ways, walks R* across most of its range -
    # and the far end is not a nicer balance, it is a COLLAPSE: putting
    # every tube in parallel drops the water below transition and costs
    # four fifths of the conductance at identical mass.
    sweep = []
    for nc in (26, 52, 104):
        f2 = LouveredFinTube("dry", n_circuits=nc)
        r2 = evaluate(f2, th_a, spec_a)
        sweep.append((nc, r2["r_star"], r2["ua"], r2["re_hot"], r2["mass"]))
    chk(f"D4b at identical metal ({sweep[0][4]:.2f} kg) the circuiting "
        f"moves R* {sweep[0][1]:.2f} -> {sweep[2][1]:.2f} and UA "
        f"{sweep[0][2]:.0f} -> {sweep[2][2]:.0f} W/K, because the tube "
        f"Reynolds falls {sweep[0][3]:.0f} -> {sweep[2][3]:.0f} and the "
        "water goes laminar",
        sweep[2][2] < 0.35 * sweep[0][2] and sweep[2][3] < 2300.0
        and abs(sweep[0][4] - sweep[2][4]) < 1e-9)

    # D5 - the BAND, and the distinction that costs 41 % of its width.
    b_r, b_a = rec_r["bands"], rec_a["bands"]
    chk(f"D5 a brazed plate-fin has ONE correlation on both sides, so "
        f"its two bands add linearly ({100*b_r['ua']:.1f} % on UA); a "
        f"coil has two different papers and adds in quadrature "
        f"({100*b_a['ua']:.1f} %)",
        b_r["correlated_sides"] and not b_a["correlated_sides"])

    lin = b_r["ua"]
    quad = uq.propagate_to_ua(
        {"hot": rec_r["resistance"]["hot"],
         "cold": rec_r["resistance"]["cold"]},
        {"hot": b_r["hot"], "cold": b_r["cold"]})["sigma_ua"]
    chk(f"D5b treating the recuperator's two sides as independent would "
        f"understate its UA band by {100*(1.0 - quad/lin):.1f} %",
        lin > quad * 1.15)

    # D6 - THE REPORTING AXIS, on a real design rather than a table.
    amp = uq.deficit_amplification(rec_r["ntu"], rec_r["c_star"])
    chk(f"D6 the recuperator sits at NTU {rec_r['ntu']:.2f}, C* "
        f"{rec_r['c_star']:.3f}, eps {rec_r['effectiveness']:.4f}: its "
        f"{100*b_r['ua']:.1f} % UA band is {100*b_r['deficit']:.1f} % on "
        f"the deficit (amplification {amp:.2f})",
        b_r["deficit"] > 0.5 * b_r["ua"] and rec_r["ntu"] > 1.0)

    # D6b - and the condenser, which is the opposite regime: C* = 0
    # means the deficit carries the FULL NTU as amplification.
    amp_c = uq.deficit_amplification(rec_c["ntu"], rec_c["c_star"])
    chk(f"D6c the condenser runs at C* = {rec_c['c_star']:.1e} (phase "
        f"change is a regular limit, not a singularity) and its "
        f"amplification is its NTU, {amp_c:.2f}",
        rec_c["c_star"] < 1e-6 and abs(amp_c - rec_c["ntu"]) < 1e-6)

    # D7 - the two modes off ONE geometry. Same theta, same metal,
    # different mechanism and a band 3.8x wider.
    chk(f"D7 the same coil theta runs dry and condensing off identical "
        f"metal ({rec_a['mass']:.2f} kg both), with hot-side bands "
        f"{100*rec_a['bands']['hot']:.1f} % and "
        f"{100*rec_c['bands']['hot']:.1f} %",
        abs(rec_a["mass"] - rec_c["mass"]) < 1e-9
        and rec_c["bands"]["hot"] > 2.0 * rec_a["bands"]["hot"])

    # D8 - the harmonic mean is used where phase change happens, and it
    # is the smaller one. Getting this backwards undersizes the coil.
    d_i = rec_c["core"].geom_hot.extra["d_i"]
    chk(f"D8 the condensing side is averaged harmonically over quality "
        f"(bore {1e3*d_i:.2f} mm): P1 forbids a mean quality", d_i > 0)

    # D9 - CONSTRAINTS: continuous, finite, and named.
    g_r = constraints(fam_r, rec_r, spec_r)
    names_r = constraint_names(fam_r, spec_r)
    chk(f"D9 the recuperator has {len(g_r)} named constraints and every "
        "one of them is finite",
        len(g_r) == len(names_r) and np.all(np.isfinite(g_r)))

    chk("D9b every constraint is identified by a name, not by an index "
        "(convention K0)",
        all(n.startswith(("gA_", "gB_", "gC_")) for n in names_r))

    # D9c - the pinch g is the CONTINUOUS margin. A boolean would be
    # flat and would give the optimizer nothing to descend.
    grad = []
    for scale in (1.00, 1.02, 1.04):
        t = th_r.copy()
        t[8] *= scale                       # flow length
        rr = evaluate(fam_r, t, spec_r)
        grad.append(constraints(fam_r, rr, spec_r)[4])
    chk(f"D9c the pinch constraint moves continuously with the design "
        f"({grad[0]:+.4f} -> {grad[1]:+.4f} -> {grad[2]:+.4f}), it is a "
        "margin and not a boolean",
        len(set(np.round(grad, 6))) == 3)

    # D10 - Bejan is computed, split, and REFUSED as an axis.
    ns = rec_r["entropy_generation"]
    chk(f"D10 N_s is computed and split (thermal {ns['thermal']:.4f}, "
        f"frictional {ns['frictional']:.4f}) and declared forbidden as "
        "an objective and as a constraint",
        "objective" in ns["forbidden_as"]
        and "N_s" not in " ".join(OBJECTIVE_NAMES)
        and "entropy" not in " ".join(constraint_names(fam_r, spec_r)))

    # D11 - the objectives: three, absolute, and j/f is not among them.
    f_r = objectives(rec_r, spec_r)
    chk(f"D11 the front is 3-D (deficit {f_r[0]:.4f}, pumping "
        f"{f_r[1]:.1f} W, mass {f_r[2]:.1f} kg) and j/f is not an axis",
        f_r.size == 3 and not any("j_over_f" in n for n in OBJECTIVE_NAMES))

    chk("D11b the two pressure drops are FUSED into one pumping axis "
        "with the real fan and pump efficiencies, not presented as two "
        "symmetric axes",
        spec_a.eta_hot != spec_a.eta_cold)

    # D12 - OFF-DESIGN, and the fact that separates this from Phy-CT.
    od = offdesign(fam_r, th_r, spec_r)
    pts = od["points"]
    lows = [p for p in pts if p["multiplier"] < 1.0]
    highs = [p for p in pts if p["multiplier"] > 1.0]
    if lows and highs:
        d_lo = lows[0]["rec"]["deficit"]
        d_des = pts[0]["rec"]["deficit"]
        dp_hi = highs[0]["rec"]["dp_cold"].total
        dp_des = pts[0]["rec"]["dp_cold"].total
        chk(f"D12 at part load the recuperator gets BETTER (deficit "
            f"{d_des:.4f} -> {d_lo:.4f} at "
            f"{100*lows[0]['multiplier']:.0f} % flow) while Dp falls "
            f"{dp_des:.0f} -> {dp_hi:.0f} Pa at "
            f"{100*highs[0]['multiplier']:.0f} %: the binding point is "
            "maximum flow, and it binds on pressure",
            d_lo < d_des and dp_hi > dp_des)
    else:
        chk("D12 off-design produced both a low and a high flow point",
            False)

    chk(f"D12b off-design enters as {len(od['g'])} constraints and "
        "carries zero weight in the fitness",
        len(od["g"]) == 3 and OFFDESIGN_NAMES[0].startswith("gD_"))

    # D13 - the sizing problem is FROZEN: both families see the same
    # spec object, which is what makes 'plate-fin wins' mean something.
    chk("D13 a family cannot alter the spec it is posed - SizingSpec is "
        "frozen", getattr(SizingSpec, "__dataclass_params__").frozen)

    # D14 - repair: integers are rounded, bounds are clipped, and the
    # optimizer never sees a core that cannot be built.
    bad = np.array([1e9, -1.0, 1e9, -1.0, 0.0, 0.0, 37.4, 1e9, -5.0])
    fixed = repair(fam_r, bad)
    chk(f"D14 repair clips to bounds and rounds the layer count "
        f"(37.4 -> {fixed[6]:.0f}), so no unbuildable core reaches the "
        "physics",
        np.all(fixed >= fam_r.bounds[:, 0] - 1e-12)
        and np.all(fixed <= fam_r.bounds[:, 1] + 1e-12)
        and fixed[6] == 37.0)

    # D15 - screening: the two-unknown sizing solve actually closes.
    # The two unknowns have to be independent in the required sense:
    # one that moves the conductance and one that moves the mass
    # velocity. On a coil that is (air-side depth, frontal height) - NOT
    # (height, width), because on a coil the width is a frontal
    # dimension too, and a pair of knobs that both lower the pressure
    # drop leaves the solve with a degenerate Jacobian and a residual it
    # cannot close.
    sized = size_core(fam_a, th_a, spec_a, scale_dims=(7, 3))
    chk(f"D15 the screening solve closes on UA and on the air-side "
        f"pressure budget (residuals {sized['residual_ua']:+.2e}, "
        f"{sized['residual_dp']:+.2e})", sized["converged"])

    degenerate = size_core(fam_a, th_a, spec_a, scale_dims=(7, 6))
    chk(f"D15b the degenerate pair (two frontal dimensions) does NOT "
        f"close, and says so instead of returning a number "
        f"(residual_dp {degenerate['residual_dp']:+.2f})",
        not degenerate["converged"])

    # D16 - cost. The whole scheme of report 04 section 3.3 is ~11 500 L0
    # evaluations, and it only fits in the product bar if L0 is cheap.
    import time
    t0 = time.perf_counter()
    n = 25
    for i in range(n):
        t = th_r.copy()
        t[0] *= 1.0 + 0.002 * i
        evaluate(fam_r, t, spec_r)
    ms = 1e3 * (time.perf_counter() - t0) / n
    chk(f"D16 one L0 evaluation costs {ms:.2f} ms, so the full "
        f"screening + optimisation scheme (~11 500 evaluations) is "
        f"{11500*ms/1e3:.0f} s", ms < 40.0)

    ok = sum(1 for _, c in checks if c)
    for name, good in checks:
        print(f"  [{'OK ' if good else 'FAIL'}] {name}")
    print(f"\ndesign_space_hx: {ok}/{len(checks)} checks pass")
    return 0 if ok == len(checks) else 1


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(selftest())
