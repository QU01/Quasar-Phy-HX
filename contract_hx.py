#!/usr/bin/env python3
"""QUASAR Phy-HX - validator of the geometry contract `phyhx-1`.

The single boundary between layer 5a and everything downstream: the CAD
route (CadQuery/STEP), the voxel route (C#/PicoGK), the CFD mesher, and
the cycle orchestrator. Everything the geometry layer knows passes
through here and nothing else.

Inherited from Phy-AT and Phy-CT without argument:

  * **MAJOR in the identifier, and a consumer rejects the MAJOR it does
    not understand.** An incompatible change bumps MAJOR and breaks
    loudly, which is the correct failure.
  * **Own validator, no dependencies.** "A check that skips itself when
    an optional dependency is missing is not a check." No jsonschema, no
    pydantic: pure Python, so this file is also the rule reference for
    the C# project.
  * **The validator carries physics, not only shape.** Upstairs that
    means coprime blade counts and a clearance that must close when hot.
    Here it means the effectiveness has to agree with the NTU it is
    published beside, and a pinch that has gone negative is a rejection.

Three rules have no analogue upstairs, and they are the reason this file
exists rather than being a copy:

  1. **The full core is never emitted in B-rep.** A radiator core is
     4-5 million faces; a recuperator is a million. Layer 5a is the
     authority for LOD A, B and C and never generates D, and D is voxel
     only and only when the route is additive. Rule R9 rejects any
     document that claims otherwise - it is what stops somebody bringing
     down a workstation at three in the morning.

  2. **`core.pattern` is mandatory in every family, and it carries the
     parity lock against L0.** The area and volume obtained by
     multiplying the unit cell by its counts must reproduce the area and
     volume the thermal model used, to 0.5 %. This is the direct
     analogue of Phy-CT's `A_th_effective_with_fillets`, where the same
     decoupling cost 45 % in mass flow. Here it would cost the whole UA.

  3. **`surface_side` is a FIXED-LENGTH list of two**, `hot` and `cold`.
     Three-stream exchangers exist in cryogenics and are out of scope;
     generalising now would double every check for a case v0.1 does not
     serve. The day it is needed, the MAJOR goes up.

Usage:
    python contract_hx.py contract.json      # validates, exits 0/1
    from contract_hx import validate         # -> list of error strings
"""

from __future__ import annotations

import json
import math
import sys

SCHEMA_ID = "phyhx-1"
SCHEMA_MAJOR = 1
SCHEMA_MINOR = 0

# --- the six families, and the one that is reserved --------------------------

FAMILIES = ("louvered_flat_tube", "plate_fin", "primary_surface",
            "microtube_bank", "tpms", "shell_and_tube")

#: `shell_and_tube` is in the enumeration and NOT supported. Leaving it
#: out would let a caller invent the name later with different
#: semantics; naming it and refusing it is the honest reservation.
UNSUPPORTED_FAMILIES = ("shell_and_tube",)

ROUTES = ("cab_brazing", "vacuum_brazing", "furnace_brazing", "welded_foil",
          "diffusion_bonding", "AM_LPBF", "mechanical")

#: The only route that may emit a fully instantiated core, and then only
#: as voxel. Report 05 section 2.3.
ADDITIVE_ROUTES = ("AM_LPBF",)

LODS = ("A", "B", "C", "D")

#: Formats a level of detail is allowed to appear in. D is deliberately
#: missing B-rep: that absence IS rule R9.
LOD_FORMATS = {"A": ("step", "brep", "stl"),
               "B": ("step", "brep"),
               "C": ("step", "brep", "stl"),
               "D": ("stl", "voxel")}

#: The parity tolerance of report 05 section 2.2. It is frozen here rather
#: than read from the document so that a contract cannot widen its own
#: lock: the document declares the tolerance it used and the validator
#: checks that it is this one.
PARITY_TOLERANCE = 0.005

#: Minimum feature must be at least two voxels across (inherited from
#: Phy-AT's 5c rule; a one-voxel wall is not a wall).
VOXEL_RULE = 2.0

#: Which core material each route admits. Report 05 section 7.
ROUTE_MATERIALS = {
    "cab_brazing": ("AL3003", "AL4343", "AL6063"),
    "vacuum_brazing": ("SS347", "SS316L", "IN625", "HR120", "SS321"),
    "furnace_brazing": ("SS347", "SS316L", "AL3003"),
    "welded_foil": ("SS347", "SS316L", "IN625", "HR120"),
    "diffusion_bonding": ("SS316L", "SS347", "IN625"),
    "AM_LPBF": ("SS316L", "IN625", "IN718", "ALSI10MG"),
    "mechanical": ("AL3003", "CU", "CUNI9010"),
}

#: The design vector each family is allowed to publish. R3 checks that
#: the names match the declared family, which is how a theta from one
#: family wearing another family's label gets caught.
FAMILY_THETA = {
    "plate_fin": ("fins_per_metre_hot", "plate_spacing_hot",
                  "fins_per_metre_cold", "plate_spacing_cold",
                  "fin_thickness", "offset_length", "n_layers",
                  "core_width", "flow_length"),
    "louvered_flat_tube": ("fin_pitch", "collar_diameter", "tube_pitch_t",
                           "tube_pitch_l", "louver_pitch", "n_rows",
                           "core_width", "core_height"),
}

REQUIRED_TOP = (
    "schema", "design_vector", "derived", "core", "surface_side",
    "headers", "manifolds", "frame_casing", "thermal", "structural",
    "materials", "operating_envelope", "interfaces", "cfd",
    "manufacturing", "provenance", "run_meta",
)

REQUIRED_DERIVED = (
    "UA_W_per_K", "NTU", "epsilon", "C_star", "C_min_W_per_K", "duty_W",
    "dp_hot_Pa", "dp_cold_Pa", "lambda_axial", "pinch_K", "V_core_m3",
    "m_core_kg", "feasible", "closure_hot", "closure_cold", "source",
)

REQUIRED_SIDE = (
    "id", "fluid", "mode", "geometry", "n_layers", "closure_id",
    "declared_band", "area_htx_m2", "area_flow_m2", "area_frontal_m2",
    "length_flow_mm", "fin_efficiency",
)

REQUIRED_SIDE_GEOMETRY = ("kind", "D_h_mm", "sigma", "beta_m2_m3",
                          "D_h_definition")

REQUIRED_PATTERN = ("kind", "unit_cell_step_file", "basis_vectors_mm",
                    "counts", "phase_offsets", "A_side_from_pattern_m2",
                    "V_solid_from_pattern_m3", "parity_vs_L0")

REQUIRED_PARITY = ("A_hot_err", "A_cold_err", "V_err", "tolerance")

REQUIRED_MANUFACTURING = ("route", "t_min_wall_mm", "roughness", "voxel",
                          "print_features", "post_process",
                          "not_represented")

REQUIRED_ENVELOPE = ("design", "test", "transient", "life")

REQUIRED_PROVENANCE = ("closure_hot", "closure_cold", "wet_reduction_method",
                       "dh_convention", "maldistribution_model",
                       "long_conduction_model", "band_basis")


class ContractError(Exception):
    """The document violates the contract. Typed, per convention 3."""


class NotSupportedInV01(ContractError):
    """A family that is named and deliberately not served."""


# --- small helpers -----------------------------------------------------------


def _is_num(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) \
        and math.isfinite(float(x))


def _keys(obj, keys, where: str, errs: list) -> bool:
    if not isinstance(obj, dict):
        errs.append(f"{where}: expected an object, got {type(obj).__name__}")
        return False
    missing = [k for k in keys if k not in obj]
    if missing:
        errs.append(f"{where}: missing {', '.join(missing)}")
    return not missing


def _num(obj, key, where, errs, lo=None, hi=None):
    v = obj.get(key)
    if not _is_num(v):
        errs.append(f"{where}.{key}: not a finite number ({v!r})")
        return None
    v = float(v)
    if lo is not None and v < lo:
        errs.append(f"{where}.{key} = {v:g} is below {lo:g}")
    if hi is not None and v > hi:
        errs.append(f"{where}.{key} = {v:g} is above {hi:g}")
    return v


def _eps_counterflow(ntu: float, c_star: float) -> float:
    if ntu <= 0.0:
        return 0.0
    if abs(1.0 - c_star) < 1e-12:
        return ntu / (1.0 + ntu)
    u = math.exp(-ntu * (1.0 - c_star))
    return (1.0 - u) / (1.0 - c_star * u)


# =============================================================================
# the rules
# =============================================================================


def validate(doc: dict) -> list:
    """Every error found, as strings. Empty list means the document is
    a valid `phyhx-1`."""
    errs: list = []
    if not isinstance(doc, dict):
        return ["document is not an object"]
    _keys(doc, REQUIRED_TOP, "<top>", errs)

    _r0_schema(doc, errs)
    _r1_sides(doc, errs)
    _r2_pattern(doc, errs)
    _r3_family_theta(doc, errs)
    _r4_lod_and_route(doc, errs)
    _r5_materials(doc, errs)
    _r7_compliance(doc, errs)
    _r12_cfd(doc, errs)
    _r15_physics(doc, errs)
    _r17_manufacturing(doc, errs)
    _r22_headers_are_not_manifolds(doc, errs)
    _r24_provenance(doc, errs)
    _r25_annular_envelope(doc, errs)
    return errs


# --- R0: the schema block ----------------------------------------------------

def _r0_schema(doc, errs):
    sch = doc.get("schema")
    if not _keys(sch, ("id", "major", "minor", "family", "n_sides",
                       "lod_emitted"), "schema", errs):
        return
    if sch.get("id") != SCHEMA_ID:
        errs.append(f"R0a schema.id is {sch.get('id')!r}, not {SCHEMA_ID!r}")
    if sch.get("major") != SCHEMA_MAJOR:
        errs.append(
            f"R0a schema.major {sch.get('major')!r} is not {SCHEMA_MAJOR}: a "
            "consumer must REJECT a major it does not understand rather "
            "than read it optimistically")
    minor = sch.get("minor")
    if not isinstance(minor, int) or minor < 0 or minor > SCHEMA_MINOR:
        errs.append(
            f"R0b schema.minor {minor!r} is not an integer in [0, "
            f"{SCHEMA_MINOR}] - a minor above this reader's is a document "
            "written by a newer producer, and additive or not, this reader "
            "cannot promise it read all of it")

    fam = sch.get("family")
    if fam not in FAMILIES:
        errs.append(f"R0c schema.family {fam!r} is not one of {FAMILIES}")
    elif fam in UNSUPPORTED_FAMILIES:
        errs.append(
            f"R8 family {fam!r} is RESERVED and not supported in v0.1. It is "
            "named in the enumeration on purpose: leaving it out would let "
            "somebody invent the name later with different semantics")

    if sch.get("n_sides") != 2:
        errs.append(
            f"R1a schema.n_sides is {sch.get('n_sides')!r}; phyhx-1 is a "
            "two-stream contract by construction. Three-stream exchangers "
            "exist and are out of scope - the day they are not, the MAJOR "
            "goes up")

    lods = sch.get("lod_emitted")
    if not isinstance(lods, list) or not lods:
        errs.append("R0d schema.lod_emitted must be a non-empty list")
        return
    bad = [x for x in lods if x not in LODS]
    if bad:
        errs.append(f"R0d schema.lod_emitted has unknown levels {bad}")
    if "B" not in lods:
        errs.append(
            "R0e schema.lod_emitted must always contain 'B': the envelope "
            "plus pattern is the level every downstream consumer can read, "
            "and a contract that omits it has published a core nobody can "
            "assemble")


# --- R1: the two sides -------------------------------------------------------

def _r1_sides(doc, errs):
    sides = doc.get("surface_side")
    if not isinstance(sides, list):
        errs.append("R1 surface_side must be a list")
        return
    if len(sides) != 2:
        errs.append(
            f"R1 surface_side has {len(sides)} entries; it is a FIXED-length "
            "list of two")
        return
    ids = [s.get("id") if isinstance(s, dict) else None for s in sides]
    if sorted(str(i) for i in ids) != ["cold", "hot"]:
        errs.append(f"R1b surface_side ids are {ids}, not exactly "
                    "['hot', 'cold']")
    for s in sides:
        where = f"surface_side[{s.get('id')!r}]" if isinstance(s, dict) \
            else "surface_side[?]"
        if not _keys(s, REQUIRED_SIDE, where, errs):
            continue
        g = s.get("geometry")
        if not _keys(g, REQUIRED_SIDE_GEOMETRY, f"{where}.geometry", errs):
            continue
        d_h = _num(g, "D_h_mm", f"{where}.geometry", errs, lo=1e-6)
        sigma = _num(g, "sigma", f"{where}.geometry", errs, lo=0.0, hi=1.0)
        beta = _num(g, "beta_m2_m3", f"{where}.geometry", errs, lo=1e-9)
        if None not in (d_h, sigma, beta):
            # R10 - the identity, not a correlation. If it fails, sigma
            # and beta are describing two different geometries and every
            # area downstream is built on the discrepancy.
            lhs = 4.0 * sigma / beta * 1e3      # metres -> mm
            if abs(lhs - d_h) > 1e-6 * max(1.0, d_h):
                errs.append(
                    f"R10 {where}: D_h = 4 sigma / beta is an IDENTITY and "
                    f"it does not hold: 4*{sigma:g}/{beta:g} = {lhs:.6f} mm "
                    f"against a declared {d_h:.6f} mm")
        band = _num(s, "declared_band", where, errs, lo=0.0)
        if band is not None and band <= 0.0:
            errs.append(
                f"R11 {where}.declared_band is {band:g}: a closure with no "
                "declared band does not enter the joint front (report 04 "
                "contract 3), so it cannot appear in a contract either")
        if not s.get("closure_id"):
            errs.append(f"R11b {where}.closure_id is empty: the band above "
                        "belongs to a named correlation or to nothing")


# --- R2 / R9: the pattern and the repetition policy ---------------------------

def _r2_pattern(doc, errs):
    core = doc.get("core")
    if not _keys(core, ("envelope", "flow_arrangement", "n_passes",
                        "pattern", "compliance_strategy",
                        "expansion_joint"), "core", errs):
        return
    pat = core.get("pattern")
    if not _keys(pat, REQUIRED_PATTERN, "core.pattern", errs):
        return

    counts = pat.get("counts")
    if not isinstance(counts, list) or not counts \
            or not all(isinstance(c, int) and c >= 1 for c in counts):
        errs.append("R2a core.pattern.counts must be a non-empty list of "
                    "positive integers")
        counts = None

    par = pat.get("parity_vs_L0")
    if not _keys(par, REQUIRED_PARITY, "core.pattern.parity_vs_L0", errs):
        return
    tol = _num(par, "tolerance", "core.pattern.parity_vs_L0", errs)
    if tol is not None and abs(tol - PARITY_TOLERANCE) > 1e-12:
        errs.append(
            f"R2b core.pattern.parity_vs_L0.tolerance is {tol:g}; the lock "
            f"is frozen at {PARITY_TOLERANCE:g} and a document may not "
            "widen its own lock")
    for k in ("A_hot_err", "A_cold_err", "V_err"):
        v = _num(par, k, "core.pattern.parity_vs_L0", errs)
        if v is None:
            continue
        if abs(v) > PARITY_TOLERANCE:
            errs.append(
                f"R2 core.pattern.parity_vs_L0.{k} = {100*v:+.3f} % exceeds "
                f"the {100*PARITY_TOLERANCE:g} % lock: the area the physics "
                "used and the area the geometry produces are not the same "
                "number. In Phy-CT the same decoupling was worth 45 % in "
                "mass flow; here it is the whole UA")

    # R9 - the repetition policy, and the rule with no analogue upstairs.
    sch = doc.get("schema") or {}
    lods = sch.get("lod_emitted") or []
    arts = doc.get("manufacturing", {}).get("artifacts") or []
    for art in arts:
        lod = art.get("lod")
        fmt = str(art.get("format", "")).lower()
        if lod in LOD_FORMATS and fmt and fmt not in LOD_FORMATS[lod]:
            errs.append(
                f"R9 artifact {art.get('id')!r} emits LOD-{lod} as {fmt!r}. "
                f"LOD-{lod} may only be {LOD_FORMATS[lod]}"
                + (" - a fully instantiated core in B-rep is four to five "
                   "million faces and no downstream tool wants it"
                   if lod == "D" else ""))
    if "D" in lods and counts:
        prod = 1
        for c in counts:
            prod *= c
        if prod > 2000 and not any(
                a.get("lod") == "D" and str(a.get("format", "")).lower()
                in ("stl", "voxel") for a in arts):
            errs.append(
                f"R9b lod_emitted claims 'D' over {prod} cells with no "
                "voxel or STL artifact to carry it")


# --- R3: the family discriminant --------------------------------------------

def _r3_family_theta(doc, errs):
    sch = doc.get("schema") or {}
    fam = sch.get("family")
    dv = doc.get("design_vector")
    if not _keys(dv, ("family", "names", "values"), "design_vector", errs):
        return
    if dv.get("family") != fam:
        errs.append(
            f"R3a design_vector.family {dv.get('family')!r} does not match "
            f"schema.family {fam!r}")
    names = dv.get("names")
    values = dv.get("values")
    if not isinstance(names, list) or not isinstance(values, list):
        errs.append("R3b design_vector.names and .values must be lists")
        return
    if len(names) != len(values):
        errs.append(
            f"R3b design_vector has {len(names)} names and {len(values)} "
            "values")
    expect = FAMILY_THETA.get(fam)
    if expect is not None and tuple(names) != expect:
        errs.append(
            f"R3 design_vector.names do not match family {fam!r}. A theta "
            "from one family wearing another family's label produces a "
            f"plausible document that no consumer can build.\n     expected "
            f"{expect}\n     got      {tuple(names)}")


# --- R4: level of detail against the manufacturing route ---------------------

def _r4_lod_and_route(doc, errs):
    sch = doc.get("schema") or {}
    man = doc.get("manufacturing") or {}
    lods = sch.get("lod_emitted") or []
    route = man.get("route")
    if route is not None and route not in ROUTES:
        errs.append(f"R4a manufacturing.route {route!r} is not one of "
                    f"{ROUTES}")
        return
    additive = route in ADDITIVE_ROUTES
    if ("D" in lods) != additive:
        if additive:
            errs.append(
                f"R4 route {route!r} is additive but lod_emitted does not "
                "contain 'D': the full instantiated core is the print file, "
                "and an additive contract without it has nothing to print")
        else:
            errs.append(
                f"R4 lod_emitted contains 'D' with route {route!r}. LOD-D "
                "exists only for additive routes. On a brazed route the "
                "manufacturer works from dies and catalogued rolls and "
                "wants the surface table and the stack height, not a "
                "modelled core - a STEP with four million faces is a WORSE "
                "deliverable, not a better one")


# --- R5 / R6: materials against the envelope and the route -------------------

def _r5_materials(doc, errs):
    mat = doc.get("materials")
    if not _keys(mat, ("core", "casing"), "materials", errs):
        return
    pieces = [k for k in mat if isinstance(mat.get(k), dict)]
    if len(pieces) < 3:
        errs.append(
            f"R19 materials names {len(pieces)} pieces ({pieces}); a real "
            "exchanger carries at least three - core, joining material and "
            "casing - and collapsing them hides the one that actually "
            "limits the temperature")

    core_mat = mat.get("core") or {}
    env = doc.get("operating_envelope") or {}
    design = env.get("design") or {}
    t_hot = design.get("T_hot_in_C")
    t_max = core_mat.get("T_max_continuous_C")
    if _is_num(t_hot) and _is_num(t_max) and float(t_hot) > float(t_max):
        errs.append(
            f"R5 the core material {core_mat.get('id')!r} is rated to "
            f"{float(t_max):g} C continuous and the design hot inlet is "
            f"{float(t_hot):g} C")

    route = (doc.get("manufacturing") or {}).get("route")
    allowed = ROUTE_MATERIALS.get(route)
    if allowed and core_mat.get("id") not in allowed:
        errs.append(
            f"R6 route {route!r} does not admit core material "
            f"{core_mat.get('id')!r}; it admits {allowed}")


# --- R7: compliance against the route ----------------------------------------

def _r7_compliance(doc, errs):
    core = doc.get("core") or {}
    strategy = core.get("compliance_strategy")
    joint = core.get("expansion_joint")
    mount = (doc.get("frame_casing") or {}).get("mount")
    valid = ("brazed_rigid", "free_folded_cells", "floating_mount", "bellows")
    if strategy not in valid:
        errs.append(f"R7a core.compliance_strategy {strategy!r} is not one "
                    f"of {valid}")
        return
    if strategy == "brazed_rigid":
        floating = isinstance(mount, str) and "float" in mount
        if joint is None and not floating:
            errs.append(
                "R7 a brazed rigid core with neither an expansion joint nor "
                "a floating mount has nowhere to put its differential "
                "expansion. This is design input, not annotation: it is "
                "what separates a primary-surface core that survives 45 000 "
                "h from a plate-fin that cracks")


# --- R12 / R13: the two mandatory CFD cases ----------------------------------

def _r12_cfd(doc, errs):
    cfd = doc.get("cfd")
    if not _keys(cfd, ("cases",), "cfd", errs):
        return
    cases = cfd.get("cases")
    if not isinstance(cases, list):
        errs.append("R12 cfd.cases must be a list")
        return
    ids = [c.get("id") for c in cases if isinstance(c, dict)]
    for need in ("unit_cell", "porous_core"):
        if need not in ids:
            errs.append(
                f"R12 cfd.cases is missing {need!r}. Both are mandatory: the "
                "unit cell closes j and f, and the porous core is the only "
                "thing that sees MALDISTRIBUTION. The 1-D model assumes a "
                "uniform split between channels, the header never delivers "
                "one, and the penalty is convex - it always degrades "
                "effectiveness, never improves it. If the contract does not "
                "force somebody to look, nobody looks, and the design comes "
                "out optimistic systematically")

    for c in cases:
        if not isinstance(c, dict):
            continue
        if c.get("id") == "unit_cell":
            if c.get("geometry_lod") != "A":
                errs.append("R13a the unit_cell case must be built on LOD-A")
            per = c.get("periodicity") or {}
            if not per.get("vectors_mm"):
                errs.append(
                    "R13 the unit_cell case declares no periodicity vectors; "
                    "a periodic mesh whose periodicity is implied is a mesh "
                    "nobody can reproduce")
            if c.get("conjugate") is not True:
                errs.append(
                    "R13b the unit_cell case must be CONJUGATE: the "
                    "separating wall is what couples the two sides, and a "
                    "non-conjugate cell measures a surface, not an "
                    "exchanger")
            outs = c.get("outputs") or []
            for need in ("j", "f", "K_perm", "C_inertial"):
                if need not in outs:
                    errs.append(
                        f"R13c the unit_cell case does not output {need!r}, "
                        "which the porous core needs as its closure")
        if c.get("id") == "porous_core":
            if c.get("geometry_lod") != "B":
                errs.append("R13d the porous_core case must be built on "
                            "LOD-B")
            pc = c.get("porous_closure") or {}
            if pc.get("source") != "unit_cell":
                errs.append(
                    "R13e the porous_core closure must come from the "
                    "unit_cell case; a permeability from anywhere else is "
                    "an unvalidated number in the middle of the answer")
        if c.get("id") == "full_detail" and c.get("geometry_lod") != "D":
            errs.append("R13f the full_detail case is LOD-D or it is not "
                        "full detail")


# --- R14 / R15 / R16 / R20: the physics inside the validator ------------------

def _r15_physics(doc, errs):
    d = doc.get("derived")
    if not _keys(d, REQUIRED_DERIVED, "derived", errs):
        return
    ua = _num(d, "UA_W_per_K", "derived", errs, lo=0.0)
    ntu = _num(d, "NTU", "derived", errs, lo=0.0)
    eps = _num(d, "epsilon", "derived", errs, lo=0.0, hi=1.0)
    cs = _num(d, "C_star", "derived", errs, lo=0.0, hi=1.0)
    cmin = _num(d, "C_min_W_per_K", "derived", errs, lo=0.0)
    pinch = _num(d, "pinch_K", "derived", errs)

    if None not in (ua, ntu, cmin) and cmin > 0.0:
        want = ua / cmin
        if abs(want - ntu) > 1e-6 * max(1.0, want):
            errs.append(
                f"R20a derived.NTU = {ntu:.9g} but UA/C_min = {want:.9g}. "
                "The two came from different runs, or one of them was "
                "edited")

    arrangement = (doc.get("core") or {}).get("flow_arrangement")
    lam = _num(d, "lambda_axial", "derived", errs, lo=0.0)
    if None not in (ntu, eps, cs) and arrangement == "counterflow":
        # The ceiling is physical and absolute: no counterflow exchanger
        # beats the ideal relation at its own NTU and C*. Axial wall
        # conduction can only push it DOWN, so the check is an
        # inequality and not an equality - writing it as an equality is
        # what this rule did first, and it rejected two perfectly good
        # contracts whose only sin was carrying a conduction penalty.
        want = _eps_counterflow(ntu, cs)
        if eps > want + 1e-9:
            errs.append(
                f"R20 derived.epsilon = {eps:.9g} EXCEEDS the ideal "
                f"counterflow value {want:.9g} at NTU {ntu:.6g}, C* "
                f"{cs:.6g}. Nothing can do that; the document was "
                "assembled from two different runs, or a number was edited")
        elif lam is not None and lam <= 1e-12 and abs(want - eps) > 1e-6:
            errs.append(
                f"R20b derived.epsilon = {eps:.9g} is below the ideal "
                f"{want:.9g} with lambda_axial = 0. With no declared "
                "degradation there is nothing to pay for the gap")
        elif lam is not None and lam > 0.0:
            drop = want - eps
            # Kroeger's balanced form bottoms out at eps = 0.5; a
            # degradation deeper than that is not axial conduction.
            if eps < 0.5 * want - 1e-9:
                errs.append(
                    f"R20c derived.epsilon = {eps:.9g} sits "
                    f"{100*drop/want:.1f} % below the ideal {want:.9g}. "
                    f"lambda = {lam:.4g} cannot buy that: the balanced "
                    "Kroeger limit is half the ideal, and past it the "
                    "shortfall is coming from somewhere undeclared")

    if pinch is not None and pinch <= 0.0:
        errs.append(
            f"R16 derived.pinch_K = {pinch:g}: a temperature cross inside "
            "the core is a DESIGN ANSWER, not a number to publish. "
            "Convention T7 makes it a rejection")

    env = (doc.get("operating_envelope") or {}).get("design") or {}
    t_h, t_c = env.get("T_hot_in_C"), env.get("T_cold_in_C")
    if _is_num(t_h) and _is_num(t_c) and float(t_h) <= float(t_c):
        errs.append(
            f"R15 the hot inlet ({float(t_h):g} C) is not hotter than the "
            f"cold inlet ({float(t_c):g} C). Convention S2: 'hot' is the "
            "stream that GIVES UP heat, always")


# --- R17 / R18 / R21: manufacturing ------------------------------------------

def _r17_manufacturing(doc, errs):
    man = doc.get("manufacturing")
    if not _keys(man, REQUIRED_MANUFACTURING, "manufacturing", errs):
        return
    t_min = _num(man, "t_min_wall_mm", "manufacturing", errs, lo=0.0)

    rough = man.get("roughness") or {}
    for k in ("eps_friction_um", "eps_heat_um"):
        if k not in rough:
            errs.append(
                f"R21 manufacturing.roughness is missing {k!r}. TWO "
                "roughnesses, not one: the measurement is explicit that a "
                "single relative roughness cannot simultaneously match the "
                "friction factor and the Nusselt number. They may start "
                "equal; collapsing them and un-collapsing them later is a "
                "MAJOR change")

    vox = man.get("voxel") or {}
    print_mm = vox.get("print_mm")
    if t_min is not None and _is_num(print_mm):
        if float(print_mm) > t_min / VOXEL_RULE + 1e-12:
            errs.append(
                f"R18 the print voxel {float(print_mm):g} mm cannot resolve "
                f"a {t_min:g} mm wall: the smallest feature must be at "
                f"least {VOXEL_RULE:g} voxels across, so the voxel must be "
                f"<= {t_min/VOXEL_RULE:g} mm")

    # The thinnest thing the geometry actually declares must be buildable.
    for s in doc.get("surface_side") or []:
        if not isinstance(s, dict):
            continue
        g = s.get("geometry") or {}
        t = g.get("t_mm")
        if _is_num(t) and t_min is not None and float(t) < t_min - 1e-12:
            errs.append(
                f"R17 surface_side[{s.get('id')!r}] declares a {float(t):g} "
                f"mm feature against a route minimum of {t_min:g} mm")

    nr = man.get("not_represented")
    if not isinstance(nr, list):
        errs.append(
            "R23 manufacturing.not_represented must be a list, even an "
            "empty one. What an artifact does NOT contain is contract data: "
            "a consumer that discovers it by opening the file has been "
            "misled by omission")


# --- R22: a header is not a manifold -----------------------------------------

def _r22_headers_are_not_manifolds(doc, errs):
    """The confusion this rule exists to prevent is common and expensive.

    A HEADER is the volume that distributes into the layers or tubes,
    and it is a perforated pressure structure: its check is ligament
    efficiency and opening reinforcement. A MANIFOLD is external piping
    and its check is nozzle loading. Mixing them means nobody ever
    checks the ligament.
    """
    heads = doc.get("headers") or {}
    for side in ("hot", "cold"):
        h = heads.get(side)
        if not isinstance(h, dict):
            errs.append(f"R22a headers.{side} is missing")
            continue
        for need in ("ligament_efficiency", "n_openings", "t_wall_mm"):
            if need not in h:
                errs.append(
                    f"R22 headers.{side} has no {need!r}: a header is a "
                    "PERFORATED PRESSURE STRUCTURE and that is what its "
                    "check is about")
        if "DN" in h:
            errs.append(
                f"R22b headers.{side} carries a DN, which is piping. That "
                "belongs in `manifolds`, and putting it here is exactly how "
                "the ligament check goes unperformed")

    mans = doc.get("manifolds") or {}
    modes = {s.get("mode") for s in (doc.get("surface_side") or [])
             if isinstance(s, dict)}
    two_phase = bool(modes & {"boiling", "condensing"})
    if two_phase and mans.get("distributor") is None:
        errs.append(
            "R22c a side changes phase and manifolds.distributor is null. "
            "A two-phase feed without a distributor maldistributes by "
            "construction, and the 1-D model will not see it")


# --- R24: the declared method fields -----------------------------------------

def _r24_provenance(doc, errs):
    prov = doc.get("provenance")
    if not _keys(prov, REQUIRED_PROVENANCE, "provenance", errs):
        return
    if prov.get("band_basis") not in ("own", "foreign", "mixed"):
        errs.append(
            "R24 provenance.band_basis must say whether the declared bands "
            "were measured on the correlations' OWN fitting sets or on a "
            "FOREIGN database. A two-phase band from its own paper is "
            "roughly half the width of the same correlation judged by "
            "somebody else, and the contract must say which one it carries")


# --- R25: an envelope that says it was wound ---------------------------------

#: The two envelope kinds a `phyhx-1` core may declare. `box` is the
#: flat stack; `annulus_involute` is the same stack wound around the
#: machine axis on involute parting sheets.
ENVELOPE_KINDS = ("box", "annulus_involute")

#: What an annular envelope must carry on top of `L_mm, W_mm, H_mm`.
REQUIRED_ANNULUS = ("r_inner_mm", "r_outer_mm", "r_base_mm", "n_periods",
                    "stack_period_mm", "bend_radius_min_mm",
                    "bend_radius_required_mm", "L_header_cold_in_mm",
                    "L_header_cold_out_mm", "L_total_mm")

#: The measured errors of the wrap against the flat cell (R25e).
ANNULAR_PARITY_KEYS = ("channel_area_err", "channel_perimeter_err",
                       "sheet_arc_err", "sheet_gap_err", "rim_radius_err",
                       "frontal_area_err")

#: Relative slack on the three wrap identities. They are exact in the
#: producer; this is what survives a millimetre round trip through JSON.
ANNULUS_IDENTITY_RTOL = 1.0e-6


def _r25_annular_envelope(doc, errs):
    """An annular envelope is three identities, not three free radii.

    A box can be any box. An annulus that claims to be the SAME core the
    thermal model rated can not be any annulus: the stack has to close
    on its base circle, the sheet has to reach the rim, and the two
    together are what make `W * H = pi (r_o^2 - r_i^2)`. A document
    whose radii were edited by hand - to fit a casing, say - still
    carries the UA of the core that no longer fits inside it, and that
    is the decoupling this rule rejects.
    """
    core = doc.get("core")
    env = core.get("envelope") if isinstance(core, dict) else None
    if not isinstance(env, dict):
        return
    kind = env.get("kind")
    if kind not in ENVELOPE_KINDS:
        errs.append(
            f"R25a core.envelope.kind is {kind!r}, not one of "
            f"{ENVELOPE_KINDS}: a reader that does not know how the "
            "envelope is shaped cannot place the pattern in it")
        return
    if kind != "annulus_involute":
        return

    where = "core.envelope"
    if not _keys(env, ("L_mm", "W_mm", "H_mm") + REQUIRED_ANNULUS, where,
                 errs):
        return
    v = {k: _num(env, k, where, errs, lo=0.0)
         for k in ("L_mm", "W_mm", "H_mm") + REQUIRED_ANNULUS}
    if any(x is None for x in v.values()):
        return
    r_i, r_o, r_b = v["r_inner_mm"], v["r_outer_mm"], v["r_base_mm"]
    if not 0.0 < r_b < r_i < r_o:
        errs.append(
            f"R25b the radii must be ordered r_base < r_inner < r_outer; "
            f"got {r_b:g} / {r_i:g} / {r_o:g} mm. A base circle outside "
            "the bore is a stack too tall to be wound into it")
        return

    def off(got, want):
        return abs(got - want) > ANNULUS_IDENTITY_RTOL * max(abs(want), 1.0)

    circ = 2.0 * math.pi * r_b
    if off(v["H_mm"], circ) \
            or off(v["n_periods"] * v["stack_period_mm"], circ):
        errs.append(
            f"R25c the stack does not close: H_mm = {v['H_mm']:.6g} and "
            f"n_periods * stack_period_mm = "
            f"{v['n_periods'] * v['stack_period_mm']:.6g} must both equal "
            f"2 pi r_base_mm = {circ:.6g}. A stack that is not a whole "
            "turn of its base circle leaves a wedge nobody rated")
    if abs(v["n_periods"] - round(v["n_periods"])) > 1e-9 \
            or v["n_periods"] < 1:
        errs.append(
            f"R25c n_periods is {v['n_periods']!r}; the wound stack is a "
            "whole number of hot-plus-cold layer pairs")
    if off(r_o * r_o - r_i * r_i, 2.0 * r_b * v["W_mm"]):
        errs.append(
            f"R25d the sheet does not reach the rim: r_outer^2 - r_inner^2 "
            f"= {r_o * r_o - r_i * r_i:.6g} mm2 but 2 r_base W_mm = "
            f"{2.0 * r_b * v['W_mm']:.6g} mm2. With the closing identity "
            "this is W * H = pi (r_o^2 - r_i^2): the frontal area the "
            "physics used and the annulus that gets built must be the "
            "same number")
    bend = math.sqrt(r_i * r_i - r_b * r_b)
    if off(v["bend_radius_min_mm"], bend):
        errs.append(
            f"R25f bend_radius_min_mm is {v['bend_radius_min_mm']:.6g}; "
            f"the involute's radius of curvature at the bore is "
            f"sqrt(r_inner^2 - r_base^2) = {bend:.6g}")
    elif v["bend_radius_min_mm"] < v["bend_radius_required_mm"] \
            * (1.0 - ANNULUS_IDENTITY_RTOL):
        errs.append(
            f"R25f the sheet is bent to {v['bend_radius_min_mm']:.3g} mm "
            f"at the bore and the fin needs "
            f"{v['bend_radius_required_mm']:.3g} mm: a finned layer "
            "wound tighter than that buckles its fins shut, and the "
            "free-flow area in this document is the unbuckled one")
    total = v["L_mm"] + v["L_header_cold_in_mm"] + v["L_header_cold_out_mm"]
    if off(v["L_total_mm"], total):
        errs.append(
            f"R25g L_total_mm is {v['L_total_mm']:.6g} but the core plus "
            f"its two bore windows is {total:.6g}: the length a "
            "neighbour stacks against must include the headers")

    if core.get("flow_arrangement") != "counterflow" \
            or core.get("n_passes") != 1:
        errs.append(
            "R25h an involute wrap is single-pass counterflow by "
            "construction - both streams run along the machine axis - "
            f"and this core declares {core.get('flow_arrangement')!r} "
            f"with n_passes = {core.get('n_passes')!r}")

    par = (core.get("pattern") or {}).get("parity_annular_vs_flat")
    if not isinstance(par, dict):
        errs.append(
            "R25e core.pattern.parity_annular_vs_flat is missing: an "
            "annular envelope keeps the flat core's UA only because the "
            "wrap is an isometry, and that has to be MEASURED on the "
            "mapped cell and published, not assumed from the algebra")
        return
    tol = par.get("tolerance")
    if not _is_num(tol) or abs(tol - PARITY_TOLERANCE) > 1e-12:
        errs.append(
            f"R25e parity_annular_vs_flat.tolerance is {tol!r}; it is the "
            f"same frozen lock as parity_vs_L0, {PARITY_TOLERANCE:g}")
    for k in ANNULAR_PARITY_KEYS:
        x = par.get(k)
        if not _is_num(x):
            errs.append(f"R25e parity_annular_vs_flat has no numeric {k!r}")
        elif abs(x) > PARITY_TOLERANCE:
            errs.append(
                f"R25e parity_annular_vs_flat.{k} = {100 * x:+.3f} % "
                f"exceeds the {100 * PARITY_TOLERANCE:g} % lock: the "
                "wound cell is not the cell the thermal model rated")


def validate_or_raise(doc: dict) -> None:
    errs = validate(doc)
    if errs:
        raise ContractError(f"{len(errs)} contract error(s):\n  - "
                            + "\n  - ".join(errs))


# =============================================================================
# A minimal valid document, and the battery of broken ones
# =============================================================================


def minimal_valid() -> dict:
    """The smallest document this validator accepts.

    Hand-written rather than generated, and that is deliberate twice
    over. It keeps this module free of dependencies - it cannot import
    the geometry layer to get a specimen - and it makes the required
    shape readable: this literal IS the specification of what a
    `phyhx-1` must contain.
    """
    ntu, cs = 4.0, 1.0
    eps = _eps_counterflow(ntu, cs)
    ua = 4000.0
    return {
        "schema": {"id": SCHEMA_ID, "major": SCHEMA_MAJOR,
                   "minor": SCHEMA_MINOR, "family": "plate_fin",
                   "n_sides": 2, "lod_emitted": ["A", "B", "C"]},
        "design_vector": {"family": "plate_fin",
                          "names": list(FAMILY_THETA["plate_fin"]),
                          "values": [700.0, 5e-3, 700.0, 5e-3, 1.5e-4,
                                     4e-3, 100.0, 0.4, 0.3]},
        "derived": {
            "UA_W_per_K": ua, "NTU": ntu, "epsilon": eps, "C_star": cs,
            "C_min_W_per_K": ua / ntu, "duty_W": 1.0e5,
            "dp_hot_Pa": 1200.0, "dp_cold_Pa": 900.0,
            "lambda_axial": 0.0, "pinch_K": 12.0,
            "V_core_m3": 0.05, "m_core_kg": 40.0, "feasible": True,
            "closure_hot": "manglik-bergles-j",
            "closure_cold": "manglik-bergles-j",
            "source": "hand-written minimal specimen"},
        "core": {
            "envelope": {"kind": "box", "L_mm": 300.0, "W_mm": 400.0,
                         "H_mm": 520.0},
            "flow_arrangement": "counterflow", "n_passes": 1,
            "pattern": {
                "kind": "lattice_3d",
                "unit_cell_step_file": "cell_A.step",
                "basis_vectors_mm": [[1.43, 0, 0], [0, 10.4, 0],
                                     [0, 0, 4.0]],
                "counts": [280, 50, 75],
                "phase_offsets": [[0, 0, 0], [0, 5.2, 2.0]],
                "A_side_from_pattern_m2": {"hot": 90.0, "cold": 90.0},
                "V_solid_from_pattern_m3": 5.0e-3,
                "parity_vs_L0": {"A_hot_err": 0.0, "A_cold_err": 0.0,
                                 "V_err": -0.0013,
                                 "tolerance": PARITY_TOLERANCE}},
            "compliance_strategy": "brazed_rigid",
            "expansion_joint": None},
        "surface_side": [
            {"id": "hot", "fluid": "air", "mode": "dry",
             "geometry": {"kind": "offset_strip_fin", "D_h_mm": 2.0,
                          "D_h_definition": "Manglik-Bergles offset-strip",
                          "sigma": 0.8, "beta_m2_m3": 1600.0, "t_mm": 0.15},
             "n_layers": 50, "closure_id": "manglik-bergles-j",
             "declared_band": 0.20, "area_htx_m2": 90.0,
             "area_flow_m2": 0.16, "area_frontal_m2": 0.2,
             "length_flow_mm": 300.0, "fin_efficiency": 0.92},
            {"id": "cold", "fluid": "air", "mode": "dry",
             "geometry": {"kind": "offset_strip_fin", "D_h_mm": 2.0,
                          "D_h_definition": "Manglik-Bergles offset-strip",
                          "sigma": 0.8, "beta_m2_m3": 1600.0, "t_mm": 0.15},
             "n_layers": 50, "closure_id": "manglik-bergles-j",
             "declared_band": 0.20, "area_htx_m2": 90.0,
             "area_flow_m2": 0.16, "area_frontal_m2": 0.2,
             "length_flow_mm": 300.0, "fin_efficiency": 0.92}],
        "headers": {
            "hot": {"kind": "tank_D", "t_wall_mm": 2.0,
                    "ligament_efficiency": 0.42, "n_openings": 50},
            "cold": {"kind": "tank_D", "t_wall_mm": 2.0,
                     "ligament_efficiency": 0.42, "n_openings": 50},
            "joint_to_core": "brazed_lap"},
        "manifolds": {"hot": {"inlet": {"DN": 80}, "outlet": {"DN": 80}},
                      "cold": {"inlet": {"DN": 80}, "outlet": {"DN": 80}},
                      "distributor": None,
                      "maldistribution_target": 0.05},
        "frame_casing": {"kind": "welded_box", "t_shell_mm": 3.0,
                         "insulation_mm": 25,
                         "mount": "three_point_floating",
                         "envelope_limit_mm": [620.0, 1250.0, 700.0]},
        "thermal": {"T_hot_in_K": 903.0, "T_cold_in_K": 477.0},
        "structural": {"pressure": "see structures_hx"},
        "materials": {
            "core": {"id": "SS347", "form": "foil", "t_mm": 0.15,
                     "T_max_continuous_C": 650.0},
            "filler": {"id": "BNi-2", "process": "vacuum_brazing"},
            "casing": {"id": "SS321", "form": "plate"}},
        "operating_envelope": {
            "design": {"P_hot_bar": 1.05, "P_cold_bar": 4.0,
                       "T_hot_in_C": 630.0, "T_cold_in_C": 204.0,
                       "mdot_hot": 0.78, "mdot_cold": 0.78},
            "test": {"kind": "hydrostatic", "factor": 1.3, "P_bar": 5.2},
            "transient": {"startup_rate_K_per_s": 8.0,
                          "dT_plate_to_plate_K": 83.3,
                          "n_cycles_design": 8000},
            "life": {"target_h": 45000, "overhaul_h": 11000}},
        "interfaces": {"flanges": "EN1092-1"},
        "cfd": {"cases": [
            {"id": "unit_cell", "geometry_lod": "A", "conjugate": True,
             "periodicity": {"kind": "translational",
                             "vectors_mm": [[1.43, 0, 0], [0, 10.4, 0]]},
             "outputs": ["j", "f", "Nu", "K_perm", "C_inertial"]},
            {"id": "porous_core", "geometry_lod": "B",
             "porous_closure": {"source": "unit_cell"}}]},
        "manufacturing": {
            "route": "vacuum_brazing", "t_min_wall_mm": 0.15,
            "roughness": {"Ra_um": 0.8, "eps_friction_um": 0.8,
                          "eps_heat_um": 0.8},
            "voxel": {"dev_mm": 0.075, "print_mm": 0.075},
            "print_features": None,
            "post_process": ["leak_test_He"],
            "artifacts": [{"id": "cell_A", "lod": "A", "format": "step"},
                          {"id": "envelope_B", "lod": "B",
                           "format": "step"}],
            "not_represented": ["the full core"]},
        "provenance": {
            "closure_hot": "manglik-bergles-j",
            "closure_cold": "manglik-bergles-j",
            "wet_reduction_method": "threlkeld_enthalpy_potential",
            "dh_convention": "Manglik-Bergles offset-strip",
            "maldistribution_model": "none_in_L0_declared",
            "long_conduction_model": "kroeger_balanced",
            "band_basis": "own"},
        "run_meta": {"python": "3.12", "cadquery": False,
                     "schema": f"{SCHEMA_ID} {SCHEMA_MAJOR}."
                               f"{SCHEMA_MINOR}"},
    }


def annular_specimen(doc: dict | None = None) -> dict:
    """`minimal_valid()` wound into an annulus, by hand.

    The box specimen is `W x H = 400 x 520 mm`. Closing the stack fixes
    the base radius, a chosen bore fixes the rim, and the pattern counts
    do not move - which is the point of the wrap, and why this specimen
    can be derived from the flat one with four lines of arithmetic.
    """
    d = minimal_valid() if doc is None else doc
    env = d["core"]["envelope"]
    w, h, length = env["W_mm"], env["H_mm"], env["L_mm"]
    r_b = h / (2.0 * math.pi)
    r_i = 120.0
    r_o = math.sqrt(r_i * r_i + 2.0 * r_b * w)
    n_periods = 50
    d["core"]["envelope"] = {
        "kind": "annulus_involute", "L_mm": length, "W_mm": w, "H_mm": h,
        "r_inner_mm": r_i, "r_outer_mm": r_o, "r_base_mm": r_b,
        "n_periods": n_periods, "stack_period_mm": h / n_periods,
        "bend_radius_min_mm": math.sqrt(r_i * r_i - r_b * r_b),
        "bend_radius_required_mm": 4.0 * h / n_periods / 2.0,
        "L_header_cold_in_mm": 140.0, "L_header_cold_out_mm": 140.0,
        "L_total_mm": length + 280.0}
    d["core"]["pattern"]["parity_annular_vs_flat"] = {
        "channel_area_err": 4e-8, "channel_perimeter_err": 4e-9,
        "sheet_arc_err": -1e-9, "sheet_gap_err": 2e-6,
        "rim_radius_err": 1e-12, "frontal_area_err": 0.0,
        "tolerance": PARITY_TOLERANCE}
    return d


#: Every entry is (rule, what it protects, mutation). A validator that
#: has only ever seen good contracts has demonstrated nothing.
def _broken_cases():
    def m(fn, rule, why):
        return (rule, why, fn)

    def set_major(d):
        d["schema"]["major"] = 2

    def three_sides(d):
        d["surface_side"].append(dict(d["surface_side"][0], id="third"))

    def rename_side(d):
        d["surface_side"][1]["id"] = "warm"

    def widen_lock(d):
        d["core"]["pattern"]["parity_vs_L0"]["tolerance"] = 0.05

    def break_parity(d):
        d["core"]["pattern"]["parity_vs_L0"]["A_hot_err"] = 0.012

    def wrong_theta(d):
        d["design_vector"]["names"] = list(
            FAMILY_THETA["louvered_flat_tube"])
        d["design_vector"]["values"] = [0.0] * 8

    def lod_d_on_brazing(d):
        d["schema"]["lod_emitted"].append("D")

    def core_in_brep(d):
        d["manufacturing"]["artifacts"].append(
            {"id": "core_full", "lod": "D", "format": "step"})

    def material_too_cold(d):
        d["operating_envelope"]["design"]["T_hot_in_C"] = 850.0

    def wrong_material_for_route(d):
        d["materials"]["core"]["id"] = "AL3003"

    def rigid_and_rigid(d):
        d["frame_casing"]["mount"] = "bolted_rigid"

    def shell_and_tube(d):
        d["schema"]["family"] = "shell_and_tube"

    def no_porous_case(d):
        d["cfd"]["cases"] = [d["cfd"]["cases"][0]]

    def non_conjugate_cell(d):
        d["cfd"]["cases"][0]["conjugate"] = False

    def break_identity(d):
        d["surface_side"][0]["geometry"]["sigma"] = 0.5

    def no_band(d):
        d["surface_side"][0]["declared_band"] = 0.0

    def negative_pinch(d):
        d["derived"]["pinch_K"] = -3.0

    def impossible_epsilon(d):
        d["derived"]["epsilon"] = 0.95

    def ntu_from_another_run(d):
        d["derived"]["NTU"] = 4.4

    def cold_hotter_than_hot(d):
        d["operating_envelope"]["design"]["T_cold_in_C"] = 700.0

    def one_roughness(d):
        d["manufacturing"]["roughness"].pop("eps_heat_um")

    def voxel_too_coarse(d):
        d["manufacturing"]["voxel"]["print_mm"] = 0.14

    def header_with_a_dn(d):
        d["headers"]["hot"]["DN"] = 80

    def two_phase_without_distributor(d):
        d["surface_side"][0]["mode"] = "condensing"

    def prose_not_represented(d):
        # Not a missing key - a PRESENT one of the wrong shape, which is
        # the version that slips through a shallow check. Dropping the
        # key is caught by the required-keys pass and never reaches R23.
        d["manufacturing"]["not_represented"] = "the full core"

    def no_lod_b(d):
        d["schema"]["lod_emitted"] = ["A", "C"]

    return [
        m(set_major, "R0a", "a MAJOR the reader does not understand"),
        m(three_sides, "R1", "a third stream"),
        m(rename_side, "R1b", "a side that is not hot or cold"),
        m(widen_lock, "R2b", "a document widening its own parity lock"),
        m(break_parity, "R2", "a pattern that does not reproduce the area"),
        m(wrong_theta, "R3", "an OSF theta wearing another family's label"),
        m(lod_d_on_brazing, "R4", "LOD-D on a brazed route"),
        m(core_in_brep, "R9", "the full core emitted as B-rep"),
        m(material_too_cold, "R5", "347 at 850 C"),
        m(wrong_material_for_route, "R6", "aluminium in a vacuum braze"),
        m(rigid_and_rigid, "R7", "a rigid core on a rigid mount"),
        m(shell_and_tube, "R8", "a family reserved and not served"),
        m(no_porous_case, "R12", "no maldistribution case"),
        m(non_conjugate_cell, "R13b", "a unit cell that is not conjugate"),
        m(break_identity, "R10", "D_h = 4 sigma / beta violated"),
        m(no_band, "R11", "a closure competing with no declared band"),
        m(negative_pinch, "R16", "a temperature cross inside the core"),
        m(impossible_epsilon, "R20", "an eps above the ideal counterflow"),
        m(ntu_from_another_run, "R20a", "NTU and UA/C_min disagreeing"),
        m(cold_hotter_than_hot, "R15", "the cold stream hotter than hot"),
        m(one_roughness, "R21", "one roughness instead of two"),
        m(voxel_too_coarse, "R18", "a voxel that cannot resolve the wall"),
        m(header_with_a_dn, "R22b", "a header wearing piping data"),
        m(two_phase_without_distributor, "R22c",
          "a phase-changing feed with no distributor"),
        m(prose_not_represented, "R23", "an omission declared as prose"),
        m(no_lod_b, "R0e", "a contract with no envelope and pattern"),
    ]


#: The annular battery. It is a SECOND list on purpose: the first one is
#: counted by name in the conventions, and a rule added for a new
#: envelope kind does not get to change a number other people quote.
#: Same shape, same discipline, its own count.
def _broken_annular_cases():
    # The annular cases wind the specimen first and break it second: an
    # annulus has more ways to be wrong than a box, and every one of
    # them leaves the box keys looking healthy.
    def unknown_envelope(d):
        d["core"]["envelope"]["kind"] = "cylinder"

    def annulus_fitted_by_hand(d):
        annular_specimen(d)
        d["core"]["envelope"]["r_outer_mm"] -= 15.0

    def annulus_not_closed(d):
        annular_specimen(d)
        d["core"]["envelope"]["n_periods"] -= 1

    def annulus_without_parity(d):
        annular_specimen(d)
        d["core"]["pattern"].pop("parity_annular_vs_flat")

    def annulus_bent_too_tight(d):
        annular_specimen(d)
        d["core"]["envelope"]["bend_radius_required_mm"] = 90.0

    def annulus_without_headers(d):
        annular_specimen(d)
        d["core"]["envelope"]["L_total_mm"] = d["core"]["envelope"]["L_mm"]

    def annulus_in_crossflow(d):
        annular_specimen(d)
        d["core"]["flow_arrangement"] = "crossflow"

    return [
        ("R25a", "an envelope kind nobody defined", unknown_envelope),
        ("R25d", "a rim radius edited to fit a casing",
         annulus_fitted_by_hand),
        ("R25c", "a stack one layer short of a turn", annulus_not_closed),
        ("R25e", "a wrap whose isometry was assumed, not measured",
         annulus_without_parity),
        ("R25f", "a fin wound below its bend radius",
         annulus_bent_too_tight),
        ("R25g", "an overall length that forgot the bore windows",
         annulus_without_headers),
        ("R25h", "an involute wrap in crossflow", annulus_in_crossflow),
    ]


def selftest() -> int:
    import copy

    checks: list = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    base = minimal_valid()
    errs = validate(base)
    chk(f"X1 the hand-written minimal document validates clean "
        f"({len(errs)} errors)", errs == [])
    for e in errs[:8]:
        print(f"       {e}")

    cases = _broken_cases()
    for rule, why, mutate in cases:
        d = copy.deepcopy(base)
        mutate(d)
        got = validate(d)
        hit = [e for e in got if e.startswith(rule)]
        chk(f"X2 {rule:5s} rejects {why}"
            + ("" if hit else f"  -- got {got[:1]}"),
            bool(hit))

    chk(f"X3 the battery is {len(cases)} deliberately broken contracts, "
        "not six: each one protects a different decision, and a "
        "validator that has only seen good contracts has demonstrated "
        "nothing", len(cases) >= 6)

    # X4 - the rules do not fire on a healthy document. A validator that
    # rejects everything is as useless as one that accepts everything.
    noisy = [r for r, _, _ in cases if any(
        e.startswith(r) for e in validate(base))]
    chk(f"X4 none of the {len(cases)} rules fires on the healthy "
        f"document (false positives: {noisy or 'none'})", not noisy)

    # X6/X7 - the annular envelope. The specimen is the SAME document
    # wound by hand, so a clean pass also says that no other rule cares
    # whether the core is flat or round.
    ann = annular_specimen()
    errs_a = validate(ann)
    chk(f"X6 the same document wound into an involute annulus validates "
        f"clean ({len(errs_a)} errors)", errs_a == [])
    for e in errs_a[:8]:
        print(f"       {e}")
    for rule, why, mutate in _broken_annular_cases():
        d = copy.deepcopy(base)
        mutate(d)
        got = validate(d)
        hit = [e for e in got if e.startswith(rule)]
        chk(f"X7 {rule:5s} rejects {why}"
            + ("" if hit else f"  -- got {got[:1]}"),
            bool(hit))
    chk("X8 no R25 rule fires on the box specimen or on the annular one",
        not [e for e in validate(base) + errs_a if e.startswith("R25")])

    # X5 - a legitimate axial-conduction penalty is NOT rejected. This
    # rule was written as an equality first and threw out two perfectly
    # good contracts whose only sin was carrying a Kroeger degradation.
    import copy as _c
    d = _c.deepcopy(base)
    d["derived"]["lambda_axial"] = 0.02
    d["derived"]["epsilon"] = base["derived"]["epsilon"] * 0.98
    chk("X5 an effectiveness BELOW the ideal with a declared lambda is "
        "accepted - the ceiling is physical, the equality was not",
        not [e for e in validate(d) if e.startswith("R20")])

    ok = sum(1 for _, c in checks if c)
    for name, good in checks:
        print(f"  [{'OK ' if good else 'FAIL'}] {name}")
    print(f"\ncontract_hx: {ok}/{len(checks)} checks pass")
    return 0 if ok == len(checks) else 1


def main(argv) -> int:                                  # pragma: no cover
    if len(argv) < 2:
        return selftest()
    with open(argv[1], "r", encoding="utf-8") as fh:
        doc = json.load(fh)
    errs = validate(doc)
    if not errs:
        print(f"OK  {argv[1]}  is a valid {SCHEMA_ID} "
              f"({SCHEMA_MAJOR}.{SCHEMA_MINOR})")
        return 0
    print(f"REJECTED  {argv[1]}  -  {len(errs)} error(s)")
    for e in errs:
        print(f"  - {e}")
    return 1


if __name__ == "__main__":                              # pragma: no cover
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(main(sys.argv))
