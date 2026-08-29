"""QUASAR Phy-HX - the F6 AM case: the recuperator patch, AM-ised.

Builds the recuperator contract with the F4 layer-5a machinery and
re-routes it to AM_LPBF: material set to SS316L (an allowed AM alloy),
`print_features` populated (report 05 pattern 7: DfAM as contract
data, not slicer folklore), LOD-D declared (voxel, allowed because
the route is additive), and the filler dropped in favour of the
as-built monolith. The mutation is then RE-VALIDATED: an AM case the
validator rejects is not a case, it is a bug report.

The 5a geometry itself is untouched - same theta, same pattern, same
areas - because the whole point of the F6 gate is that the C# layer
builds THE SAME machine the thermal model computed.
"""

from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import contract_hx as cx                        # noqa: E402
import design_space_hx as dsx                   # noqa: E402
import geometry_hx as gx                        # noqa: E402


def build_am_contract() -> dict:
    doc = gx.build_contract(dsx.PlateFinOSF(),
                            dsx.reference_theta("plate_fin_osf"),
                            dsx.recuperator_spec())
    am = copy.deepcopy(doc)
    man = am["manufacturing"]
    man["route"] = "AM_LPBF"
    man["print_features"] = {
        "print_web": {"kind": "groove_lattice",
                      "purpose": "powder escape + plate release"},
        "io_supports": {"kind": "angled_struts",
                        "angle_deg": 45.0},
        "base_projection": {"kind": "z_slice_projection"},
        "depowder_ports": ["hot_in", "hot_out", "cold_in",
                           "cold_out"],
    }
    man["not_represented"] = list(man.get("not_represented") or []) + [
        "fin leading-edge chamfers over the distributor strips "
        "(declared bridges, see ManufacturabilityCheck)",
    ]
    # IN625, not SS316L: the validator rejected the first draft of
    # this file because 316L is rated 600 C continuous and the
    # recuperator hot inlet is 630 C (rule R5 earning its keep).
    am["materials"]["core"] = {"id": "IN625", "form": "as_built",
                               "t_mm": am["materials"]["core"]["t_mm"],
                               "T_max_continuous_C": 800.0}
    am["materials"]["filler"] = {"id": "IN625",
                                 "process": "AM_LPBF_monolithic"}
    am["materials"]["casing"] = {"id": "IN625", "form": "as_built"}
    if "D" not in am["schema"]["lod_emitted"]:
        am["schema"]["lod_emitted"].append("D")
    man["artifacts"] = list(man.get("artifacts") or []) + [
        {"id": "patch_D", "lod": "D", "format": "stl"},
    ]
    errs = cx.validate(am)
    if errs:
        raise SystemExit("AM mutation rejected by the validator:\n  "
                         + "\n  ".join(errs))
    return am


def build_test_contract(scale: float = 3.0) -> dict:
    """The DEVELOPMENT-SCALE case [M]: the AM contract with every
    geometric length multiplied by `scale` (areas x scale^2, volumes
    x scale^3), so the inter-fluid wall rule t >= 2h allows a voxel
    `scale` times larger and the whole S-suite iterates in minutes
    instead of hours. Same code paths, same checks, same validator -
    only the ruler changes. The real contract at its real voxel is
    the --full run of the gate.
    """
    doc = build_am_contract()
    k = float(scale)
    dv = doc["design_vector"]
    names = dv["names"]
    vals = list(dv["values"])
    for i, name in enumerate(names):
        if name in ("plate_spacing_hot", "plate_spacing_cold",
                    "fin_thickness", "offset_length", "core_width",
                    "flow_length"):
            vals[i] = vals[i] * k
        elif name.startswith("fins_per_metre"):
            vals[i] = vals[i] / k
    dv["values"] = vals
    pat = doc["core"]["pattern"]
    pat["basis_vectors_mm"] = [[c * k for c in row]
                               for row in pat["basis_vectors_mm"]]
    a = pat["A_side_from_pattern_m2"]
    pat["A_side_from_pattern_m2"] = {kk: v * k * k
                                     for kk, v in a.items()}
    pat["V_solid_from_pattern_m3"] *= k ** 3
    man = doc["manufacturing"]
    man["t_min_wall_mm"] *= k
    man["voxel"] = {"dev_mm": man["voxel"]["dev_mm"] * k,
                    "print_mm": man["voxel"]["print_mm"] * k}
    for side in doc["surface_side"]:
        g = side["geometry"]
        for kk in ("D_h_mm", "t_mm"):
            if kk in g:
                g[kk] *= k
        # R10 is an identity: D_h = 4 sigma / beta, so beta scales
        # as 1/k (area per volume) while sigma is dimensionless.
        if "beta_m2_m3" in g:
            g["beta_m2_m3"] /= k
        for kk, powr in (("area_htx_m2", 2), ("area_flow_m2", 2),
                         ("area_frontal_m2", 2),
                         ("length_flow_mm", 1)):
            if kk in side:
                side[kk] *= k ** powr
    q = doc["provenance"]["quantisation"]
    q["note"] = (str(q.get("note", ""))
                 + f" DEVELOPMENT-SCALE x{k:g} [M]: geometry scaled "
                 "for the S-suite iteration voxel; not a buildable "
                 "design.")
    errs = cx.validate(doc)
    if errs:
        raise SystemExit("scaled test contract rejected: "
                         + "; ".join(errs))
    return doc


def write_test_contract(path: Path, scale: float = 3.0) -> Path:
    doc = build_test_contract(scale)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=2, sort_keys=True),
                    encoding="utf-8")
    return path


def write_am_contract(path: Path) -> Path:
    doc = build_am_contract()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=2, sort_keys=True),
                    encoding="utf-8")
    return path


if __name__ == "__main__":
    out = HERE / "work" / "phyhx_am_contract.json"
    write_am_contract(out)
    print(f"AM contract -> {out}")
