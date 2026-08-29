"""QUASAR Phy-HX - the F4 gate, run.

Four things have to be true before the geometry layer is allowed to hand
anything downstream, and this script measures all four:

  1. **The contract validates**, for every family layer 5a can emit.
  2. **The pattern-to-L0 lock is green.** The area and metal obtained by
     multiplying the unit cell by its counts reproduce what the thermal
     model used, to 0.5 %.
  3. **A cell STEP exists and has been measured**, not just written. OCC
     reports its own volume and it is compared against the closed form.
  4. **The deliberately broken contracts are rejected, each by the rule
     that owns it.** A validator that has only seen good contracts has
     demonstrated nothing.

Usage:
    python validation/run_f4_gate.py [out_dir]
"""

from __future__ import annotations

import copy
import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
for extra in (str(ROOT), str(ROOT / "validation")):
    if extra not in sys.path:
        sys.path.insert(0, extra)

import contract_hx as cx                       # noqa: E402
import design_space_hx as ds                   # noqa: E402
import geometry_hx as gx                       # noqa: E402


def rule(title: str) -> None:
    print("\n" + "=" * 74)
    print(title)
    print("=" * 74)


def cases():
    plate = ds.PlateFinOSF()
    coil = ds.LouveredFinTube("dry", n_circuits=26)
    return [("recuperator, plate-fin OSF", plate,
             ds.reference_theta("plate_fin_osf"), ds.recuperator_spec(),
             None),
            ("radiator, louvered fin-and-tube", coil,
             ds.reference_theta("louvered_fin_tube"), ds.radiator_spec(),
             "aluminium_3003")]


def main(argv) -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    out_dir = argv[1] if len(argv) > 1 else str(ROOT / "geometry_out")

    rule("F4 GATE 1 - the contract validates, family by family")
    docs = {}
    all_valid = True
    for name, fam, th, spec, metal in cases():
        sub = os.path.join(out_dir, fam.family_id)
        res = gx.emit(fam, th, spec, out_dir=sub, metal=metal)
        doc = res["contract"]
        docs[fam.family_id] = (name, doc, res)
        errs = cx.validate(doc)
        all_valid = all_valid and not errs
        print(f"  {name}")
        print(f"    schema      {doc['schema']['id']} "
              f"{doc['schema']['major']}.{doc['schema']['minor']}  "
              f"family {doc['schema']['family']!r}  "
              f"LOD {doc['schema']['lod_emitted']}")
        print(f"    validation  {'CLEAN' if not errs else errs}")
        print(f"    hash        {res['hash'][:32]}")

    rule("F4 GATE 2 - the pattern-to-L0 lock")
    print("  The area the physics used and the area the geometry produces")
    print("  have to be the same number. In Phy-CT the same decoupling was")
    print("  worth 45 % in mass flow; here it would be the whole UA.\n")
    lock_ok = True
    for fid, (name, doc, res) in docs.items():
        p = doc["core"]["pattern"]
        par = p["parity_vs_L0"]
        prod = p["counts"][0] * p["counts"][1] * p["counts"][2]
        worst = max(abs(par["A_hot_err"]), abs(par["A_cold_err"]),
                    abs(par["V_err"]))
        lock_ok = lock_ok and worst <= cx.PARITY_TOLERANCE
        print(f"  {name}")
        print(f"    pattern     {p['kind']}  counts {p['counts']} = "
              f"{prod:,} cells")
        print(f"    basis (mm)  {[[round(x, 4) for x in v] for v in p['basis_vectors_mm']]}")
        print(f"    A_hot  {100*par['A_hot_err']:+9.5f} %    "
              f"A_cold {100*par['A_cold_err']:+9.5f} %    "
              f"V {100*par['V_err']:+9.5f} %   "
              f"(lock {100*par['tolerance']:g} %)")

    rule("F4 GATE 3 - the STEP exists and has been MEASURED")
    print(f"  CadQuery available: {gx.HAS_CADQUERY}")
    cad_ok = True
    for fid, (name, doc, res) in docs.items():
        cp = res["cad_parity"]
        print(f"  {name}")
        if not cp.get("available"):
            print(f"    {cp['reason']}")
            cad_ok = False
            continue
        print(f"    valid solid {cp['is_valid_solid']}")
        print(f"    volume      OCC {1e9*cp['volume_cad_m3']:9.4f} mm3   "
              f"analytic {1e9*cp['volume_analytic_m3']:9.4f} mm3   "
              f"{100*cp['volume_err']:+.2f} %")
        print(f"    area        OCC boundary "
              f"{1e6*cp['area_total_cad_m2']:9.4f} mm2   analytic channel "
              f"{1e6*cp['area_analytic_m2']:9.4f} mm2   NOT COMPARABLE")
        for k, v in res["written"].items():
            print(f"    wrote       {k}: {v}")
        cad_ok = cad_ok and bool(cp["is_valid_solid"])

    print(f"\n  Why there is no area parity number:\n    "
          + gx.AREA_NOT_COMPARABLE.replace(". ", ".\n    "))

    print("\n  What the STEP deliberately does NOT contain:")
    for line in docs["plate_fin_osf"][1]["manufacturing"]["not_represented"]:
        print(f"    - {line}")

    rule("F4 GATE 4 - the deliberately broken contracts")
    base = cx.minimal_valid()
    battery = cx._broken_cases()
    rejected = 0
    misses = []
    for rname, why, mutate in battery:
        d = copy.deepcopy(base)
        mutate(d)
        got = cx.validate(d)
        hit = [e for e in got if e.startswith(rname)]
        if hit:
            rejected += 1
        else:
            misses.append((rname, why, got[:1]))
    print(f"  {rejected} of {len(battery)} broken contracts rejected by "
          "the rule that owns them")
    for rname, why, got in misses:
        print(f"    MISS {rname}: {why}  -> {got}")
    print("\n  A validator that has only ever seen good contracts has")
    print("  demonstrated nothing. The battery is not six.")

    rule("F4 GATE 5 - the repetition policy, stated in numbers")
    for fid, (name, doc, res) in docs.items():
        p = doc["core"]["pattern"]
        prod = p["counts"][0] * p["counts"][1] * p["counts"][2]
        route = doc["manufacturing"]["route"]
        print(f"  {name}: {prod:,} cells, route {route!r}, "
              f"LOD emitted {doc['schema']['lod_emitted']}")
        print(f"    a full B-rep core would be roughly {prod*24:,} faces; "
              "layer 5a never emits it, and on a brazed")
        print("    route nothing does - the manufacturer works from dies "
              "and catalogued rolls")

    rule("VERDICT")
    ok = all_valid and lock_ok and cad_ok and not misses
    print(f"  1. contract validates for every family     : "
          f"{'PASS' if all_valid else 'FAIL'}")
    print(f"  2. pattern-to-L0 lock green                : "
          f"{'PASS' if lock_ok else 'FAIL'}")
    print(f"  3. cell STEP written and measured          : "
          f"{'PASS' if cad_ok else 'DEGRADED (announced)'}")
    print(f"  4. broken contracts rejected by their rule : "
          f"{'PASS' if not misses else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
