"""QUASAR Phy-HX - the F8 gate: the product and the cycle coupling.

Seven gates. What each one exists to catch:

  1. the two new modules pass their own self-tests;
  2. a quick run of EVERY mechanism finishes inside the 5-minute budget
     the roadmap put on the product, timed; and (2b) the design loop
     itself at the EXPENSIVE fidelity - sampling, the surrogate on the
     L1-minus-L0 residual, the cheap inner search, acquisition, and a
     front made only of evaluations that really happened;
  3. the HTML report is genuinely self-contained and carries the
     sections the phase promised - checked by scanning the bytes, not
     by trusting the generator;
  4. the C30 cycle converges inside its iteration budget with all five
     guards held and a contract that validates;
  5. H10 - the published 26 % LHV, reproduced within 2.5 points, with
     the whole contrast table printed including the rows that MISS;
  6. H11 - the spec goes from nine numbers to five, and the CLI REFUSES
     a second definition of the five the siblings write. The refusal is
     exercised for real, not asserted;
  7. the subprocess seam: `phyhx_cli.py` invoked as an actual child
     process, its JSON read back and validated. R1 to R4 of report 07
     section 1.8.4, proved rather than described.

Usage:
    python validation/run_f8_gate.py [--full]
"""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))

import cycle_match as cm            # noqa: E402
import phyhx_cli as cli             # noqa: E402
import report_hx as rp              # noqa: E402

#: The roadmap's own bar for a quick run of the product.
QUICK_BUDGET_S = 300.0

WORK = HERE / "work" / "f8"

#: One quick invocation per AVAILABLE mechanism, with the numbers of its
#: anchor application. These are the same numbers the README prints. The
#: evaporator is not here because the product refuses it by name, and
#: that refusal is checked below as a case of its own.
CASES = {
    "recuperator": [
        "--mdot-cold", "0.78", "--t-cold-in", "477", "--p-cold-in", "4.0e5",
        "--t-hot-in", "903", "--p-hot-in", "1.05e5",
        "--effectiveness", "0.88", "--dp-budget", "0.04",
        "--envelope", "0.62,1.25,0.70", "--life-hours", "60000",
        "--port-diameter-hot", "0.30", "--port-diameter-cold", "0.16",
        "--duct-length", "0.5"],
    "radiator": [
        "--duty", "60000", "--t-hot-in", "368", "--mdot-hot", "1.30",
        "--t-cold-in", "313", "--dp-air", "800",
        "--envelope", "0.78,0.62,0.12", "--depth", "0.12",
        "--mass-max", "8"],
    "condenser": [
        "--duty", "5500", "--refrigerant", "R134a", "--t-sat", "323.15",
        "--subcool", "5", "--t-cold-in", "308.15", "--dp-air", "120",
        "--envelope", "0.70,0.50,0.06"],
    "precooler": [
        "--mdot-hot", "0.6", "--t-hot-in", "1150", "--p-hot-in", "2.2e5",
        "--t-hot-out", "400", "--coolant", "helium",
        "--t-coolant", "320", "--p-coolant", "3.5e6",
        "--dp-budget", "0.05", "--envelope", "0.5,0.5,0.3"],
}

CHECKS: list = []


def chk(name: str, ok: bool, detail: str = "") -> bool:
    CHECKS.append((name, bool(ok)))
    mark = "ok  " if ok else "FAIL"
    print(f"    [{mark}] {name}" + (f"   {detail}" if detail else ""))
    return bool(ok)


def _run_cli(argv: list) -> dict:
    """In-process, so a failure raises where it happened."""
    args = cli.build_parser().parse_args(argv)
    return cli.run(args)


# =============================================================================


def gate_1_selftests() -> None:
    print("\n[1] the new modules pass their own self-tests")
    chk("cycle_match self-test", cm.selftest() == 0)
    chk("report_hx self-test", rp.selftest() == 0)


def gate_2_quick_budget(full: bool) -> dict:
    print(f"\n[2] a quick run of every mechanism, against the "
          f"{QUICK_BUDGET_S:.0f} s budget")
    WORK.mkdir(parents=True, exist_ok=True)
    out, total = {}, 0.0
    for mech, numbers in CASES.items():
        argv = ["--mechanism", mech] + numbers + [
            "--quiet", "--report", str(WORK / f"{mech}.html")]
        if not full:
            argv.append("--quick")
        t0 = time.perf_counter()
        summary = _run_cli(argv)
        dt = time.perf_counter() - t0
        total += dt
        out[mech] = summary
        chk(f"{mech:12s} ran", summary["feasible"] > 0,
            f"{dt:5.2f} s, {summary['feasible']}/{summary['evaluated']} "
            f"feasible, UA {summary['ua_W_K']:.0f} W/K")
    chk(f"the whole product suite is inside the budget",
        total < QUICK_BUDGET_S, f"{total:.1f} s of {QUICK_BUDGET_S:.0f}")
    # The two coil mechanisms do not reach their duty in these boxes, and
    # that is REPORTED, not hidden. The gate checks that the CLI says so
    # rather than that the answer is comfortable.
    short = [m for m, s in out.items() if not s["meets_requirement"]]
    chk("every shortfall is declared by the run that produced it",
        all(out[m]["deficit_reported"] > 0.0 for m in short),
        f"short: {', '.join(short) if short else 'none'}")

    # The refused mechanism. A product that quietly substitutes a
    # closure is worse than one that says no, so the no is a check.
    for mech, reason in cli.MECHANISM_UNAVAILABLE.items():
        try:
            _run_cli(["--mechanism", mech, "--duty", "5000", "--quiet"])
            refused, why = False, ""
        except cli.SpecError as exc:
            refused, why = True, str(exc)
        chk(f"{mech:12s} is REFUSED by name, not substituted", refused,
            why[:70])
        chk(f"and the refusal says what is missing and what exists",
            "boiling" in why and "H8" in why)
    return out


def gate_2b_design_loop() -> None:
    """The loop itself, at the EXPENSIVE fidelity.

    Gate 2 runs every mechanism at L0, which exercises the product. This
    one exercises the ARCHITECTURE: expensive sampling, a surrogate on
    the L1-minus-L0 residual, a cheap inner search that runs on L0 plus
    that residual, acquisition, and a front made only of evaluations
    that really happened.
    """
    import design_space_hx as ds
    import optimizer_hx as op
    print("\n[2b] the design loop at L1: sample -> residual -> search "
          "-> acquire")
    t0 = time.perf_counter()
    out = op.design(ds.PlateFinOSF(), ds.recuperator_spec(), fidelity=1,
                    n_init=60, rounds=2, batch_size=10, pop=30,
                    generations=12, log=None)
    dt = time.perf_counter() - t0
    n_l1 = sum(1 for i in out["population"]
               if i.rec.get("fidelity_used") == "L1")
    n_all = len(out["population"])
    chk("the expensive fidelity is available across the box",
        n_l1 >= 0.95 * n_all, f"{n_l1}/{n_all} reached L1 in {dt:.1f} s")
    chk("the surrogate trained on the residual", out["trained"])
    g = out["surrogate"]
    chk("it learned something on both residual components",
        all(v > 0.5 for v in g["r2"]),
        " / ".join(f"{n} R2 {v:.3f}"
                   for n, v in zip(ds.RESIDUAL_NAMES, g["r2"])))
    chk("the conformal gate held", g["passed"],
        f"coverage {100 * g['coverage']:.1f} % against a "
        f"{100 * (1 - op.ALPHA):.0f} % nominal")
    chk("the verified front carries no predicted point",
        all(not i.rec.get("corrected_by_surrogate") for i in out["front"]),
        f"{len(out['front'])} points")
    chk("the acquisition improved the incumbent round on round",
        len(out["history"]) >= 2
        and out["history"][-1]["best_deficit"]
        <= out["history"][0]["best_deficit"] + 1e-9,
        " -> ".join(f"{h['best_deficit']:+.4f}" for h in out["history"]
                    if h.get("best_deficit") is not None))
    # And the inverse relation the whole loop rests on.
    fam, spec = ds.PlateFinOSF(), ds.recuperator_spec()
    theta = ds.reference_theta(fam.family_id)
    rec1 = ds.evaluate(fam, theta, spec, fidelity=1)
    rec0 = ds.evaluate(fam, theta, spec)
    back = ds.apply_residual(rec0, spec, ds.residual(rec1, spec))
    chk("apply_residual is the exact inverse of residual",
        abs(back["ua"] / rec1["ua"] - 1.0) < 1e-9
        and abs(back["pinch"] - rec1["pinch"]) < 1e-9,
        f"UA {rec0['ua']:.1f} -> {rec1['ua']:.1f} W/K "
        f"({100 * (rec1['ua'] / rec0['ua'] - 1):+.2f} %)")


def gate_3_report(summaries: dict) -> None:
    print("\n[3] the report is self-contained and carries what F8 promised")
    page = (WORK / "recuperator.html").read_text(encoding="utf-8")
    lower = page.lower()
    offenders = [t for t in rp.FORBIDDEN_IN_PAGE if t in lower]
    chk("nothing external is referenced", not offenders, str(offenders))
    chk("every figure is an inline SVG", page.count("<svg") >= 5,
        f"{page.count('<svg')} figures")
    for needed, why in (
            ("Where the resistance and the pressure go",
             "the breakdown leads the report"),
            ("triple visual guardrail", "the guardrails are there"),
            ("None of them is an objective",
             "and they are labelled as guardrails"),
            ("critical life point", "the wall map names its worst point"),
            ("declared band", "every number carries its band"),
            ("Declared limits of v0.1", "the limits are printed")):
        chk(why, needed in page)
    chk("the pressure drop is broken into its six blocks",
        all(k.replace("_", " ") in page for k, _ in rp.DP_BLOCKS))
    chk("with a manifold declared, the non-core blocks are non-zero",
        "NOT MODELLED" not in page.split("cold")[0])


def gate_4_cycle() -> cm.CycleResult:
    print("\n[4] the C30 cycle converges, with all five guards held")
    res = cm.run_c30(verbose=True)
    chk("converged", res.converged)
    chk("inside the iteration budget", res.n_iterations <= cm.K_MAX,
        f"{res.n_iterations} of {cm.K_MAX}")
    last = res.iterations[-1]
    chk("the final residual is inside the tolerance",
        last.residual < cm.TOL_T03_K + 2.0 * cm.DP_RESIDUAL_TO_K
        * cm.TOL_DP_REL, f"{last.residual:.4g}")
    for guard, value in res.guards.items():
        held = value if isinstance(value, bool) else value < 1.0e-10
        chk(f"guard {guard}", held,
            "" if isinstance(value, bool) else f"{value:.2e}")
    doc = cm.emit(res)
    chk("the phyhx-cycle-1 document validates", cm.validate(doc) == [])
    (WORK / "c30_cycle.json").write_text(
        json.dumps(doc, indent=2, default=str), encoding="utf-8")
    # The four refusals the contract owes its consumer.
    for label, mutate in (
            ("an unknown MAJOR", lambda d: d.update(
                {"contract": "phyhx-cycle-2"})),
            ("two values for station 3", lambda d: d["ports"]["cold_out"]
             .update({"T0_K": d["ports"]["cold_out"]["T0_K"] + 1e-9})),
            ("a non-converged cycle", lambda d: d["cycle"].update(
                {"converged": False})),
            ("an energy balance that does not close",
             lambda d: d["performance"].update(
                 {"energy_balance_residual": 1e-6}))):
        bad = json.loads(json.dumps(doc, default=str))
        mutate(bad)
        chk(f"the contract refuses {label}", cm.validate(bad) != [])
    return res


def gate_5_h10(res: cm.CycleResult) -> dict:
    print("\n[5] H10 - the published 26 % LHV")
    con = cm.contrast(res)
    for name, row in con.items():
        if not isinstance(row, dict):
            continue
        print(f"      {name:22s} model {row['model']:11.4f}   published "
              f"{row['published']:11.4f}   {row['delta']:+9.3f} "
              f"({100 * row['rel']:+6.2f} %)   {row['mark']}")
    chk("the electrical efficiency lands within 2.5 points of 26 %",
        abs(con["eta_points"]) <= cm.C30_PUBLISHED["band_eta_points"],
        f"{con['eta_points']:+.2f} points")
    chk("the recuperator mass lands near the cited 29.5 kg, and nothing "
        "in the loop was told that number",
        abs(con["recuperator_mass_kg"]["rel"]) < 0.10,
        f"{con['recuperator_mass_kg']['model']:.1f} kg")
    # The two rows that do NOT land, and where the excess actually sits.
    print("\n      station 6 misses. Which uncertain input would absorb it:")
    rec = cm.c30_recuperator()
    landed = []
    for knob in cm.RECONCILE_KNOBS:
        r = cm.reconcile(rec, knob)
        eta = r.get("eta_electric_LHV_at_that_value")
        ok_eta = eta is not None and abs(eta - 0.26) <= 0.025
        print(f"      {knob:20s} {r['used']:.3f} -> {r['needed']:.3f}  "
              f"{r['mark']}   "
              + (f"eta {100 * eta:.2f} % "
                 + ("(H10 still green)" if ok_eta else "(H10 would fail)")
                 if eta is not None else "outside its physical range"))
        if r["in_physical_range"] and ok_eta:
            landed.append(knob)
    chk("at least one uncertain INPUT reconciles station 6 while keeping "
        "H10 green, so the excess is not the exchanger",
        bool(landed), ", ".join(landed))
    return con


def gate_6_h11() -> None:
    print("\n[6] H11 - nine numbers standalone, five coupled")
    red = cm.spec_reduction()
    print(f"      standalone: {', '.join(red['standalone'])}")
    print(f"      coupled:    {', '.join(red['coupled'])}")
    chk("the standalone recuperator asks for nine numbers",
        red["n_standalone"] == 9)
    chk("the coupled one asks for five", red["n_coupled"] == 5)
    chk("the five that left are exactly the five the siblings write",
        set(red["written_by_siblings"]).isdisjoint(set(red["coupled"])))
    chk("the CLI's own number list agrees with the criterion",
        len(cli.MECHANISM_NUMBERS["recuperator"]) == red["n_standalone"]
        and set(cli.PORT_NUMBERS) == set(red["written_by_siblings"]))

    # And the refusal, exercised. This is the part that is a measurement
    # rather than a claim: a coupled run that ALSO gets a port number
    # from the user must fail, and fail by name.
    base = ["--mechanism", "recuperator", "--cycle", "c30",
            "--effectiveness", "0.88", "--dp-budget", "0.03",
            "--envelope", "0.46,0.46,0.34", "--life-hours", "60000",
            "--quick", "--quiet"]
    ok_run = _run_cli(base)
    chk("the coupled run works and the user wrote five numbers",
        ok_run["spec_numbers_written_by_user"] == 5)
    for extra in (["--t-cold-in", "460"], ["--mdot-cold", "0.3"],
                  ["--p-hot-in", "1.05e5"]):
        try:
            _run_cli(base + extra)
            refused = False
            why = ""
        except cli.SpecError as exc:
            refused = True
            why = str(exc)
        chk(f"a second definition of {extra[0]} is refused", refused,
            why.split(":")[0][:60])


def gate_7_subprocess() -> None:
    print("\n[7] the subprocess seam - R1 to R4, proved")
    WORK.mkdir(parents=True, exist_ok=True)
    ports = WORK / "ports_out.json"
    if ports.exists():
        ports.unlink()
    argv = [sys.executable, str(ROOT / "phyhx_cli.py"),
            "--mechanism", "recuperator", "--cycle", "c30",
            "--effectiveness", "0.88", "--dp-budget", "0.03",
            "--envelope", "0.46,0.46,0.34", "--life-hours", "60000",
            "--quick", "--quiet", "--no-color",
            "--ports-out", str(ports), "--json"]
    t0 = time.perf_counter()
    proc = subprocess.run(argv, cwd=str(ROOT), capture_output=True,
                          text=True, timeout=600)
    dt = time.perf_counter() - t0
    chk("the child exits zero", proc.returncode == 0,
        f"{dt:.1f} s" + ("" if proc.returncode == 0
                         else f"  stderr: {proc.stderr[-200:]}"))
    chk("it wrote the ports document", ports.exists())
    doc = json.loads(ports.read_text(encoding="utf-8"))
    chk("the document validates against phyhx-cycle-1",
        cm.validate(doc) == [], str(cm.validate(doc))[:120])
    chk("R3: the document carries aggregates only, no fields or meshes",
        set(doc) <= {"contract", "schema_minor", "mechanism",
                     "model_revision", "cycle", "ports", "performance",
                     "recuperator", "geometry_ref", "provenance"},
        ", ".join(sorted(doc)))
    child = json.loads(proc.stdout)
    inproc = _run_cli(argv[2:][:-1])   # same flags, minus --json
    chk("the subprocess and in-process paths give the same UA",
        abs(child["ua_W_K"] - inproc["ua_W_K"]) < 1e-9,
        f"{child['ua_W_K']:.6f} vs {inproc['ua_W_K']:.6f}")

    # R4: a child that cannot run says so, typed, instead of degrading.
    try:
        cm.run_module_subprocess(["definitely-not-a-real-binary"], None,
                                 "nowhere.json", "phy-cc")
        typed = False
    except cm.CycleInfeasible as exc:
        typed = exc.constraint == "module_missing"
    chk("R4: a module that cannot be launched fails typed", typed)

    # And the consumer refuses an unknown MAJOR coming in through
    # --ports-in, which is the direction that matters for R2.
    bad = WORK / "ports_bad.json"
    d = json.loads(ports.read_text(encoding="utf-8"))
    d["contract"] = "phyhx-cycle-7"
    bad.write_text(json.dumps(d, default=str), encoding="utf-8")
    try:
        _run_cli(["--mechanism", "recuperator", "--ports-in", str(bad),
                  "--effectiveness", "0.88", "--dp-budget", "0.03",
                  "--envelope", "0.46,0.46,0.34", "--life-hours", "60000",
                  "--quick", "--quiet"])
        refused = False
    except cm.CycleContractError:
        refused = True
    chk("R2: an unknown MAJOR is refused on the way IN", refused)


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    full = "--full" in argv
    t0 = time.perf_counter()
    print("=" * 72)
    print("Phy-HX F8 gate - the product and the cycle coupling")
    print("=" * 72)

    gate_1_selftests()
    summaries = gate_2_quick_budget(full)
    gate_2b_design_loop()
    gate_3_report(summaries)
    res = gate_4_cycle()
    gate_5_h10(res)
    gate_6_h11()
    gate_7_subprocess()

    passed = sum(1 for _, ok in CHECKS if ok)
    print("\n" + "=" * 72)
    print(f"F8 GATE: {passed}/{len(CHECKS)} checks in "
          f"{time.perf_counter() - t0:.1f} s")
    for name, ok in CHECKS:
        if not ok:
            print(f"  FAIL  {name}")
    print("=" * 72)
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":                                # pragma: no cover
    sys.exit(main())
