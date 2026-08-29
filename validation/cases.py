"""QUASAR Phy-HX - validation case registry (HX-1 ... HX-8).

The catalogue of what Phy-HX validates against, why each case is in it,
and - the part that earns its keep - **which acceptance criteria each
case feeds, so that a criterion whose data are missing reports itself as
BLOCKED instead of quietly green** (convention M1).

The thesis behind this catalogue (report 06): Phy-HX is the inverse of
Phy-CT on data. The canonical compact-surface dataset (Kays & London) is
under live copyright and cannot be redistributed, but the numbers this
project needs to validate exist in **numeric tables of public-domain
reports**, so there is no curve to digitize. What replaces the
digitization budget is transcription QA.

And the method lesson that orders the whole campaign, also from the
anchor: **at high NTU, effectiveness does not discriminate.** A 14 %
error in UA moves epsilon by less than one point. So UA is the validation
magnitude and epsilon is a reporting magnitude (convention T1).

Usage:
    python validation/cases.py             # coverage and blocking report
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / "data"


@dataclass(frozen=True)
class Case:
    """One validation case: what it is and what it is *for*."""

    cid: str
    name: str
    source: str
    data_file: str
    #: Physical mechanism exercised: single_phase | two_phase | wet | oracle
    mechanism: str
    #: Geometric family, in the vocabulary of the phyhx-1 contract.
    family: str
    #: Acceptance criteria this case supplies data for.
    feeds: tuple[str, ...]
    #: Why this case and not another. One sentence, for the report.
    rationale: str
    #: Phenomena it uniquely provides. These are the reason a case cannot
    #: simply be swapped for a bigger dataset.
    unique: tuple[str, ...] = ()
    #: Set when the case is conditional on a source we have not verified.
    conditional_on: str = ""
    #: Cases we know we cannot cover; kept explicit rather than implied.
    status_note: str = ""


#: The catalogue. Order is the order of report 06 section 9.1.
CASES: tuple[Case, ...] = (
    Case(
        cid="HX-1",
        name="NASA Brayton Heat Exchanger Unit (BHXU): plate-fin "
             "counterflow recuperator + gas-liquid cross-counterflow sink",
        source="NASA CR-120816 + TM X-52844",
        data_file="hx1_bhxu.json",
        mechanism="single_phase",
        family="plate_fin_offset_strip",
        feeds=("A2", "A3", "A4", "A5", "A6", "A7", "A9", "H1", "H2"),
        rationale="The anchor. Geometry fully tabulated, seven operating "
                  "points over a 6.6x flow sweep, and the one number that "
                  "sets every threshold in the campaign: the measured "
                  "UA_test/UA_predicted achieved by the industrial program "
                  "that designed the machine.",
        unique=("pressure drop broken down into five blocks",
                "two working fluids (krypton and He-Xe 83.8) on the same "
                "hardware",
                "measured UA_test/UA_predicted = 86 % at design, 83-90 % "
                "across the sweep",
                "declared effectiveness basis that differs from the test C*"),
    ),
    Case(
        cid="HX-2",
        name="Sodium-to-air finned tube bank, raw data",
        source="NASA MEMO 4-30-59E (Gedeon, 1959)",
        data_file="hx2_memo43059e.json",
        mechanism="single_phase",
        family="finned_tube_bank",
        feeds=("A1", "A3", "A9"),
        rationale="About 85 raw experimental points in two numeric tables, "
                  "Re 300-9000 spanning laminar, transition and turbulent in "
                  "one dataset, with wall-to-bulk temperature ratio to 1.45.",
        unique=("the author states that known correlations - Kays & London "
                "included - do NOT fit his data, which is the published "
                "counter-example that stops us from faking agreement",
                "film basis for Re and heat transfer but bulk density for f",
                "D_h defined as 4*A*L/S, not the local 4A/P"),
    ),
    Case(
        cid="HX-3",
        name="Rectangular channels with high-pressure helium (NASP), "
             "plus tubular and pin-fin siblings",
        source="NISTIR 3959 (+ 3941 tubular, 3965 pin-fin)",
        data_file="hx3_nistir3959.json",
        mechanism="single_phase",
        family="rectangular_channel",
        feeds=("A1", "A3", "A4", "A8", "A9"),
        rationale="Helium at 3.5-7.0 MPa, Re 1400-23900, heat flux to "
                  "77 W/cm2: the closest open data to the precooler regime, "
                  "with about fifty pages of tables and a 95 % uncertainty "
                  "budget.",
        unique=("measured channel-to-channel maldistribution, +12 %/-19 %",
                "a friction factor 27-30 % below the accepted correlation "
                "with the cause identified (post-braze tolerance, f ~ h^3)",
                "three geometries on one rig with one protocol - the clean "
                "no-recalibration experiment for A9",
                "bulk basis with a (T_w/T_f)^-0.5 Nusselt correction, "
                "incompatible with HX-2 and correct in its own source"),
    ),
    Case(
        cid="HX-4",
        name="Solar Brayton recuperator parametric study",
        source="NASA CR-1150",
        data_file="hx4_cr1150.json",
        mechanism="single_phase",
        family="plate_fin_offset_strip",
        feeds=("A8",),
        rationale="The only located report with axial-conduction tests and "
                  "manifold/core flow-distribution tests in the same study, "
                  "over four matrix types.",
        unique=("measured conductance KA of brazed specimens, 1.6-1.7x the "
                "calculated value, with an unambiguous sign",
                "core flow maldistribution measured hot and cold "
                "(max/min 1.45 and 1.25) with its pressure-drop multipliers",
                "a fully worked numeric sample case in Appendix C, the "
                "closest thing this project has to an oracle listing"),
        status_note="A8(a) is scored on KA or lambda, NOT on a delta "
                    "effectiveness: the measurand is a conductance from an "
                    "electrical-resistance analogy. Written on delta epsilon "
                    "the criterion would never unblock, because no open "
                    "source publishes one. The manifold tests are "
                    "qualitative, so the manifold half of A8(b) stays amber "
                    "while the core half is green-eligible.",
    ),
    Case(
        cid="HX-5",
        name="Finned tubular core and recuperator submodule at 1140 K",
        source="NASA CR-135158",
        data_file="hx5_cr135158.json",
        mechanism="single_phase",
        family="finned_tube_bank",
        feeds=("A2", "A3"),
        rationale="Covers the hot end and the thermal-structural coupling, "
                  "with a modified Reynolds correlation and thermal cycling "
                  "of a submodule.",
        unique=("an itemised UA loss budget in which maldistribution is a "
                "NAMED 10.0 % line, alongside tolerance and heat leak, "
                "summing to 28.3 % against 27.0 % observed",),
        status_note="No axial-conduction content, contrary to the "
                    "expectation in report 06. Its value is the itemised "
                    "loss budget and the per-block pressure-drop breakdown.",
    ),
    Case(
        cid="HX-6",
        name="User-supplied Kays & London surface (S1...S6)",
        source="user_supplied",
        data_file="",
        mechanism="single_phase",
        family="any",
        feeds=("A1",),
        rationale="Not a repository case but a MODE OF OPERATION: the "
                  "contract accepts surface.source = 'user_supplied' so an "
                  "engineer who owns the book can run their own surface.",
        status_note="The report must state that this part of the chain is "
                    "not validated with repository data. This is the answer "
                    "to the live copyright, and it is a licensing answer, "
                    "not a technical one.",
    ),
    Case(
        cid="HX-7",
        name="Refrigerant coil agreement against two public-domain codes",
        source="NIST EVAP-COND + ORNL HPDM",
        data_file="hx7_refrigerant_oracle.json",
        mechanism="two_phase",
        family="louvered_finned_tube",
        feeds=("H6",),
        rationale="Two independent public-domain implementations of the "
                  "same problem. Agreement between them is evidence about "
                  "the code, not about the world. It feeds H6 alone: H7 "
                  "was moved off it, because the drop-in observables are "
                  "RELATIVE and a model with no absolute reference can be "
                  "scored on them without running either oracle.",
        status_note="Reported as oracle_agreement. NEVER as validated. "
                    "Scriptability confirmed in F0.1: EVAP-COND 5.0 ships "
                    "eleven console executables against one GUI, driven by "
                    "plain-text decks, and HPDM ships a batch build. Both "
                    "are public domain and Windows-only, and neither "
                    "documents its command line, so the version and the "
                    "SHA-256 of the binaries are pinned in the case file.",
    ),
    Case(
        cid="HX-8",
        name="Automotive louvered-fin radiator",
        source="Chang & Wang correlation band (no open experiment found)",
        data_file="hx8_radiator.json",
        mechanism="single_phase",
        family="louvered_finned_tube",
        feeds=("A1", "H4", "H5"),
        rationale="Reproduces the correlation inside its own declared band.",
        status_note="Declared as a mechanism WITHOUT an open experimental "
                    "case. Reproducing a correlation is not validation and "
                    "the report says so in those words.",
    ),
)

#: Cases considered and deliberately left out of v0.1, with the trigger
#: that would bring them in. Naming them is how the scope stays closed.
DEFERRED: tuple[tuple[str, str, str], ...] = (
    ("HX-9", "Hypersonic precooler as a machine",
     "an open source publishing effectiveness AND pressure drop with "
     "geometry; today there is none, so the precooler is a stress case "
     "judged on rejected power and outlet temperature, not a validated "
     "design"),
    ("HX-10", "PCHE and TPMS surfaces",
     "first-hand data; the numbers exist but their sources are paywalled "
     "or second-hand"),
)

#: Gaps that no case covers even in the best outcome. Convention M1 says
#: these must reach the README, not be discovered by a user.
DECLARED_GAPS: tuple[str, ...] = (
    "Hypersonic precooler as a machine - no open effectiveness or "
    "pressure-drop data.",
    "Frost and water condensation on the cold air side - the real problem "
    "of both the precooler and the evaporator.",
    "Automotive radiator with an open experiment.",
    "PCHE and TPMS with first-hand data.",
    "Fouling - only behind a paywalled research project.",
    "Refrigerant distribution between parallel circuits with measured data "
    "- available by oracle only.",
    "Primary-surface recuperator with published geometry and map.",
)

#: Which criteria exist at all, so a missing case can be attributed.
CRITERIA = {
    "A1": "j and f at surface level",
    "A2": "UA at the design point",
    "A3": "UA across the flow/Reynolds sweep",
    "A4": "pressure drop per side",
    "A5": "pressure-drop breakdown by block",
    "A6": "effectiveness as a reporting magnitude",
    "A7": "sensitivity to the working fluid",
    "A8": "axial conduction (on KA/lambda) and maldistribution",
    "A9": "zero recalibration across geometric families",
    "A10": "family structural criteria",
    "H1": "recuperator effectiveness at design",
    "H2": "recuperator pressure-drop ratio",
    "H4": "radiator duty at design",
    "H5": "radiator duty off-design",
    "H6": "condenser and evaporator capacity",
    "H7": "R134a to R1234yf coherence",
    "H13": "zero recalibration ACROSS MECHANISMS",
}

#: Criteria that no dataset can supply because they are verification, not
#: validation, or because they are measured against the code itself.
#: H7 sits here not because it is self-referential but because its
#: evidence is a set of PUBLISHED RELATIVE observables rather than a
#: transcribed dataset: the model is run twice, once per refrigerant,
#: and scored on the signs. Gating it on the oracle would have kept a
#: measurable criterion blocked for want of data it does not need.
SELF_MEASURED = ("A10", "H3", "H7", "H8", "H9", "H10", "H11", "H12",
                 "H13", "H14")


@dataclass
class CaseStatus:
    case: Case
    present: bool
    quantities: int = 0
    marks: dict = field(default_factory=dict)
    qa_checks: int = 0


def status(data_dir: Path = DATA_DIR) -> list[CaseStatus]:
    """Report which cases have data on disk, from the manifest."""
    manifest_path = data_dir / "MANIFEST.json"
    files = {}
    if manifest_path.exists():
        files = json.loads(manifest_path.read_text(encoding="utf-8")).get(
            "files", {})
    out = []
    for case in CASES:
        entry = files.get(case.data_file) if case.data_file else None
        out.append(CaseStatus(
            case=case,
            present=entry is not None,
            quantities=entry.get("quantities", 0) if entry else 0,
            marks=entry.get("marks", {}) if entry else {},
            qa_checks=entry.get("transcription_qa_checks", 0) if entry else 0,
        ))
    return out


def blocked_criteria(data_dir: Path = DATA_DIR) -> dict[str, list[str]]:
    """Criteria with no data behind them yet, and which case they wait on.

    This is the function that keeps the campaign honest: a criterion is
    green only if something measured supports it, so anything listed here
    is BLOCKED by construction (convention M1).
    """
    have: dict[str, list[str]] = {}
    waiting: dict[str, list[str]] = {}
    for st in status(data_dir):
        for crit in st.case.feeds:
            (have if st.present else waiting).setdefault(crit, []).append(
                st.case.cid)
    return {c: cases for c, cases in sorted(waiting.items()) if c not in have}


def main() -> int:
    sts = status()
    print("Phy-HX validation cases\n" + "=" * 72)
    for st in sts:
        mark = "data" if st.present else ("MODE" if not st.case.data_file
                                          else "----")
        cond = "  (conditional)" if st.case.conditional_on else ""
        print(f"[{mark}] {st.case.cid:5s} {st.case.family:24s} "
              f"{st.case.mechanism:13s} feeds {','.join(st.case.feeds)}{cond}")
        if st.present:
            m = st.marks
            print(f"        {st.quantities} quantities  "
                  f"V={m.get('V', 0)} S={m.get('S', 0)} M={m.get('M', 0)} "
                  f"?={m.get('?', 0)}  qa={st.qa_checks}")

    blocked = blocked_criteria()
    print("\nCriteria with no data behind them yet (BLOCKED, not green):")
    if blocked:
        for crit, cases in blocked.items():
            print(f"  {crit:4s} {CRITERIA.get(crit, ''):42s} waits on "
                  f"{', '.join(cases)}")
    else:
        print("  none")

    print("\nMeasured against the code itself, not against a dataset:")
    print("  " + ", ".join(SELF_MEASURED))

    print("\nDeclared gaps (must reach the README):")
    for gap in DECLARED_GAPS:
        print(f"  - {gap}")

    n_present = sum(1 for s in sts if s.present)
    print(f"\n{n_present}/{len([s for s in sts if s.case.data_file])} "
          f"case files present; {len(DEFERRED)} deferred with triggers")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
