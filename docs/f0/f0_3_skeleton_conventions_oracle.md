# F0.3 / F0.4 — Skeleton, frozen conventions, and the ε-NTU oracle

Main-session deliverables of phase F0. Written in the order they were
built, because the order mattered: the conventions were frozen **before**
the first physics module, which is the one thing Phy-CT could not do and
paid for.

## What was built

| Artefact | What it is | State |
|---|---|---|
| `docs/CONVENTIONS.md` | The frozen rules, 10 sections, each traced to the source or the bug that made it necessary | frozen, audited by 14 tests |
| `validation/units.py` | US customary → SI, part of the dataset rather than a utility | 43 checks green |
| `validation/eps_ntu.py` | The seven closed forms, their inverses, and the ε↔UA identity checker | 25 checks green (V-HX-0) |
| `validation/build_dataset.py` | SHA-256 manifest, provenance census, structural validation of case files | working |
| `validation/cases.py` | Registry HX-1…HX-8; reports which criteria are BLOCKED and why | working |
| `test_phyhx.py` | VV&UQ suite | 37 green |
| `.github/workflows/ci.yml`, `pyproject.toml`, `.gitattributes`, `README.md` | packaging and CI | done |

Layout follows Phy-Wing (flat modules at the repository root), not the
double-folder convention of Phy-CT.

## Why the ε-NTU module exists in F0 rather than F1

The F0 gate requires the seven operating points of HX-1 to be verified
through the ε↔UA identity. Flows, terminal temperatures, effectiveness and
UA are not four independent numbers: any three fix the fourth. Recomputing
the redundant one is a cross-check the source cannot fake, which is exactly
what convention M3 demands of a transcription.

The same module becomes the **V-HX-0 degeneracy oracle** in F1, when the
enthalpy-marching core is asserted bit-exact against it in its
single-segment limit. Building the judge before the thing it judges is
deliberate.

## Findings from building the oracle

Four of the twenty-five checks began as failures and turned out to be
properties of the physics rather than defects in the code. They are now
pinned as tests, because each one is a trap for the F1 implementer.

**1. Both-mixed crossflow is not monotone in NTU.** It rises to a peak and
then declines toward `1/(1+C*)`: past the peak, adding area makes the
exchanger *worse*, because with both streams mixed the extra surface works
against an outlet temperature that mixing has already spoiled. At
C\* = 0.8 the peak is at NTU = 3.325 with ε = 0.6263, comfortably above the
NTU → ∞ limit of 0.5556.

Consequences, both implemented: the ceiling used to reject an impossible
request is the **peak**, not the limit; and the inverse has **two roots**
below it, of which the smaller (less area for the same duty) is returned
and the existence of the other is reported.

**2. Below NTU ≈ 1 the closed forms cannot rank flow arrangements.** The
crossflow-unmixed relation is a fit to the Nusselt/Mason series, and at low
NTU its own error is larger than the real spread between arrangements — it
dips *below* parallel flow by up to 5.1e−3, which is physically impossible,
and it sits below all three mixed forms at NTU = 0.5 by 9.1e−3 while the
genuine spread between those forms is 8.8e−4, **an order of magnitude
smaller than the error**. F1's optimizer must not be allowed to select a
flow arrangement in that corner on the strength of these formulas.

**3. Two arrangements saturate slowly, and for different reasons.** The
crossflow fit's exponent grows only as `NTU^0.22/C*`, so at C\* = 1 it still
reads 0.980 at NTU 500 and needs NTU ≈ 1e4 to pass 0.999. Balanced
counterflow is worse in a more interesting way: `ε = NTU/(1+NTU)` approaches
unity **algebraically**, not exponentially. That is the regime a recuperator
actually occupies, and it is the arithmetic behind convention T2 — the last
points of effectiveness there cost area without limit.

**4. The exponents 0.22 and 0.78 are pinned by one identity.** At NTU = 1
both powers become 1, and the crossflow fit coincides *exactly* with the
C_min-mixed closed form. That holds only if the two exponents sum to one, so
a single check catches a typo in either.

Also confirmed, and worth stating as a number: at NTU 16, a **−14 % error in
UA moves ε by 0.89 points**. That is convention T1 in one line, and it is why
criterion A6 exists to report rather than to approve.

## Findings that came back from the HX-1 transcription and changed the rules

Four corrections were folded into the frozen conventions as soon as the
anchor was transcribed. Three of them contradict what the research reports
had assumed, which is the point of transcribing rather than quoting.

**Non-core pressure drop is 41.1 %, not 43 %** (C7). The five printed blocks
sum to the printed total exactly, so the figure is now the measured one.

**The design breakdown and the test map are different quantities** (C7b).
The same machine prints 4.11 % as a design calculation and 3.9 % as a
post-test map, the gap explained by measured test/predicted ratios of 111 %
and 86 % on the two sides. A5 is scored against the design breakdown, A4
against the test map; mixing them would bake in a 5 % bias.

**The anchor's "predicted UA" already contains a −8 % axial-conduction
correction** (C9). The 86 % agreement is therefore measured against a
prediction that included the term, so a Phy-HX model without axial
conduction is not comparable to the A2 anchor at all — it would be judged
against a different prediction. This turns C9 from advisable into required.

**The heat-sink agreement is two populations, not one** (T3b). Unit 1
measured 65–74 % *with one of sixteen liquid passages blocked off*; units 2
and 3 measured 92–94 %. The single "93 %" quoted in the research report
hides the more informative case. A2 is scored per unit.

## One finding from re-deriving the identity independently

The transcription was checked against this session's own ε-NTU module rather
than taken on trust. The recuperator identity closes to **+0.06 points** at
the declared basis C\* = 0.99, and stays within **±0.18 points** across the
whole range of C\* actually seen in the tests (0.944–0.974) — so the closure
does not depend on resolving the C\* ambiguity.

The heat sink gave a second result that became convention T6b. It is an
8-pass cross-counterflow exchanger. Scored as counterflow, the identity
closes to **−0.23 points**; scored as single-pass unmixed crossflow, it is
off by **−10.4 points**. Many passes in cross-counterflow converge to
counterflow, and the cost of ignoring that is forty times the residual the
campaign is trying to measure.

## State of the campaign

Every acceptance criterion that needs data is currently **BLOCKED**, and
`python validation/cases.py` prints the list with what each one waits on.
That is the correct state, not a defect: nothing has been validated yet, and
the registry is built so it cannot report otherwise.

The one red test in the suite — `test_every_case_file_declares_units_and_qa`
— is also correct: two transcribed case files are still missing their
`transcription_qa` cross-checks, and the suite will stay red until they have
them.
