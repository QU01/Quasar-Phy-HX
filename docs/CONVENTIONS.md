# Phy-HX — Frozen Conventions

**Status: FROZEN at F0.4.** Changing anything in this document requires a
written reason in the commit message and a re-freeze of the regression anchors
(`--freeze-anchors`). These are not style preferences: every entry below exists
because a specific source, a specific trap, or a specific bug in a sibling
project made it necessary.

Scope: `phyhx-*` schemas, `physics_hx`, `validation/`, and the report. Anything
that emits a number obeys this file.

---

## 0. Why this document exists first

In Phy-CT the equivalent document was written after the first physics module
and two of its rules had to be retrofitted. The most expensive bug of that
project — a −45 % error in mass flow that became −0.56 % when fixed — was a
convention bug: pairing **the area of one plane with the velocity of another**.
Nothing about the equations was wrong.

Heat exchangers offer strictly more chances to make that mistake, because a
heat exchanger has two of everything. So the conventions are frozen before the
first line of `physics_hx.py`.

---

## 1. Stations and sides

**S1 — Station naming is `h1 / h2 / c1 / c2`.**
`h` = hot side, `c` = cold side; `1` = inlet, `2` = outlet. Numeric station
indices `1-2-3-4-6-7` are **reserved for the cycle** (§9) and must never be
used for exchanger-internal stations. A local coordinate along the core is `x`
or the cell index `i`; a cell face is `i±1/2`.

**S2 — "Hot" is the fluid that gives up heat**, always, and the sign of `q` is
positive leaving the hot fluid. This is not obvious in a reversed cycle (an
evaporator's "hot" side is the air, not the refrigerant), so the contract
validator checks it: if `T_h1 < T_c1`, the contract is rejected, not silently
relabelled.

**S3 — Side identity is carried, never inferred.** A function that takes a
side takes it as an explicit argument. There is no "side 0 is always the gas"
rule anywhere in the code.

---

## 2. Thermal magnitudes

**T1 — `UA` is the primary magnitude. `ε` is derived and is a *reporting*
magnitude.**
This is the central VV&UQ decision of the project, and it comes from the
anchor data: at NTU ≈ 16 a **−14 % error in UA moves ε by only 0.9 points**
(derived from CR-120816). Effectiveness does not discriminate where this
project lives, so:

- validation criteria A2, A3 and A9 are written on `UA`;
- A6 exists to *report* `ε`, and **A6 may not be declared green while A2 or A3
  are red**;
- every published `ε` carries `dε/dUA` beside it.

**T2 — Uncertainty is calibrated and reported on the *ineffectiveness*
`(1 − ε)` and on `Δp`, never on `ε`.**
At ε = 0.90 with C\* = 1, a ±20 % band on `h` is ±2 % on ε but ±18 % on the
deficit; at C\* = 0 the same ±20 % on UA is **±46 %** on the deficit, because
the relative error of the deficit is NTU times the relative error of UA. A band
quoted on ε looks reassuring and means nothing.

**T3 — `ε` is defined on `C_min`, and `NTU = UA / C_min`.**
Side-specific effectivenesses are forbidden as `ε`. When a user asks for the
"cold-side effectiveness" (common in recuperator practice) it is emitted as a
**derived, labelled** quantity with its own name, never as `ε`.

**T3b — A published agreement ratio names the hardware it was measured on.**
The anchor's heat-sink UA agreement is **two populations, not one**: unit 1
measured 65–74 % *with one of sixteen liquid passages blocked off*, while
units 2 and 3 measured 92–94 %. Quoting "93 %" without the unit silently
discards the case that shows what a blocked passage costs. Criterion A2 is
scored per unit, and the unit is part of the case data.

**T3c — An agreement ratio also names *which* UA it is against.** CR-1150's
"1.6 % better than predicted" is measured against the **mean of the cold-side
and hot-side UA**; the cold side alone gives 0.57 %. A comparator that
assumes one side reproduces neither number. Where a source averages the two
sides, the case file says so and the comparator averages the same way.

**T3e — Maldistribution is not a property of the exchanger class.** On one
rig, with one protocol, the measured channel-to-channel spread is
**+12 %/−19 %** on the rectangular-channel specimen, **under 2 %** on the
pin-fin, and unmeasurable on the tubular — and the source names the
mechanism, the ratio of core resistance to manifold resistance. So A8(b) is
scored per geometry, and a single global maldistribution allowance would be
wrong three different ways at once.

**T3d — Axial conduction is scored on `KA` or `λ`, never on a Δε.** The one
open source with axial-conduction *tests* (CR-1150 §5) measures conductance
by an electrical-resistance analogy on brazed specimens, not an effectiveness
penalty: measured/calculated resistance came out 0.576–0.629 on every
specimen, so the real `KA` is **1.6–1.7× the calculated value** and the
penalty is worse than designed. Criterion A8(a) therefore reads on the
conductance and its sign; written on Δε it would stay blocked forever,
because no open source publishes a measured Δε from axial conduction.

**T4 — Every `ε` is published together with the `C*` it was computed at, and
compared only against a source value at the same `C*`.**
CR-120816 declares recuperator ε "based on cold-side flow equal to 99 % of the
hot side" and heat-sink ε "based on a capacity-rate ratio of 0.87", while the
actual test C\* ranged 0.944–0.974 and 0.90–0.99. Comparing ε at a different
C\* is comparing a different quantity. The comparator carries `C*` as case
data.

**T5 — `UA`'s reference area is the *total area of that side*, and `UA` is the
same seen from either side; only `U` changes.**
The contract and the report publish **`UA` in W/K**, not `U`. If a `U` is
published at all it appears bonded to its area in the same symbol (`U_o·A_o`).
*This rule is the direct descendant of the Phy-CT bug named in §0.*

**T6 — The mean temperature difference is never the vehicle.**
`LMTD` and the `F` correction factor may appear in the report as commentary,
but **`F` is forbidden as a monitored quantity**: it diverges near a
temperature cross, exactly where the interesting designs live.

**T6b — A multipass arrangement is never approximated by its single-pass
form.** Measured on the anchor's 8-pass cross-counterflow heat sink: read as
counterflow, the ε↔UA identity closes to **−0.23 points**; read as
single-pass unmixed crossflow, it is off by **−10.4 points**. Many passes in
cross-counterflow converge to counterflow, and the error of ignoring that is
forty times the residual we are trying to measure. The pass count is contract
data, and the arrangement used for scoring is named in the case file.

**T7 — The pinch is discovered, not compared.**
The internal minimum approach temperature is computed by the marching solver
segment by segment. A design whose L1 pass finds `ΔT ≤ 0` anywhere inside the
core is **infeasible** — it is not averaged, not warned about, and not
reconciled against the L0 result. This is the analogue of Phy-CT's degenerate
inlet triangle.

---

## 3. Surface and flow quantities

**C4 — `j` is the Colburn factor; `f` is the FANNING friction factor.**
Any function returning a Darcy friction factor says `darcy` in its name. The
factor of four between the two conventions is the most common silent error in
compact-HX literature.

**C5 — `Re` is built on `D_h` and `G = ṁ / A_c`, with `A_c` the *minimum* free
flow area** — except in the families that define their own characteristic
length: **louvered fins use `Re_Lp`** (louver pitch) and **tube banks use
`Re_max`** on the tube diameter with `V_max`. **The characteristic length goes
in the variable name**, always: `Re_Dh`, `Re_Lp`, `Re_max`.

**C5b — `D_h = 4 σ / β` is an identity, not a correlation.**
It is asserted as a unit test. As a consequence, `σ`, `β` and `D_h` are **not
three independent features** anywhere — pick two. A compactness diagram is a
map of iso-`σ` lines.

**C6 — Property basis for `Re`, for `Nu` and for `f` is *case data*, never a
global constant.**
This is a hard requirement discovered in the anchor sources, where two correct
documents use incompatible bases:

| Source | `Re` and heat-transfer properties | Density in `f` | `Nu` correction |
|---|---|---|---|
| NASA MEMO 4-30-59E (HX-2) | **film** temperature | **bulk** | none |
| NISTIR 3959 (HX-3) | **bulk** | bulk | `(T_w/T_f)^0.55` |

Both are right in their own source. The comparator therefore reads the basis
from the case file. A global `PROPERTY_BASIS` constant is a bug by
construction.

Two numbers in that table were verified rather than quoted, and one of them
changed. The HX-2 mixed basis is proved **on the same row**: the film-`Re`
identity closes to a mean of −0.56 % and the bulk-density `f` identity to
−3.0 %, and neither closes on the other basis. The HX-3 exponent is
**0.55, not 0.5** — `Nu_m = Nu·(T_w/T_f)^0.55` reproduces the printed column
to an rms of 0.53 % — and the sign flips to −0.55 when the same correction is
written on the correlation side instead of the data side. All three NIST
reports share the 0.55.

**C6b — `D_h` definition is declared per source.**
HX-2 defines `D = 4·A·L/S` (flow length, minimum free-flow area, total
surface), *not* the local `4A/P`. Declared in the case file and tested.

**C7 — The published `Δp` is the TOTAL for that side**, and the per-term
breakdown is mandatory.
Four terms, always emitted separately: entrance (`Kc`), flow acceleration,
core friction, exit (`Ke`) — plus header/manifold and duct blocks when they
exist. In the anchor machine **41.1 % of the pressure drop is not in the
core** (core 1.86 · end sections 0.77 · heat sink 0.56 · manifolds 0.38 ·
ducts 0.54 = 4.11 %, verified to sum exactly to the printed total).
Criterion A5 exists precisely so that a model cannot hit the total with a
3.5 % core and zero manifolds.

**C7b — The design breakdown and the test map are different quantities and
are never mixed.** In the anchor, the design calculation totals 4.11 % while
the post-test map prints 3.9 % for the same machine; the gap is explained by
the measured test/predicted ratios (111 % on the high-pressure side, 86 % on
the low-pressure side). **A5 is scored block by block against the design
breakdown; A4 is scored point by point against the test map.** Scoring one
against the other builds in a 5 % bias that no amount of modelling will
remove.

**C8 — Fin efficiency is a declared parameter of the case, not a hidden
result.** The anchor sources publish it (η₀ point by point in HX-2; obtained by
iteration with a reported 87 % minimum in HX-1) and admit its uncertainty.
Phy-HX publishes `η_0` alongside every `UA`.

**C9 — Longitudinal (axial) wall conduction is part of the model from F1, not
a refinement.** The parameter is `λ = k_w·A_k/(L·C_min)`. It is negligible in
a car radiator (ε ≈ 0.6) and it *decides the design* in the recuperator
(ε 0.85–0.92) and the cryogenic precooler (ε > 0.95). A model that omits it
predicts ε = 0.98 where the hardware gives 0.93.

> This is not merely advisable, it is required for the anchor comparison to
> mean anything: the BHXU's **"predicted UA" already contains an axial
> conduction correction of −8 % on both exchangers** (CR-120816 Appendix B).
> The 86 % agreement is therefore measured against a prediction that
> included the term. **A Phy-HX model without axial conduction is not
> comparable to the A2 anchor at all** — it would be judged against a
> different prediction.

> Note on naming: in a finned-tube A/C coil the dominant conduction path is
> **tube-to-tube through the fin**, not longitudinal along the tube (measured
> at NIST: 0.13 W out of 5 kW for the tube path, versus a 23 % capacity
> difference between two evaporators differing only by a fin cut). The two
> effects have separate names in the code: `axial_wall_conduction` and
> `fin_bridging_conduction`.

**C10 — A `j` or an `f` without its five reference descriptors is not a
number.** Every correlation, every CFD pair and every dataset row carries:
`D_h` definition · minimum free-flow area `A_c` · heat-transfer area `A_ht` ·
property reference temperature · whether `Nu` is local, module-averaged or
global. The TPMS literature is documented as "fragmented and often
incomparable" for exactly this reason. The high-fidelity contract emits the
five descriptors or the pair does not exist.

**C11 — Every correlation declares its `source` and its validity box, and an
out-of-range evaluation is *labelled*, not rejected.** Marked extrapolation is
the family's honest-failure invariant applied to correlations.

**C12 — The default louvered-fin closure is Wang, Lee, Chang & Lin (1999),
not Chang & Wang.** The `j` side of Chang & Wang is confirmed `[V]` and
stays available, but their friction correlation cannot be transcribed with
confidence (see §8), and the accuracy figure the research phase attributed to
them — 95.5 % of samples within ±15 % — turns out to belong to the 1999
round-tube louvered correlation over 49 samples. That one is fully available,
`j` and `f` both, already C¹-blended across its Reynolds branches. **A
correlation is selected by whether its whole closure can be read, not by the
reputation of its accuracy figure.**

---

## 4. Phase change and wet surface

**P1 — L0 phase change is THREE ZONES**: subcooled / saturated integrated over
quality by 5–7 node quadrature / superheated. The single "equivalent zone" with
a mean quality `x̄` is **forbidden**: the two-phase coefficient varies by a
factor 3–5 along the quality. Segment-by-segment resolution is L1.

**P2 — Two-phase `Δp` green band is ≤ 25 %.** The floor in the literature for
correlations tested against large independent databases is AARE ≈ 30 %. A
tighter green band would be a fiction.

**P3 — On a wet surface the driving potential is ENTHALPY, not temperature**,
and the Lewis factor is not unity (measured 0.92–1.62 in practice). The dry
fin efficiency must never be used on a wet surface: `m_w ≠ m`, and the
substitution overestimates `η_o` by 5–15 points.

**P4 — SHR is an output.** Sensible heat ratio is the result of the coupled
heat-and-mass problem. Accepting it as an input would over-specify the design.

**P5 — Frost is a constraint in v0.1, not a model.** The evaporator requires
surface temperature above 0 °C (`g32`) and the precooler is run above the
frost-formation condition. Frosting is a *dynamic* failure mode (the ATREX
precooler blocked in 60 s without countermeasures, and the countermeasure that
worked was methanol injection — surface chemistry, not geometry).

---

## 5. Fidelity ladder

| Level | Content | Cost target |
|---|---|---|
| **L0** | Enthalpy-marching core, algebraic closures, 3-zone phase change, Kc/Ke/acceleration | ≤ 1 ms/point (single-phase) |
| **L1** | Segmented cells (20–100 per side), local properties, wall conduction, circuit maldistribution | ≤ 5 s |
| **L2/L3** | Offline CFD: periodic unit cell → `j`/`f`; full core as porous medium → maldistribution | offline, never in the loop |

**F1 — The ε-NTU algebra is a degeneracy test, not the engine.** The core is an
enthalpy-marching solver; ε-NTU is its single-segment constant-property special
case and is asserted **bit-exact (< 1e-10)** against the seven closed forms.

**F2 — The periodic unit cell is this project's natural calibration unit** —
the analogue of Phy-CT's MULTALL pair.

**F3 — The role of high fidelity is `coverage`, not `precision`.** Kays &
London and its successors already describe the classical surfaces better than
RANS predicts them (measured RANS error: 4–12 % in `j`, 3–19 % in `f`). CFD
therefore *extends coverage* to surfaces with no experimental data. The single
declared exception is the **compressible precooler**, where the incompressible
tube-bank correlation is wrong by 30–60 % at M ≈ 0.2 and the role becomes
`calibration`.

**F4 — Two-phase never enters the flywheel.** `two_phase ⇒ hifi_source:
experiment`, enforced by a typed exception. A VOF result whose answer depends
on a tunable evaporation coefficient is not a datum.

---

## 6. Units and numerics

**U1 — SI internally, always.** Every public function takes and returns SI.
Source data is stored **in the units as published** (the anchor tables are in
`lbm/s`, `°R`, `psia`, `in H₂O`, `in`) with the unit string recorded per value,
and converted at read time by `validation/units.py`, which has its own test.
CR-135158 states its measurements were made in US customary units and then
prints both; the converter is part of the dataset, not a utility.

**U2 — Absolute temperature in kelvin; the `°R`/`K` trap is unit-tested.**
Any Larson–Miller-like parameter or property fit that takes an absolute
temperature declares its scale in the function name or signature.

**U3 — Pure NumPy in the core.** CoolProp cannot be a runtime dependency of
the core (compiled binary). It is an **offline generator of frozen property
tables** and an optional accelerator with announced degradation. Pure fallbacks
are `psychrolib` (moist air), `iapws` (water/steam), NASA GASP/WASP
(TN D-7808 / TN D-7391, public domain) for He, H₂ and cryogens, and Phy-AT's
`cp(T, FAR)` for combustion gas.

**U4 — Property evaluation is the cost counter of L1, not cell count.** A
4 000-cell mesh is milliseconds in vectorized NumPy; 80 000 scalar property
calls are seconds. Budgets are written on property calls, and bicubic `(p,h)`
tables are an architectural decision, not a later optimization.

**U5 — Bit-reproducibility.** JSON is written with `indent=2`,
`ensure_ascii=True` and `newline="\n"`; `.gitattributes` forces `eol=lf`. A
dataset hash that depends on the operating system is not a hash.

---

## 7. Provenance marks

Every number that enters the system carries one of:

| Mark | Meaning |
|---|---|
| `[V]` | Read in the primary source. Quotable, usable as an anchor. |
| `[S]` | Reliable secondary source (review, textbook, equation-complete reproduction). |
| `[M]` | Our own reasoned estimate. Must state the reasoning. |
| `[?]` | Unresolved. **Forbidden as an anchor.** |

**M1 — A criterion that depends on a `[?]` source is born BLOCKED, not green.**

**M2 — Degradation is labelled.** Any result produced by a fallback path
carries `source` naming the path taken. Silent degradation is a defect of the
same severity as a wrong number.

**M3 — Transcription QA is not digitization error.** A number copied from a
printed table has no digitization uncertainty; it has a transcription check,
which is performed by cross-reading the same quantity from a **second printed
place that was not copied from the first**. Every case file carries its
`transcription_qa` list with residuals.

**M4 — A suspected misprint in the source is stored AS PRINTED, marked `[?]`,
with the reconstruction recorded beside it and never substituted.**
The published record is what it is; our reading of it is a separate claim.
Five such cells have been found so far, each caught by **two independent
identities** and confirmed by re-rendering the page at 10×: two five-digit
Reynolds numbers where four digits are right, a pressure missing a digit, a
transposed wall temperature that throws its Nusselt identity by 2010 %, and a
channel count of 20 that the report's own areas prove to be 12. They live in
a `printed_anomaly` list. A consumer that reads those leaves without the
correction gets nonsense — which is exactly why they carry `[?]` rather than
a quiet fix.

**M5 — Unit fields carry units, never captions.** Sources print things like
`"kN/m2 vs 4.33 predicted overall"` or `"percent of 0.006 in. sheet"`, and a
caption in a unit field breaks every consumer while looking perfectly
sensible to a human. The qualifying words move to `unit_note`; the unit stays
bare and resolvable. This is enforced by an audit over the whole dataset, not
by review: it found 52 broken unit strings the first time it ran.

---

## 8. What must NOT be transplanted from the family

| From | What is not inherited | Why |
|---|---|---|
| Phy-CT / Phy-AT | meridional angles, ψ/φ/ζ, rothalpy, slip, gauging | no blades, no shaft work — the whole chain is off |
| Phy-CT | "one throat chokes" | the analogue here is the pinch, and it is not a sonic block |
| Phy-AT | a single-efficiency campaign | here there are two hard objectives (`ε`, `Δp`) plus mass — the Pareto front is genuinely 3-D |
| **Phy-AT / CT / AC** | **rupture-based Larson-Miller for hot parts** | **a recuperator fails by the air cell CLOSING (1 % accumulated creep strain), not by rupture. Now measured: the stress ratio σ(1 %)/σ(rupture) is 0.43–0.87 at 700–820 °C, and time-to-1 % is 3–12× shorter than time-to-rupture at equal stress. Transplanting the rupture curve overstates life by that factor, silently. Hard check at migration (§11).** |
| Phy-CT | `K_b` burst factor, `AN²` | no rotating disc |
| internal | Gnielinski inside two-phase correlations | Chen / Kandlikar / Kim-Mudawar / Shah were calibrated against literal `0.023 Re^0.8 Pr^0.4` |
| internal | dry fin efficiency on a wet surface | see P3 |
| internal | mini-channel two-phase correlations at conventional scale | Kim & Mudawar under-predicts `h` measurably `[V]` |
| internal | one TPMS unit-cell correlation for another | not transferable `[V]` |
| external | CoolProp as a core runtime dependency | see U3 |
| **external** | **ACHP source code — any of it** | **the repository carries NO licence at all (no file, no header, no metadata), which means all rights reserved. Its segmented-coil architecture may be read and cited; not one line may be copied or vendored. It is also dead since 2021 and no longer imports on a modern NumPy/SciPy.** |
| **HelixHeatX** | **its geometry patterns without its verification absence** | **seven patterns adopted, but the demo has no physics, no contract, no checks and no declared failure - the 5c adopts the structure and adds everything the family calls engineering. See section 15.** |
| **Phy-CT** | **the SCM marching solver as the one L1 engine** | **Phy-CT's L1 is a streamline-curvature march because a turbine passage is an initial-value sweep. A counterflow exchanger is a two-point BVP: marching it (shooting) amplifies errors as exp(NTU(1-C*)). Same fidelity rung, different problem class - see N1/N2.** |
| **Phy-CT / Phy-AT** | **the one-part emission model of layer 5a** | **those projects emit a wheel or a blade row and can afford to draw all of it. A radiator core is 4-5 million B-rep faces and a recuperator is a million; here 5a emits LOD A, B and C and never D. See G1.** |
| internal | the CAD boundary area as a heat-transfer area | OCC measures the boundary of the METAL solid; the closed form is the wetted perimeter of the VOID. Their ratio is not a parity. See G5 |
| **Phy-CT** | **the ensemble spread as the uncertainty** | **five bootstrapped networks agreeing measures whether the surrogate is self-consistent, not whether Manglik-Bergles agrees with a brazed core. Scored on ensemble spread alone the conformal quantile came out at 5.67 and the out-of-sample reliability gap at 0.290, which isotonic recalibration could not close because the SHAPE was wrong and not just the scale. With the declared band folded in: 1.72 and 0.053. See O5.** |
| Phy-CT | the reliability gap measured in sample | the ported form measures the isotonic map's own fit, which is the raw miscalibration with the noise ironed out. It is split here: fitted on one half of the calibration residuals, scored on the other |
| external | `ht` / `fluids` in the core | MIT and pure-Python, so quotable and usable — but they declare SciPy required, so they belong in the test extra, never in the runtime path |
| **external** | **the Chang friction correlation for louvered fins** | **not safely transcribable: independent sources disagree on three symbols and no reading is physical (the majority reading produces an 18–64× discontinuity and `f ≈ 19`). Shipping it would inject an unbounded 2–60× error into every radiator and evaporator pressure drop. See C12.** |

What **is** inherited: `cp(T, FAR)` from Phy-AT, the VV&UQ scaffolding and
contract pattern, the `neural_optimizer` core, `cli_style`, the report and
visualization layer, the 5c partial-class pattern, and the subprocess
orchestration pattern of Phy-HL ↔ Phy-Wing.

---

## 9. Cycle coupling (recuperator only)

**Y1 — Cycle stations are `1-2-3-4-6-7`** and belong to the orchestrator, not
to Phy-HX. Phy-CC writes `(ṁ, T₀₂, P₀₂)` into the cold side; Phy-CT writes
`(T₀₆, P₀₆)` into the hot side; Phy-HX returns `T₀₃`, `dP_cold`, `dP_hot`,
`T₀₇`.

**Y2 — The coupling is a fixed point with three feedbacks**, not a
post-process: `dP_hot` raises Phy-CT's back pressure and lowers the available
expansion ratio; `T₀₃` changes the fuel-air ratio and therefore the hot-side
mass flow and `c_p`; `dP_cold` lands in Phy-CB's budget. Damped Gauss-Seidel,
λ = 0.5, ≤ 8 iterations, and **divergence is reported, never silently
iterated**.

**Y3 — For a coupled recuperator the scalar objective is `Δη` of the cycle**,
not ε. The two design derivatives are twins: **+1 point of effectiveness ≈
+0.35 % cycle thermal efficiency; −1 point of pressure loss ≈ +0.33 %**. An
optimizer that treats ε as the objective and Δp as a mere constraint is
solving a different problem.

**Y4 — The cycle penalises only the SUM of the two pressure losses, and is
indifferent to how they are split.** To first order the cycle sees
`δ_cold + δ_hot` and nothing else. The split that an optimized exchanger
settles at, `ΔP_c/ΔP_h = PR^(1/3)·Φ`, is therefore a **stationarity
condition of the exchanger, not a constraint imposed by the cycle**.

Two consequences, and the second corrects the research phase:

- The objective collapses to **one scalar** (the sum), which is the real
  simplification.
- **`dim(θ)` is NOT reduced.** Report 07 raised the possibility that the
  split ratio is an equality that removes a degree of freedom; it is not,
  because `Φ` depends on each side's surface and area, which `phyhx-1`
  deliberately allows to differ. The constraint **`g_split_stationarity`**
  is therefore typed as a **diagnostic**, not an equality: it reports how
  far a candidate sits from the stationary split, and never forces it
  there.

---

## 10. Frozen-constant discipline

**K1 — No constant is fitted per case, per family, or per fluid.** Criterion A9
and criterion H13 are the enforcement: one set of constants must cover the
offset-strip core, the finned tube bank, the rectangular/tubular/pin-fin
channels and the gas-liquid multipass sink; and one set must cover all four
mechanisms. If a mechanism needs its own correction factor, Phy-HX is not one
system with many mechanisms — it is two programs sharing a README.

**K2 — Learned corrections live in named hooks initialised to unity**, and the
verdict "do not calibrate" is a valid outcome (it has happened twice already in
this family).

**K0 — A constraint is identified by a NAME, not by a number.** The
research reports number their constraints per block, and the blocks
collide: `g13` meant the pressure-split diagnostic in one place and the
creep-strain limit in another, which is two different physical claims
wearing one label. Every constraint therefore carries a spelled key —
`g13_creep_strain`, `g_split_stationarity` — and the numeric prefix, where
it survives, is provenance rather than identity. A number is not a name
when two documents can both claim it.

**K3 — Anchors are frozen with a written reason.** A regression is fixed, not
re-frozen: the model-fingerprint check distinguishes "the constants changed
deliberately" from "the values changed and the constants did not".

---

## 11. Hot-side life

**L1 — The recuperator life criterion is 1 % accumulated creep strain at the
target life, never time to rupture.** The failure mode is the air cell
closing, not the foil breaking. Measured margin between the two criteria:
the stress ratio σ(1 %)/σ(rupture) is **0.43–0.87** in the 700–820 °C band,
and at equal stress the time to 1 % strain is **3–12× shorter** than the time
to rupture (alloy 625 sheet at 760 °C: 12×). A rupture-based transplant
therefore overstates life by up to an order of magnitude, and does so
silently. The migration hard check must include a magnitude test that returns
exactly 1.0 when the rupture curve has been substituted.

**L2 — Larson-Miller units are declared in the signature: `C = 20`,
temperature in **kelvin**, time in **hours**, PLM in the 20 000–24 000 band.**
The °R/K confusion is a known family bug; a second trap lives in the
Orr-Sherby-Dorn form, which is written with `log₁₀` in some sources and `ln`
in others. Any function taking an absolute temperature says its scale in its
name or signature.

**L3 — The oxidative thinning law is `t_eff(τ) = t₀ − 2·√(k_p·τ)`.**
Report 05 §6.5 printed it as `t₀ − 2·k_p·√τ`, which is dimensionally wrong:
the parabolic rate constant carries units of length²/time, so it belongs
*inside* the root. The corrected form is the one implemented.

**L4 — The √τ law REFUSES above 800 °C rather than extrapolating.** Chromia
formers stop obeying parabolic kinetics there: at 900 °C the mass gain of a
chromia-forming foil is **linear, not parabolic** `[V]`, because the scale
spalls and re-forms instead of thickening protectively. Extrapolating a
parabolic law through that transition predicts a thinning rate that is
optimistic without limit, so above the ceiling the model raises a typed
refusal (invariant 3) instead of returning a number.

**L5 — `k_p` ships `[M]` and declared** until the foil-specific wet-air data
are read. The interim value derives from TP347HFG steam data with a ×/÷3
band, and it is labelled as such in every report that consumes it.

> **It is also DERIVED at use, never transcribed.** The F0 report quoted
> `k_p = 6.0e−19 m²/s`; recomputing it from that report's own primary datum
> through that report's own recipe gives **6.03e−20**, a factor of ten
> smaller, and two independent routes agree on the smaller value. A rate
> constant that feeds an exponential life model cannot be carried across a
> document boundary by hand: `structures_hx` recomputes it from the source
> datum and asserts the result.

**L6 — The material-versus-temperature map is `[V]` and fixed**: ferritic
400-series ≤ 600 °C; austenitic 300-series ≤ 700 °C; advanced austenitics and
Ni superalloys 800–850 °C; Co superalloys 900 °C; ceramics or ODS above.
Independently, Cr₂O₃ formers serve to ~800 °C and only Al₂O₃ formers above.

**L7 — Transient plate-to-plate ΔT is a design load, not a footnote.** The
measured figure is **150 °F (83.3 K)** between adjacent plates near the
header during transients, with yield exceeded by 3:1 to 4:1 and blind-plate
tearing observed in **≤ 100 h** of cycling. This is why `core.compliance_strategy`
is contract data: in a brazed plate-fin core the flexibility has to be
designed in, whereas a primary-surface core gets it free from foils joined
only at their ends.

---

## 12. Layers 2-4: the optimizer, the bands and the front

**O1 — The categorical family variable lives in layers 2-4 and nowhere
else.** It selects a plugin and a surrogate. It is never a dimension of a
shared continuous `θ`, because a distance in a space with a categorical axis
is a fiction, and it never enters the dominance: the family is a label that
travels with a point and colours the front. Renaming the families must not
move the front, and a test permutes the labels and checks that it does not.

**O2 — The sizing problem is frozen once and every family is handed the same
object.** Duty, flow rates, pressure budgets, arrangement and packaging
envelope live in one frozen `SizingSpec`. Otherwise "plate-fin wins" is an
artefact of how each family happened to be posed — report 04's leak 1.
Corollary: **"this family cannot meet the spec anywhere in its box" is a
RESULT, not a failure of the run**, and it is the map stage 1 exists to
produce.

**O3 — Dominance is evaluated on the PESSIMISTIC merit, and that is the
default rather than a panel.** Each objective is compared at the unfavourable
edge of its conformal interval; the recommended front is the pessimistic one;
the distance to the optimistic front is reported as *the value of reducing
the uncertainty*. Report 04 left open ([?]-4) whether this REORDERS the front
or merely shifts it. **Measured in F3 on a controlled case**: with the wide-
banded family given a strictly better mean on every axis, the front reorders
once the band ratio passes **1.1× at a 2 % mean advantage, 1.4× at 5 % and
1.7× at 10 %**. The frozen band table contains a ratio of **4.6×** between a
boiling correlation on a foreign basis and a louvered single-phase one — past
every crossover measured. It reorders.

**O4 — The conformal quantile is per Mondrian cell `(family × mode)`, and the
quality gate is per cell too.** A global quantile is set by the worst cell, so
every family inherits the boiling correlation's band. The gate reports every
cell with its `n`, its `R²` and its coverage, and **BLOCKS BY NAME on any cell
below `n_min` that has not been declared out of scope**. An aggregate can hide
an empty cell — the same failure that left Phy-CT's A1 resting on 2 of the 25
points of its band.

**O5 — The conformal score is normalised by the DECLARED correlation band,
not by the ensemble spread.** The band is heteroscedastic in the way the
residual actually is, because a correlation band is a percentage. The model
spread enters in quadrature and is the smaller term. Numbers in §8.

**O6 — A closure with no declared band does not compete.** `band_for` raises
rather than returning a default: a silent default band is the same defect as a
silent default constant. **A two-phase closure declares the band measured on a
FOREIGN database, never the one from its own paper** — Kandlikar is carried at
34.9 % and not at the 18.8 % it reports against its own 5246 points. The two
families whose band nobody has published (`primary_surface`,
`microtube_precooler`) are listed by name, because an omitted family looks
supported.

**O7 — Validity margins are measured in DECADES, not as a fraction of the box
half-width.** A half-width normalisation makes the band — and therefore the
front — move when somebody widens a box in the closure module. Extending the
Manglik-Bergles Prandtl ceiling from 15 to 150 to admit oil pushed air, at
Pr 0.72, from mid-box to the edge of a half-width measure and inflated the
recuperator's band for a bookkeeping reason. In decades air sits 0.16 decades
above the Pr = 0.5 floor whatever the ceiling is, which is the honest
statement.

**O8 — The front is 3-D: deficit · aggregated pumping power · one inventory
axis.** The two pressure drops are FUSED into `W_b = Σ ṁ·Δp/(ρ·η)` with the
real fan and pump efficiencies, which is what buys the dimension the
inventory axis needs; in 4-D with a few hundred evaluations per family almost
every point is non-dominated and the front is noise. The per-side `Δp` remain
constraints, with a **margin**: a design that eats 100 % of its budget has a
50 % chance of missing it, 85 % brings that to 19 % and 70 % to 2 %.

**O9 — `j/f`, the volume goodness factor and Bejan's `N_s` are guardrails,
forbidden as objectives and as constraints.** `N_s` vanishes at both `ε → 0`
and `ε → 1` with its maximum at `ε = 0.5`, so an axis carrying it disappears
exactly where the answer is; it is computed and reported split into thermal
and frictional parts, which is where it does inform. Maximising `j/f` drives
toward low-density surfaces that then need an enormous core, so it is an
objective competing with itself. A test greps the objective, constraint and
off-design name lists for these tokens.

**O10 — Off-design is a constraint, at three points for single phase and five
for two phase, evaluated with the SAME core and no additional model.** Its
weight in the fitness is zero. For a single-phase exchanger `NTU ∝ ṁ^(n−1)`
with `n < 1`, so effectiveness IMPROVES at part load while `Δp` falls with the
square: the binding point is maximum flow and it binds on pressure. That is
the structural difference from Phy-CT, where off-design depended on the least
reliable correlation in the set.

**O11 — The embedding is 12 shared features plus 4 family slots, at least two
of which are signed margins.** `β` is excluded because `D_h = 4σ/β` makes it a
linearly dependent column; `ε` is excluded because it is one minus the
objective and feeding it to the surrogate of that objective is leakage;
absolute area and volume are excluded because they are not comparable between
specs.

**O12 — A plate-fin family carries INDEPENDENT surfaces on its two sides.**
The four BHXU surfaces derived in F0 are not one surface — the recuperator hot
layer is 0.153 in against a 0.125 in cold one — so a symmetric family cannot
write down its own anchor. Posed a liquid-to-air duty, the symmetric version
failed on Reynolds and on mass across most of its own box, which reads as
"this family loses" and means "this family cannot be expressed". The
generality costs budget: nine dimensions instead of seven moved the feasible
count from 32 of 32 to 1 of 24 at the smaller search budget, and the self-test
says so rather than quietly raising it.

**O13 — Dryout is a BOILING transition and a condensing side has no margin to
it.** Scoring one anyway produced a −18.7 % "violation" against a limit that
does not apply. The panel refuses the number and says why, and still reports
it on a boiling side.

**O14 — Guardrail panels ship as DATA, and a boundary that has not been read
in its source is not drawn.** The Wojtan flow-pattern transitions are `[S]` in
report 04 and unread, so panel D ships the operating locus and the limit the
model actually enforces and leaves the boundaries empty and labelled `[?]`. An
invented line on that chart reads as physics.

---

## 13. Geometry, the contract, and what is never drawn

**G1 — The full core is NEVER emitted in B-rep, at any level of detail.**
Layer 5a is the authority for LOD-A (one exact unit cell), LOD-B (envelope
plus the `pattern` that regenerates it) and LOD-C (a 3×3×3 inspection
patch). LOD-D — the fully instantiated core — is **voxel or STL only, and
only when `manufacturing.route` is additive**. The numbers: the reference
recuperator is **2 351 250 cells**, roughly 56 million faces; the reference
radiator is 34 086 cells. This is not a performance note. A brazing
manufacturer works from dies and catalogued rolls and wants the surface
table, the stack height and the header dimensions; **a STEP with four
million faces is a worse deliverable, not a better one.** Rule R9 rejects
any document that claims otherwise, and a B-rep patch above 2000 cells is
refused by rule rather than by the machine running out of memory.

**G2 — `core.pattern` is mandatory in every family and carries the parity
lock.** The area and metal obtained by multiplying the unit cell by its
counts must reproduce what the thermal model used, to **0.5 %**, and the
document declares the tolerance it used so the validator can check that it
is the frozen one — **a contract may not widen its own lock**. This is the
direct analogue of Phy-CT's `A_th_effective_with_fillets`, where the same
decoupling cost 45 % in mass flow; here it would cost the whole UA. The
lock earns its place: the first plate-fin cell carried one separating
plate instead of two and the lock read **−12.3 %** on the metal.

**G3 — `surface_side` is a FIXED-length list of two**, `hot` and `cold`,
and `schema.n_sides` is 2. Three-stream exchangers exist in cryogenics and
are out of scope. The day they are not, the MAJOR goes up.

**G4 — Layer 5a quantises the design, ANNOUNCES it, and asks the physics
again.** A core has an integer number of offset rows, an integer number of
fin cells across its width and an even number of layers. The snapped `θ`
is re-evaluated through L0 and the contract publishes the SNAPPED UA;
`provenance.quantisation` lists every variable that moved with its
before, after and relative change. Publishing the unsnapped number would
describe a core nobody can build, and editing `θ` in silence would be
lying to the optimizer about which point it evaluated — Phy-CT wrote that
reason down when it made the vane count coprime.

**G5 — Two parities, and the area is not one of them.**
`parity_vs_L0` compares pattern×counts against the thermal model, on area
AND metal. `cad_parity` compares what OCC measures on the built cell
against the closed form, on **volume only**. The CAD-versus-analytic AREA
is **refused**, and the refusal is published with its reason: OCC measures
the boundary of the METAL solid and the closed form is the wetted
perimeter of the FLUID CHANNEL. Two attempts to reconcile them
geometrically failed instructively — subtracting the faces on the cell's
bounding planes removes the two faces of the fin wall, which are wetted
and are exactly the `2·h·l` term; and **the streamwise boundary of an
offset-strip cell is not a periodic cut at all, it is the blunt edge of
the strip** (the `2·t·h` term), whose interrupted boundary layer is the
entire point of the surface. A like-for-like area parity needs the cell
built as the VOID with the wall derived from it — LEAP71 pattern 1 — and
belongs to the 5c layer in F6.

**G6 — CadQuery is OPTIONAL with ANNOUNCED degradation.** Without it there
is no STEP, `export_step` returns `None` and says so on screen, and
`run_meta.cadquery` records inside the contract whether a STEP ever
existed. `PHYHX_REQUIRE_STEP=1` promotes the test skip to a failure so CI
can demand the route rather than hope for it.

**G7 — An invalid solid is not exported.** `export_step` raises rather
than writing a STEP that opens to garbage: exporting an invalid solid is
worse than not exporting one.

**G8 — A header is not a manifold.** The *header* is the volume that
distributes into the layers or tubes and is a **perforated pressure
structure**; its check is ligament efficiency and opening reinforcement.
The *manifold* is external piping and its check is nozzle loading. Rule
R22 requires the ligament fields on a header and rejects a `DN` there,
because mixing them is exactly how the ligament check goes unperformed.

**G9 — Two roughnesses, from v0.1.** `eps_friction_um` and `eps_heat_um`
are separate fields even when they start equal: the measurement is
explicit that a single relative roughness cannot simultaneously match the
friction factor and the Nusselt number. Collapsing them and
un-collapsing them later is a MAJOR change.

**G10 — The validator carries physics, and the physics is an INEQUALITY
where an inequality is what is true.** No counterflow exchanger beats the
ideal ε(NTU, C\*) at its own NTU, so an ε above it is rejected outright.
Axial wall conduction can only push ε **down**, so the rule is a ceiling
and not an equality — written as an equality first, it threw out two
perfectly valid contracts whose only sin was carrying a Kroeger
degradation. Below the ideal with `lambda_axial = 0` is also rejected:
with no declared degradation there is nothing to pay for the gap.

**G11 — `shell_and_tube` is NAMED in the enumeration and refused.**
Leaving it out would let somebody invent the name later with different
semantics; naming it and rejecting it is the honest reservation.

**G12 — The broken-contract battery is 26, not 6.** Each one protects a
different decision and each is asserted to be caught **by the rule that
owns it**, not merely to be caught. A validator that has only ever seen
good contracts has demonstrated nothing — and a validator that rejects
everything is no better, so the battery also asserts that none of the 26
rules fires on the healthy document.

**G13 — No NumPy scalars in the contract.** A document carrying
`np.float64` serialises to JSON only by accident of the encoder, prints
as `np.float64(1.8182)` in any report, and is not the same bytes on two
machines. Convention U5 starts with the document containing only things
JSON has names for.

---

## 14. The L1 layer: one cell, three assemblers, the window

**N1 - Shooting is FORBIDDEN in counterflow, structurally.** The
linearised system has a mode growing as exp(NTU(1-C*)): at NTU 30 the
guess error is amplified by 1.1e13 and double precision is gone. This
is not a convergence problem to be fixed by refinement - it is an
invalid formulation, the exact analogue of Phy-CT SS2c. The L1
assembles the coupled system and solves it by Newton on a
block-tridiagonal Jacobian (block-Thomas, O(N)); the self-test
DEMONSTRATES the amplification with numbers instead of citing it.

**N2 - One common cell, three assemblers.** Counterflow is a two-point
BVP; crossflow unmixed-unmixed is an exact cascade march; the multipass
circuit is a directed graph solved by Newton on the few coupling
variables with the exact march inside each tube. Writing one "N-cell
solver" and imposing it on all three is the number-one structural
mistake of the literature (report 02 SS1.1).

**N3 - The crossflow DAG is marched ONCE and never iterated.** Cell
(i,j) depends only on (i-1,j) and (i,j-1); the antidiagonal sweep is
exact and vectorises with no inner loop. Property nonlinearity enters
through a declared outer Picard repeat of the whole sweep - the march
itself is exact. Wall conduction is not resolved in crossflow: it
would break the DAG, and every crossflow member of the family sits
orders below the activation rule (NIST measured 0.13 W out of 5 kW);
that deactivation is DECLARED in the result, never silent.

**N4 - The L1's cost counter is property CALLS, not cells** (U4 made
mechanical). Every property evaluation goes through one counted door;
a vectorised call over a whole mesh is ONE call, and the test pins it:
a frozen solve costs the same number of calls at 24 cells as at 96.
The bicubic-table mitigation of report 02 SS1.5 exists to tame
CoolProp, which is not a dependency here; the family's closed-form
NumPy properties make it unnecessary, and that is a MEASURED statement
(2 calls for a frozen solve, ~30 for a distributed tube), not an
assumption.

**N5 - The cell cp is the SECANT, (h_out-h_in)/(T_out-T_in).** With it
the cell energy balance is exact by construction even when cp varies;
the tangent cp leaves a residual that grows with the cell dT. Below
1e-6 K the ratio is 0/0 and cp(T_mean) takes over. The analytic
derivatives of eps with respect to NTU and C* are programmed BY HAND -
a numerical Jacobian on a 3N-unknown system costs 3N evaluations per
iteration.

**N6 - Two-phase state is (p, h), never (p, T).** At saturation
dT/dh|p = 0 and a Newton in T goes blind. Zones are detected BY
ENTHALPY against the local h_f(p), h_g(p); a zone boundary crossed
inside a cell is INSERTED (the cell split, each piece closed exactly,
the position published) rather than switched; quality clamps to
[-0.05, 1.05] and the clamp is LABELLED, because throwing is what
kills a 1e4-point LHS. Zone transitions blend the coefficient over a
declared band so g(theta) stays C1.

**N7 - The window watches Q, the INEFFECTIVENESS, the normalised
outlet temperature and the per-block dp - and refuses eps, the LMTD F
factor, the global UA and the percent T_out BY NAME, each with its
reason.** At eps = 0.95 a 1 % error in eps is 20 % in (1-eps), which
is what sizes the machine. The two-phase dp green band is +-25 %
because the literature floor is AARE ~30 %: a narrower band would be
fiction.

**N8 - The pinch is a DISCOVERY, not a comparison.** The L0 cannot see
an internal pinch (with constant properties the minimum approach is
always at an end). When the L1 finds an approach below dT_min on a
design the L0 called feasible, the L0 is lying in that region of
theta: the design is REJECTED with the position, never averaged,
never corrected with a factor. This is Phy-HX's "which throat chokes".

**N9 - The wet surface runs only inside its own gate (H8).** Lewis in
the measured 0.92-1.62 [V] band, psychrometrics in range, a surface
that actually reaches the dew point. A wet solve that fails its gate
comes out in DECLARED DRY MODE with the reasons printed - invariant 3,
"no fingiendo". Both branches are exercised in the gate.

**N10 - The tube-to-tube fin effect lives in the TEST PROTOCOL.** At
fixed mass flow the model shows a near-wash (+1.3 % measured here
first, and recorded): the giving tube's two-phase length grows as fast
as the receiving tube's shrinks. The NIST 23 % loss appears under the
BENCH protocol - a TXV holds the exit superheat and the flow is the
free variable; fin conduction drains the superheating tube's wall, the
flow drops, capacity follows. The published diagnostic signature (the
receiving tube's refrigerant dp RISES) is asserted as a test. The
coupling model is first-order [M] over the NIST measurement [V], and
no standard code carries the effect at all (report 02 gap 12).

**N11 - Effectiveness with variable properties divides by the
enthalpy-based maximum duty**, min over sides of what each stream
could absorb between the inlet temperatures. The mean-cp C_min*dT
denominator produced eps = 1.04 on the precooler - an impossible
number that announced the wrong denominator, not wrong physics - and
that regression is pinned as a test. The precooler itself is WATCHED
BY POWER AND OUTLET TEMPERATURE (H9), never by eps.

**N12 - The numerics block is published, never silent** (report 02
SS7.2). N, tolerances, the smoothing band, and the flags
axial_conduction / wall_radiation / property_variation travel in every
result; the axial-conduction decision states which arm of the rule
fired (lambda > 5e-3 or eps > 0.85), and theta gains NOTHING: the L1
has the same design cardinality as the L0, or the fidelity ladder
stops being comparable (SS7.1).

**N13 - Each cell closes with the EXACT eps-NTU of its local
topology, so the scheme has no false diffusion and converges at
second order** - measured ABSOLUTELY against the Mason series, not
mesh-to-mesh. N = 20-40 does what upwind would need 200 for. Mesh
convergence is declared by the doubling protocol with the observed
Richardson order. And a lesson worth keeping: the first Mason
yardstick was evaluated at C* = 1 while the frozen capacities gave
C* = 0.987, and the 3e-3 error that FROZE across every mesh was the
yardstick's, not the solver's - a wrong oracle announces itself by a
mesh-independent error.

**N14 - What the L1 refuses to compute, by name.** The dryout
fraction (g6) has no number because the Wojtan x_di/x_de boundaries
are [?] - paywalled, unread - and the family does not invent
boundaries. The two-phase header split is a flow-pattern phenomenon a
1-D balance cannot see: the header network is single-phase, and the
two-phase split is declared uncertainty plus a design constraint
(g9), not a model. Both refusals carry their reasons in the error
message.

---

## 15. Layer 5c: the void, the derived wall, and the proven seal

**AM1 - The void is the design; the wall is DERIVED.** What the
thermal model computes is the fluid domain (A, D_h, sigma, V); what
gets manufactured is its complement (LEAP71 pattern 1, elevated to an
invariant). Building the wall first and hoping the channel comes out
right is the wrong inversion - like parametrising a blade by the
metal instead of the camber line.

**AM2 - Mutual separation is SYMMETRIC and its cost is measured.**
Each side subtracts the ORIGINAL copy of the other, dilated by the
wall. The HelixHeatX sequence is asymmetric (the second line erodes
against an already-eroded void) and quietly makes A_hot != A_cold !=
what the L0 used. The audit is hard: the subtraction may shave at
most 1 % of a side's core area, measured on the final geometry.

**AM3 - Imposing is not verifying.** After the separation come
fillets, smoothing, print features, IO cuts - each one can pierce
the wall in silence, and a trailing box-AND is the canonical silent
leak (report 05 SS3.2b). S1-S5 therefore run on the FINAL solid,
after the last boolean; and the builder carries a SABOTAGE mode
(drilled plate, box clip) because a verifier that has only ever seen
good parts has demonstrated nothing.

**AM4 - S2 is the check of record, and its READER is verified
against exact answers, twice over.** Connected components of the
complement, envelope closed by virtual caps at the declared ports,
one O(N) union-find pass: topology-tightness, orphan ports, blind
channels, leaks and closed cavities (S4), all at once. The reader
earned its rules the hard way, one measured failure at a time:
(a) the narrow-band background is ambiguous, so the reader
rasterises the NATIVE COMPLEMENT (box minus field) and calibrates
against a sphere AND a hollow box - the sphere alone had passed
while the far field was being read as solid, because a tight sphere
bbox has no far field: a checker validated on a case without the
failure mode has not been validated; (b) `CalculateProperties` after
a boolean is the LIAR (a 30^3-20^3 hollow box reads 26 984 mm^3
native against 19 000 exact, while the slice count reads 18 077):
booleans carve the band but never reclassify the subtrahend's deep
interior; (c) PicoGK 2.2's own `MmToVoxels` calls the INVERSE native
conversion - it multiplies by the voxel size instead of dividing -
found by this reader's off-centre-sphere probe, so the index map is
done by hand against `vecVoxelsToMm`, which is correct.

**AM5 - The voxel rule is law, not advice.** The wall between fluids
must span >= 2 voxels (rule R18). The first sealing smoke ran at
0.3 mm against 0.2 mm plates and the sub-voxel walls DISSOLVED in
the mask - six phantom components, 3.5 cm3 of phantom trapped
powder. The sealing voxel is derived from the thinnest inter-fluid
wall, never chosen for speed.

**AM6 - IO cuts are mandatory.** The derived shell wraps EVERYTHING,
port mouths included: without an explicit cut the piece is blind
behind a dome. The first smoke found exactly that (every port
orphaned) - a real defect, caught by the S-checks on their first
run, the same way F4's parity lock caught the missing plate. The cut
re-runs the teardrop profile through the shell and is the LAST
boolean, so the seal is proven after it.

**AM7 - Printability lives in the SHAPE.** The build axes are the
CONTRACT's pattern axes (z = flow, vertical): core channels are
self-supporting by parametrisation. Horizontal cavity ceilings carry
45-degree roofs; horizontal bores carry teardrop crowns; the fin
leading edges over the distributor strips are bridges of one channel
width, DECLARED against the 2 mm bridge rule rather than hidden.
Downskin is checked analytically from the declared shapes - never
measured on a tessellation.

**AM8 - Implicit fields for the core, lattice for the accessories.**
A surface with a formula is evaluated on the voxel grid in O(N) with
no sampling parameter; lattice is for what genuinely is a beam
network (the print web, the IO supports), and its sampling step is
DERIVED: ds <= h_vox / 3. The demo's 5-um literal oversamples a
0.3 mm voxel by 60x and would grow if the voxel ever changed.

**AM9 - The 5c contains no geometric literals.** Every number that
appears twice will eventually diverge (HelixHeatX's fins kept a
local 0.8f after the voids moved; Phy-CT F8's n_vanes split the same
way). All geometry arrives from the contract through one import that
reads the design vector BY NAME; the only constants allowed are
named rule constants with provenance marks; and a CI test greps the
subcomponent files for the rest. The file list is the BOM: each
subcomponent file declares `// contract-block: <key>` and the
file<->block map is asserted both ways.

**AM10 - Parity is BY LOD, and the area parity is F4's debt paid.**
Volumes compare A<->A, B<->B, D<->D; across LODs only the pattern
relation (V_D ~ counts x V_cell) holds, +-2 % with the edge residual
published. The AREA of the void's surface, minus the cut caps, IS
the wetted area - like for like at last, which is exactly what F4's
refusal said would need the cell built as the void.

**AM11 - The depowder bottleneck is [?] and says so.** S5's d_min
(10*d90 with a 1.0 mm practical floor) is an open item that depends
on the depowdering technique; the number travels with its mark, and
the acceptance criterion of S2/S4/S5 is anchored against COMPUTED
TOMOGRAPHY of the first printed piece - the technique the literature
uses to confirm the channels are clear.

**AM12 - Print features are contract geometry.** The depowder web,
the IO supports and the base projection are parametric parts of the
model that travel in `manufacturing.print_features` - not slicer
folklore nobody records. The interference check proves they never
invade a fluid channel, and the depowder ports they declare feed S5
directly, closing the loop between "I designed a hole to get the
powder out" and "I verified the powder gets out through it".

**AM13 - One instrument per field, and the MESH is the arbiter.**
Volumes of THIN fields (plates, fins, shells - everything inside the
narrow band) are native `CalculateProperties`; centre counting
overstates them by ~h/t per face (measured +18 % on 1.5-voxel fins).
Volumes of DEEP-INTERIOR fields after booleans are counted with the
calibrated reader; the native volume lies there (AM4b). When the two
disagree, the volume by mesh divergence - exact for a closed mesh -
arbitrates: it is what exposed the trimmed-window native reading as
the wrong one (-8.7 % native vs +1.1 % mesh against the analytic
target).

**AM14 - Pattern parity is measured on the INTERIOR window.** A
12-cell demo patch is mostly edge: suppressed border half-channels
and clipped fins swing the full-window number with the voxel (-7 %
at one voxel, +12 % at another) while the interior window sits at
+1.1 %. The full-window residual is still published - it IS the
declared edge effect - and a compensation of two errors adding to a
small number is exactly what the interior window exists to catch:
the first "+2.3 % full" was -15 % missing crest metal cancelling a
+17 % edge belt.

**AM15 - The area parity, measured at last, names its convention.**
F4 refused the CAD-vs-analytic area as a category error; with the
cell built AS the void the like-for-like measurement exists - and it
says the REAL folded surface (crest steps, strip edges, transition
faces) exceeds the Kays & London catalogue formula
`2(s l + h l + t h) + t s` by ~9-12 %, RISING as the voxel refines
(so it is genuine surface, not staircase error). The j/f data were
MEASURED against the catalogue area, so the thermal model must keep
using it; the 5c builds the folded fin (that is what gets printed,
`t*(h+s)` of metal, confirmed by the volume parity at +1.1 %) and
declares the area convention gap instead of hiding it under either
number. Hard parity lives on the volume; the area carries a declared
15 % convention band.

**AM16 - S5 declares its resolution and scales its ball.** A VDB
offset over-erodes by up to a voxel, so the opening runs at
d_min - 2h (conservative against false positives; what it still
traps is CERTAIN trapping). The development-scale case scales d_min
with the geometry - otherwise S5 measures a different physics than
the real part's. And the check's first real catch is a finding worth
the phase: interior-strip powder in a printed offset-strip core can
only leave through the p/2 - t overlap windows, 0.76 mm on the real
recuperator against the 1.0 mm practical floor - the 2-strip demo
patch is green because every channel meets a distributor, and the
3-strip variant is the gate's permanent negative test.

## 16. The product and the cycle seam (F8)

**P1 - The seam lives on THIS side.** Phy-HX imports no sibling and no
sibling imports Phy-HX. A module is reached as a subprocess that
publishes JSON, or by the reference station model in `cycle_match`,
which is `[M]`, stamps `source="phyhx_cycle_reference"` on every port it
writes and appears by name in `provenance.degraded`. This is the pattern
`Phy-CB/cycle_seam.py` established for the Phy-AC seam, transplanted
whole. A reference adapter is not a silent stand-in; it is a labelled
one, and `--strict` refuses to finish on it.

**P2 - Phy-HX itself is never a reference.** The recuperator inside the
loop is `design_space_hx.evaluate` rating a FROZEN theta at the boundary
conditions of the iteration. Freezing theta is what makes this a
matching problem rather than nine coupled design problems, and it is
also what lets the reconciliation diagnostics move a cycle input without
the exchanger quietly following it.

**P3 - Station 3 has ONE definition, and it is checked bit for bit.**
The temperature the combustor consumed and the temperature the contract
publishes are the same float, asserted with `==` and not with a
tolerance. Phy-CT met this bug twice - the area of one plane against the
velocity of another, and `spec.n_vanes` against `theta[Zn]` - and the
answer is not to pick one of the two values.

**P4 - The same rule applies to the CODE that names the numbers.** The
first draft of F8 listed the nine spec numbers in `cycle_match` and the
five port numbers in `phyhx_cli`, in two different spellings, and the
gate check that compared them FAILED. A criterion about not defining
things twice cannot itself be defined twice: `cycle_match` owns the
tuples and the CLI imports them.

**P5 - What does not converge is a failure, not an absence.** A cycle
that did not converge may not be published as a point: the contract
validator refuses it, and the campaign scores it RED rather than leaving
it out. Phy-CT F7 measured what the other choice costs - an ingestion
that "improved" from 62 % to 100 % by dropping half its campaign.

**P6 - A step that loses points is not a step, AND the converse.**
Guard 2 halves the damping when the residual rises. The converse -
relaxing it while the residual falls - is what makes the iteration
budget meetable at all: the C30 map's own contraction factor is about
0.06, so with lambda frozen at the 0.5 report 07 suggests, the error
ratio per iteration is (1 - lambda) = 0.5 and the DAMPING, not the
physics, is the limiter. Measured: 8 iterations and still 13 K out with
lambda fixed, 5 iterations to 0.22 K with it relaxing.

**P7 - The turbine inlet temperature is an OUTPUT.** A microturbine
holds shaft speed and modulates fuel to hold power. The published
quantity is the 30 kW, not the TIT, so the loop solves T0_4 to deliver
the power and the efficiency stays a PREDICTION. Fixing T0_4 to a
plausible value and reading off the efficiency would be reading off an
assumption.

**P8 - A residual on a cycle station is not licence to move a
correlation.** When station 6 misses by 115 K, the reconciliation
diagnostic is allowed to move exactly three inputs - the two isentropic
efficiencies and the pressure ratio, all of which report 07 already
marked `[S]` or `[M]` - and the exchanger is not on the list. Asking for
it by name raises. Two of the three land station 6 while keeping H10
green, which is the finding: the excess sits on the cycle inputs, not on
the heat exchanger.

**P9 - The manifold is charged BEFORE the search.** A manifold drop does
not depend on theta, so it is a fixed toll on the same budget the core
is spending. The first version added it afterwards and produced a design
at 8.1 % dp/p against a 4 % budget - the core had been sized against
money the piping had already taken. When the declared ports alone eat
the whole budget, the run is REFUSED with the arithmetic, because no
core geometry can fix a port that is too small.

**P10 - An unmodelled block is named, never printed as a zero.** With no
manifold declared, the L0 record's `headers` and `ducts` are identically
zero, and printing "0 % of the drop is outside the core" would be a
false claim on a page whose whole argument is that 41.1 % of the anchor's
drop was. The report says NOT MODELLED and quotes the anchor's number.

**P11 - The governing stress is not transplanted between families.** A
brazed plate-fin core is governed by bending of the separator plate over
the fin pitch, which ASME VIII has no rule for; a round-tube coil by
hoop stress in the tube wall, which it does. The report picks by what
the family declares and refuses to produce a life number for a metal
with no creep dataset rather than borrowing another alloy's.

**P12 - The wall map is not a second thermal model.** The metal sits on
the resistance ladder between the two bulks, using the SAME split the
report prints above it. The life is evaluated at the HOT END, never at a
mean, and the strain criterion travels beside the number.

**P13 - A mechanism with no closure is REFUSED by name.** The evaporator
has a wet-surface closure and a measured Lewis gate (H8, green), and no
BOILING mode in the coil family of the design space. Posing it through
the condensing closure would return a number that is wrong in a way
nothing downstream could see, so the product says no and says what is
missing. The refusal is a gate check.

**P14 - The voxel is refused before the search, not diagnosed after.**
The separating plate is a family constant, so the ceiling on `--voxel`
(plate / 2, rule R18) is knowable before a single evaluation. A coarser
voxel does not produce a rougher part; it produces a part whose walls
are not there - the first F6 smoke run asked for 0.3 mm against 0.2 mm
plates and read back six phantom components and 3.5 cm3 of phantom
trapped powder.

**P15 - The report depends on nothing.** No CDN, no web font, no script,
no external image, no plotting library: every figure is an SVG string
built in `report_hx`. The check is a substring scan of the finished
bytes, which is crude on purpose - it cannot be argued with, and it is
in CI.

**P16 - The presentation module is the family's, not this tool's.**
`cli_style.py` is transplanted from Phy-CT with the tool name and the
tagline changed, which is exactly what the module was written to allow.
Its two non-cosmetic rules travel with it: colour turns itself off when
the stream is not a TTY, and with colour off everything printed is
ASCII, because a half-block glyph in a `print` breaks a Windows CI with
a UnicodeEncodeError and not with physics.

**P17 - Under-specified means ASK, not print a usage block.** Omitting
`--mechanism` at a terminal opens the wizard with every flag already
given carried into it; without a terminal it is an error, because a
wizard that answers its own questions from defaults in CI would design a
machine nobody asked for.

**P18 - The design loop is the family's, and the expensive fidelity is
what trains the surrogate.** Latin-hypercube sampling at the EXPENSIVE
fidelity; a surrogate fitted to the L1-minus-L0 RESIDUAL; a cheap inner
NSGA-II that runs on L0 plus that residual; an acquisition batch spent
on the expensive fidelity again; repeat. The inner loop never calls the
L1 - it is hundreds of points per generation and the L1 costs 48x an L0
evaluation. Measured on the anchor: R2 climbs 0.35 -> 0.87 -> 1.00 across
the rounds as acquisition feeds the surrogate the region that matters,
which is active learning doing the thing it exists to do.

**P19 - With L0 as the truth the surrogate is not built, and that is not
the flag being ignored.** The surrogate exists to predict the residual
between an expensive truth and a cheap model; if the expensive truth IS
the cheap model the residual is zero by construction. NSGA-II then runs
on the exact physics, which is better than on a model of it. The run
says so in those words rather than silently building a model of nothing.

**P20 - The residual is measured ONLY where the expensive truth exists.**
A design whose L1 did not converge keeps its L0 answer, is labelled
`fidelity_used = "L0"`, and still counts for the constraints and for the
verified front - it is valid physics. It does not enter the training set,
because a zero residual where the L1 could not be computed teaches the
surrogate that the two layers agree exactly where nobody checked.

**P21 - The L1 corrects the conductance and the pinch, and nothing
else.** It is handed UA and returns temperatures, so the pressure drop
and the mass are L0-exact by construction and a residual on them would
be a residual on noise. The two components are made dimensionless -
`UA_L1/UA_L0 - 1` and `(pinch_L1 - pinch_L0)/dT` - so ONE surrogate can
carry them across specs and mechanisms, which is what H13 is about.
Measured on the anchor: the L1 says the design delivers 9-10 % LESS
conductance than the resistance network claims.

**P22 - `apply_residual` is the exact inverse of `residual`, and they
live next to each other.** The surrogate learns exactly what the search
undoes. If the two ever disagreed about what the two numbers mean, the
search would be optimising something nobody defined - so the inverse
relation is a gate check, not a comment.

**P23 - A caller that supplies MORE information is not refused for it.**
The L1 wanted the two film conductances when it resolved the wall and a
single series UA when it did not, and the caller cannot know which
without duplicating the lambda activation rule. That contract read as
"the L1 diverges on 48 % of the design box"; it was a shape mismatch,
and after the fix the L1 converges on 100 % of it. A solver that has
decided not to resolve the wall can still put two conductances in
series.

**P24 - The front handed to the user contains only evaluations that
really happened.** A surrogate-corrected point may steer the search; it
has never been built and it does not go on the front. And the incumbent
is chosen by DEB's rule, not by a penalty: any feasible design beats any
infeasible one. With `deficit + k*violation` a design that misses a
constraint by a hair gets reported as "the best" while the Pareto front,
which does use Deb, says something else - two answers to one question is
one too many.

**P25 - The budget the user asked for is the budget.** At L0 there is no
surrogate to train, but the rounds are still spent as fresh multi-starts.
The first version broke out of the loop after one round because there
was nothing expensive left to buy, and quietly handed back a search a
third as long: the anchor's UA fell from 8858 to 4582 W/K with no
message saying why.

## 17. Scoring and the release rule (F9)

**V1 - One rating function, six criteria.** A3 to A9 all run the SAME
model over the SAME transcribed geometry at the operating points the
source publishes. If the rating function had to change between them the
criteria would be measuring six different models, and the agreement of
any one of them would say nothing about the others.

**V2 - A criterion is scored by the SOURCE's own metric.** CR-120816
publishes `UA_test/UA_predicted = 86 %`. Scoring this model as a
percentage error against the MEASURED UA would use a different
denominator from the anchor - and would judge the anchor itself at
+16.3 %, i.e. it would fail the very programme whose achievement set the
bar. The metric is the source's ratio, and the band is the source's.

**V3 - Like for like, on both sides of a comparison.** `ua_measured` is
inverted out of a MEASURED effectiveness, so it carries every
degradation the hardware suffers. The model's number is inverted back
out of ITS degraded effectiveness through the same closed form.
Comparing a degraded quantity against a clean surface conductance is the
classic way to obtain a flattering number.

**V4 - The bias may not change sign inside one machine.** The source's
own ratio drifts 83 to 90 % over a 6.4x sweep with ONE sign throughout.
A sign change is two errors cancelling somewhere in the middle, and A3
reports that as RED rather than reporting the comfortable RMS it would
produce.

**V5 - A block that cannot be computed from published geometry is
reported as NOT COMPUTABLE, with its own reason.** Four of the five
blocks of the anchor's pressure allocation have exactly one free
parameter and one target each, so each would land by construction.
Four blocks that land because they were fitted to land is precisely the
compensation A5 exists to forbid, so they are refused instead. What A5
still buys is the block that CAN be computed, checked against its own
published share - which is what stops the total being hit with a wrong
core and compensating manifolds.

**V6 - The same rule for a phenomenon.** NISTIR 3959 publishes the
channel-to-channel spread and how it moves with flow, and neither the
header diameters nor the manifold geometry that produced them. A header
network takes three numbers; choosing three to land on two targets is
fitting. So A8's maldistribution half is scored on the SIGN and the
TREND - both published, both predictions the network makes regardless of
the diameters - and the magnitude is declared NOT COMPARABLE.

**V7 - An operating point may be derived from an OBSERVATION of the
dataset, never from an assumption.** A7 needs a mass flow at 25 and 45
psia and the fluid comparison publishes neither. The seven operating
points hold `p_cold/mdot` constant to 0.19 %, which is a property of the
rig that the dataset itself establishes - so the line is measured,
asserted as a check, and only then used.

**V8 - Fuzzing passes when a point RATES with finite g or REFUSES with a
typed failure**, not when it fails to crash. Three populations, because
they fail differently: LHS(500) for the bulk, every corner of the box
exhaustively (512 in nine dimensions, and the corner that breaks is
never the one you would have sampled), and perturbations of feasible
designs - because a model robust in the wilderness and fragile next to
the answer is fragile where it matters.

**V9 - BLOCKED is not met.** The release rule asks for green or amber
with a NAMED cause. A criterion with no measurement behind it counts
against the release exactly as a red one does, and an amber whose cause
field is empty is an unexplained defect wearing a colour. Both are
asserted by the suite.

**V10 - A release gate is expected to block, and it names every
blocker.** A gate that passes the day it is written is measuring the
author's optimism. Ours blocks on seven, and each one is a decision to
be taken in the open: fix it, or ship v0.1 with it declared.

## 18. The wrap: one core, wound around the machine

*Appended after the freeze. Nothing above is reworded; where this section
touches an earlier rule it says which.*

**W1 - The wrap is an isometry, and the thermal model is not re-rated.**
The parting sheets of an annular core are involutes of one base circle
of radius `r_b`. Involutes of a common base circle are equidistant, so
the plate pitch is the flat one at every radius. Bending the stack maps
`H = 2*pi*r_b` and `W = (r_o^2 - r_i^2)/(2*r_b)`, hence
`W*H = pi*(r_o^2 - r_i^2)`. The wound core has the frontal area, the
surface and the metal of its flat twin, and `evaluate` is called on the
flat twin unchanged. What is claimed is measured: the contract carries
`parity_annular_vs_flat` under the same 0.5 % lock as CAD parity.

**W2 - Three constraints are swapped, none is added.** With an annulus
the three box terms (`gC_envelope_*`) become `gC_annulus_outer_radius`,
`gC_annulus_bend_radius` and `gC_annulus_length`. The count of `g` does
not move, so every layer above the design space is untouched.

**W3 - The annulus is the ninth number, not a tenth.** H11 gives the
recuperator exactly nine numbers. `--annulus` stands in the `--envelope`
slot and the two are mutually exclusive; the bounding box of the annulus
is what is reported where an envelope is expected.

**W4 - The windows are paid for before the search.** Cold air reaches
and leaves the matrix through two windows in the bore. Their length and
their pressure drop are taken out of the budgets BEFORE the optimizer
runs (5 % + 5 %, `[M]`), exactly as P9 does for manifolds, and are shown
as a row of the specification rather than as a degradation: a budget
that is spent on purpose is not a degraded result.

**W5 - The bend radius is a declared criterion.** The tightest bend is
at the bore, `sqrt(r_i^2 - r_b^2)`, and must be at least four plate
pitches `[M]`. A bore too small for the stack is REFUSED with the number
that is missing; it is never clamped.

**W6 - A wound contract is validated on its identities.** Rule R25
checks the kind, the order of the radii, that the stack closes on an
integer number of periods, that the sheet reaches the rim, that the
parity is present and under the lock, the bend radius, the total length
and the single-pass counterflow arrangement. Its broken contracts are a
SEPARATE battery of seven: the battery of section 13 is still 26.

**W7 - The package reads published JSON and nothing else.** P1 holds:
`package_hx` imports no sibling. It reads the combustor's `packaging`
block (schema `quasar-wrap-1`), the turbine's `phyct-radial-1` contract
and the compressor's impeller document, places every part in one frame
(datum: the turbine disc face, +z aft) and writes `phyhx-package-1`. A
sibling that declares itself infeasible is used and NAMED in the notes.

**W8 - A fit is a number with a margin and a mark; a miss is announced.**
Each fit carries its value, its limit, its margin and `[S]` or `[M]`.
An unmet fit, a port whose state differs from its mate by more than 5 %,
and everything the stack does not resolve (duct, collector and cap
losses, thermal growth, bore heat leak, shaft) are written into the
document and the report. None of them is hidden by the layout drawing.

**W9 - The wound meshes are for inspection.** `annulus_sheets_C.stl` and
`annulus_patch_C.stl` are LOD-C (STL only, as for A, C and D) and show
the wound parting sheets. Layer 5c still builds the flat patch; the
sealing checks S1-S5 of section 15 say nothing about a wound part.

---

---

*Frozen 2026-08-27 (F0.4), amended during F0.1/F0.2 as measured data replaced
assumptions — each amendment carries the number that forced it. Sources:
roadmap §1.8; report 01 §9.2 (C1–C8) and §9.3; report 06 §9.4 (the eight
source-derived convention criteria); report 02 §6; report 03 §0; report 04
§0; report 05 §6.5; report 07 §1.8; and the F0 closing reports in
[docs/f0/](f0/).*
