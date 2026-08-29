# F0.2 — HX-1 transcription: the NASA Brayton Heat Exchanger Unit (BHXU)

**Phase**: F0.2 (table transcription) · **Case**: HX-1, the anchor of Phy-HX —
the "TP-1730 of Phy-HX" · **Date**: 2026-08-27 · **Status**: transcribed,
QA-crossed, 14 green / 4 amber, 5 open `[?]`.

**Deliverable**: `validation/data/hx1_bhxu.json` (schema `phyhx-case-1`,
89 266 bytes, ASCII-only, LF line endings, 246 marked numeric leaves:
**217 [V] · 3 [S] · 16 [M] · 10 [?]**).

> **This is transcription QA, not digitization error.** Nothing in this case was
> read off a curve. Every value is a number printed in a table or in running
> text, and every block was cross-checked against a **second printed place that
> was not copied from the first**. The residuals in §4 measure agreement between
> two printed statements — they are not the accuracy of a graph reader. The one
> figure that was looked at (TM X-52844 Fig. 9) served only to corroborate the
> direction and rough size of numbers that are printed in the text, and no
> figure reading is stored as data. This is the structural difference with
> Phy-CT that the roadmap §2 promised: **Phy-HX has no digitization phase.**

---

## 1. The two documents and what each publishes

| | **NASA CR-120816** | **NASA TM X-52844** |
|---|---|---|
| Title | *Brayton heat exchange unit development program* | *Design description and performance test results from two identical Brayton heat exchanger units* |
| Authors / date | Morse, Richard & Duncan — AiResearch Manufacturing Co. report 71-7450, contract NAS3-10607, 29 May 1971 | G. N. Kaykaty, NASA Lewis — IECEC-5, Las Vegas, 21–24 Sept 1970 |
| NTRS ID | 19720010402 | 19700022685 |
| Local file | `validation/sources/cr120816.pdf` | `validation/sources/tmx52844.pdf` |
| SHA-256 | `9b157eb31a304a8417f25f001170aa5d1368fb3bb6edf2840021591fdfe024d0` | `4253dc323f064e620fbfa10dfe9e4e38d65c892430c0b26009f6d0c7d5733cc1` |
| Size / pages | 8 873 534 B / 184 PDF pages | 4 118 400 B / 13 PDF pages |
| Text layer | yes (NTRS OCR, usable; verified against page images) | yes |
| Rights | US Government work, public domain | US Government work, public domain |

**Page-reference convention used throughout the JSON**: report page first, PDF
page in parentheses where they differ. In the body of CR-120816,
`PDF page = report page + 12`.

### What CR-120816 publishes (the primary source)

| Item | Where |
|---|---|
| BHXU design conditions | **Table 1**, p. 3 (PDF 15) |
| Recuperator design summary (geometry + weights) | **Table 2**, p. 6 (PDF 18) |
| Heat sink design summary (geometry + weights) | **Table 3**, p. 8 (PDF 20) |
| Design + 6 off-design conditions (ṁ, T, p, both sides) | **Table 4**, p. 12 (PDF 24) — reprinted verbatim as **Table 30**, p. 128 (PDF 140) |
| Performance map: ε of both exchangers, ΔP gas, ΔP liquid, 7 points | **Table 5**, p. 12 (PDF 24) |
| **ΔP breakdown by block, 5 blocks + 8 sub-items + total** | **Table 6**, p. 13 (PDF 25) |
| The five parametric fin sets (fpi, type, plate spacing, offset length, thickness) | **Table 7**, p. 19 (PDF 31) |
| End-section designs for balanced ΔP (5 cases, the chosen one named) | **Table 12**, p. 56 (PDF 68) |
| BHXU designs at several capacity-rate ratios | **Table 13**, p. 65 (PDF 77) |
| Performance test conditions (air simulation, 9 columns) | **Table 31**, p. 129 (PDF 141) |
| Instrumentation accuracy budget | **Table 32**, p. 133 (PDF 145) |
| Xe-He performance, **unit 1** | **Table 33**, p. 153 (PDF 165) |
| Xe-He performance, **units 2 and 3** | **Table 34**, p. 154 (PDF 166) |
| **UA_test/UA_predicted**, recuperator | text, p. 131 (PDF 143) |
| **UA_test/UA_predicted**, heat sink unit 1 | text, p. 139 (PDF 151) |
| **UA_test/UA_predicted**, heat sink unit 2 | text, p. 145 (PDF 157) |
| Liquid ΔP revision factors (×2, ×1.5, ×1.3) | text, p. 153 (PDF 165) |
| Axial conduction penalty on UA (both exchangers) | text, p. 55 (PDF 67) |
| Maldistribution temperature map, low-pressure transition | text, p. 139 (PDF 151), Fig. 66 |
| Description of `PLATE-FIN 5` / `PLATE-FIN 7B` / `H 0415` / `H2300` | **Appendix A**, pp. A-1 ff (PDF 167 ff) |
| *Axial conduction in counterflow heat exchangers* | **Appendix B**, pp. B-1 ff |

### What TM X-52844 publishes (the independent second witness)

Design conditions (**Table I**), recuperator design summary (**Table II**),
heat sink design summary (**Table III**), and — in running text, not only in the
figures — the **krypton vs He-Xe 83.8 effectiveness difference**, the heat-sink
ΔΔε at 35 psia, the measured/predicted He-Xe pair at 45 psia, the measured
liquid ΔP at design flow, the ε-vs-pressure trend, the turbine-inlet-temperature
sensitivity, and the accumulated operating hours. **Every number transcribed
from TM X-52844 is a printed number in the text or in Tables I–III.**

---

## 2. What was transcribed

### 2.1 Geometry — recuperator (42 fields)

Pure counterflow plate-fin core with crossflow triangular end sections.
Flow length **19.7 in**, flow width **8.45 in**, stack height **19.8 in**.
Hot side = **low-pressure** side (turbine exhaust): fins **0.153 in** high,
**16 fpi**, **0.004 in** thick, offset rectangular. Cold side = **high-pressure**
side (compressor discharge): **0.125 in**, **16 fpi**, **0.004 in**, offset
rectangular. Nominal plate **0.008 in**, graded to **0.020 / 0.016 / 0.012 in**
for the first, second and third plates in from the side plates (thermal-stress
grading during transients). **66 sandwiches each side**, three flow-divider
strips per sandwich, side strips **0.1 in**, side plate **0.06 in**. Material
**AISI 347 SS throughout, entirely brazed**. Counterflow section **178 lb**,
end sections **23 lb**. End sections: hot end **3.85 in** / cold end **1.3 in**,
RATIO 0.65 / 0.55, fins **10 fpi**, **0.004 in**, **plain** rectangular.
Design UA margin **20 %**; axial conduction penalty **≈8 %** of equivalent UA;
minimum fin efficiency **87 %**.

**Offset lengths are not printed in Table 2.** They were recovered by matching
Table 2 against Table 7: the hot side is uniquely **fin set 4** (16 fpi,
0.153 in, **1/7 in** offset) and the cold side uniquely **fin set 3** (16 fpi,
0.125 in, **1/8 in** offset). This confirms report 06's inference that the built
core is the **4–3 pair**, and the two offset lengths are carried as **[S]**,
not [V].

### 2.2 Geometry — heat sink (32 fields)

Eight-pass cross-counterflow plate-fin, gas in a single pass, **two redundant
liquid circuits**. Gas flow length **16.15 in**, liquid flow length **20.0 in
per pass**, **8 passes**. Gas fins **0.125 in / 16 fpi / 0.004 in** offset
rectangular (= fin set 3 again). Liquid fins **0.05 in / 20 fpi / 0.002 in**
offset rectangular. Plate **0.010 in**, **31 gas sandwiches**, **32 liquid
sandwiches of which 16 are inactive at any time** — so thermodynamically the
gas passages are *double*-sandwich passages. Stack **6.4 in**, side plate
**0.06 in**, weight **160 lb dry / 174 lb wet**, 347 SS, brazed. Pass turning
is by **mitered fin turning sections internal to the liquid sandwiches**,
triangular, same 20 fpi geometry, sized for equal flow area in the turn as in
the pass. Design capacity-rate ratio **0.87**, UA margin **10 %**, axial
conduction ≈**8 %**.

### 2.3 The seven operating points (Tables 4 + 5 + 33 + 31)

Gas flow sweep **0.38 → 2.5 lb/sec = 6.58×**. Inlet temperatures essentially
fixed (hot 1701–1709 °R, cold 738–740 °R).

| | ṁ_hot lb/s | p_hot psia | p_cold psia | ε_rec | ε_hs (2/3) | ε_hs (unit 1) | ΔP gas % | ΔP liq psi (2/3) | ΔP liq psi (unit 1) |
|---|---|---|---|---|---|---|---|---|---|
| Design | 1.28 | 24.1 | 43.1 | 0.941 | 0.946 | 0.920 | 3.9 | 4.5 | 6.0 |
| I | 0.38 | 6.86 | 12.8 | 0.955 | 0.965 | 0.95 | 7.5 | 1.0 | 1.3 |
| II | 0.55 | 9.95 | 18.5 | 0.955 | 0.965 | 0.945 | 6.3 | 1.5 | 2.0 |
| III | 0.76 | 13.9 | 25.6 | 0.950 | 0.96 | 0.94 | 5.3 | 2.3 | 3.0 |
| IV | 1.0 | 18.1 | 33.7 | 0.945 | 0.955 | 0.93 | 4.8 | 3.2 | 4.3 |
| V | 1.5 | 27.2 | 50.5 | 0.935 | 0.94 | 0.915 | 3.9 | 5.3 | 7.1 |
| VI | 2.5 | 45.3 | 84.25 | 0.920 | 0.92 | 0.89 | 3.0 | 10.1 | 13.4 |

Each point also carries the **air-simulation flows** of Table 31 test (3)
(hot air 0.680 → 1.33 lb/s, cold air 0.673 → 1.32, liquid 0.365 → 0.714; hot
air inlet 730 °F, cold air inlet 70 °F, liquid inlet 30 °F) and two derived
`[M]` quantities: NTU at the declared basis C* = 0.99, and **dε/d(ln UA)** —
the number criterion A6 requires beside every ε.

### 2.4 ΔP breakdown (Table 6) — transcribed exactly as printed

| Block | ΔP, percent |
|---|---|
| Recuperator (counterflow core) | **1.86** |
| Recuperator end sections | **0.77** |
| Heat sink exchanger | **0.56** |
| Manifolds — cold in 0.095 · cold out 0.068 · hot in 0.198 · hot out 0.019 | **0.38** |
| Ducts — hot in 0.16 · hot out 0.16 · cold in 0.13 · cold out 0.09 | **0.54** |
| **Total BHXU** | **4.11** |
| *(requirement, Table 1 / TM Table I)* | *4.5* |

**41.1 %** of the gas pressure drop is outside the recuperator core (report 06
quotes 43 %; the exact arithmetic on the printed table is 41.1 %). The core
alone is 45.3 %, the heat sink 13.6 %.

### 2.5 UA_test / UA_predicted — exactly what is printed

> "Comparing test performance with the predicted performance for this unit,
> shown by the dashed line in Figure 63, the ratio of test UA to predicted UA
> varies from 83 percent at 12.5 lb/min to 90 percent at 80 lb/min. At the
> simulated design flow of 41 lb/min, test UA is 86 percent of predicted."
> — CR-120816 p. 131 (PDF 143), **recuperator, BHXU 1**

> "…the ratio of test UA to predicted UA varies from 65 percent at 12.5 lb/min
> airflow to 74 percent at 80 lb/min. At the simulated design point of
> 49 lb/min, the test UA is 70 percent of predicted. It should be noted that
> these tests were conducted with one (of a total of 16) of the liquid passages
> blocked off to prevent leakage from that passage."
> — CR-120816 p. 139 (PDF 151), **heat sink, BHXU 1**

> "…the ratio of test UA to predicted UA varies from 92 percent at 12.5 lb/min
> airflow to 94 percent at 80 lb/min. At the simulated design point of
> 49 lb/min, the test UA is 93 percent of predicted."
> — CR-120816 p. 145 (PDF 157), **heat sink, BHXU 2**

Also transcribed: gas ΔP test/predicted at the simulated design point —
**high-pressure side 111 %, low-pressure side 86 %**; liquid ΔP
**12.3 psi measured against 6.2 psi predicted** in the single-unit heat sink
test; the three revision factors **×2 (unit 1), ×1.5 (units 2/3), ×1.3 (unit 3
measured)**; and the test capacity-rate ratios (**0.944–0.974** recuperator,
**0.90–0.99** heat sink combined-unit, **0.83** heat sink single-unit).

### 2.6 Krypton vs He-Xe 83.8

> "The difference in effectiveness due to the change in fluids is 0.035 at a
> compressor discharge pressure of 25 psia and increases to a difference of
> 0.05 at a compressor discharge pressure of 45 psia."
> — TM X-52844 p. 3 (PDF 5), Fig. 9

Sign is stated explicitly and is not negotiable: *"The resulting effectiveness
with helium-xenon is higher than with krypton at all pressure levels. The
improved thermal conductivity of the helium-xenon over krypton is responsible
for the increase in effectiveness."* Corroborating printed values: heat sink
**≈0.04 at 35 psia** at equal flow-rate ratios (Fig. 10); Concluding Remarks
*"increased the recuperator effectiveness by as much as 0.05"*; He-Xe measured
**0.90** vs predicted **0.89** at 45 psia / TIT 1600 °F.

**Gas properties: not published.** Neither document prints numeric *k*, *c_p*,
*μ* or *Pr* for either fluid. The only property statement in either report is
CR-120816 p. 17 (PDF 29): final-design He-Xe viscosity and thermal conductivity
came from **University of Iowa data predicted with Chapman-Enskog theory**, and
using them **raised the operating-temperature Prandtl number about 7 %** over
the preliminary study, reducing estimated gas film coefficients about 7 %.
The two fluids have the **same molecular weight, 83.8** — by design — so the
pair is a clean test that a model uses real Pr and k and not a fitted constant.
Recorded as `[?]`.

### 2.7 The declared effectiveness basis — captured, because it is the trap

| | declared basis | actual test C* |
|---|---|---|
| Recuperator | "cold-side flow rate equal to **99 percent** of the hot-side flow" (Table 5 footnote *) ⇒ C* = 0.99 | **0.944** (hot-side min) to **0.974** (cold-side min) |
| Heat sink | "gas capacity rate equal to **87 percent** of the liquid capacity rate" (Table 5 footnote **; Table 1 and TM Table I: capacity-rate ratio hot/cold = 0.87) ⇒ C* = 0.87, gas is C_min | **0.90 to 0.99** (cold-side min in every case) in the combined-unit tests; **0.83** in the single-unit test |

Every ε in the JSON carries its basis C* in its own `note`. Comparing ε computed
at a different C* against these numbers compares a different quantity — this
satisfies convention C1 of the roadmap (§1.8) and report 06 §9.4-1.

---

## 3. Conventions frozen from this case

- **ε basis** — as above, per exchanger, always published beside the number.
- **Property basis of the predicting code** — `PLATE-FIN 5` / `PLATE-FIN 7B`:
  perfect gas on the gas side; **all properties at the BULK AVERAGE temperature
  on each side**; friction density = **reciprocal of the average specific
  volume**; entrance/exit losses as fixed multiples of the pertinent velocity
  head; **return-pan ΔP neglected**; fin efficiency by iteration; separate
  Lagrangian interpolation tables of **f and f/j** vs Reynolds per fin.
  ⚠ The *tubular* program `H 0415` in the **same appendix** uses a **FILM**
  temperature. Two incompatible conventions in one appendix — carry the
  convention as a per-case datum, never as a global constant.
- **D_h** — **not published**, for any of the four surfaces. Neither is σ, β,
  minimum free-flow area, frontal area, or total heat-transfer area. These must
  be derived from the fin geometry and declared; nothing about D_h in HX-1 is [V].
- **ΔP basis** — total, includes manifolds and ducts, five-block breakdown from
  design calculations; test data reduced as **σ·ΔP_T with σ = ρ_gas [lb/ft³] /
  0.0765** and ΔP_T the **total** (not static) flange-to-flange drop, static
  differentials corrected for the inlet/outlet velocity-head difference.
- **Fin efficiency** — a declared parameter, not a hidden result: minimum **87 %**
  across the parametric study, obtained by iteration.
- **Units** — US customary throughout; stored exactly as printed.

---

## 4. Transcription QA — every check and its residual

Rule: each transcribed block is judged against a **second printed place that was
not copied from the first**. 18 checks, **14 green / 4 amber / 0 red**.

| # | Check | A vs B | Residual | Status |
|---|---|---|---|---|
| 1 | Recuperator geometry | CR Table 2 ↔ **TM Table II** (different report, year, organisation) | **0 of 21 shared fields differ.** CR adds two weights TM does not print | green |
| 2 | Heat sink geometry | CR Table 3 ↔ **TM Table III** | **0 of 15 shared fields differ.** CR adds dry/wet weights | green |
| 3 | Fin identification / offset lengths | CR Tables 2 & 3 ↔ **CR Table 7** | Unique match on 3 of 4 surfaces (hot = set 4 @ 1/7 in; rec-cold and HS-gas = set 3 @ 1/8 in). Confirms the **4–3 pair**. HS liquid fin matches **no** set ⇒ its offset stays `[?]` | green |
| 4 | Design conditions | CR Table 1 ↔ **TM Table I** | **0 of 13 fields differ**; CR adds the structural footnote (30.5 / 56.0 psia) | green |
| 5 | ΔP breakdown closure | Table 6 block rows ↔ Table 6 printed subtotals/total | manifolds 0.380 vs 0.38 (**0.000**); ducts 0.540 vs 0.54 (**0.000**); total 4.110 vs 4.11 (**0.000**). Exact to the last printed digit on all three | green |
| 6 | End-section ΔP | Table 6 (0.77 %) ↔ **Table 12 case 1** (0.774 %, named as the final design on p. 56) | **−0.004 pts, −0.52 %** (rounding). Ratios 0.65/0.55 match Table 2 exactly; heights 3.75/1.185 in vs Table 2's 3.85/1.3 in (+2.7 %, +9.7 %) — the built end sections are slightly taller than the balanced-ΔP optimum | green |
| 7 | Allocation vs requirement | Table 6 total 4.11 % ↔ Table 1 / TM Table I 4.5 % | **−0.39 pts (−8.7 %)**, correct direction for a design margin | green |
| 8 | **ε ↔ UA identity, recuperator** | ε objective 0.95 (Table 1) + "actual UA will be 86 percent of the analytically predicted design UA" (p. 149) ↔ printed ε 0.941 (Tables 5/33/34) | At C\* = 0.99: NTU(0.95)=17.395, ×0.86 → **ε = 0.9416 vs 0.941 → +0.06 pts**. At C\* = 1.00: +0.13 pts. **Three independently printed numbers closing to a tenth of a point** | green |
| 9 | **ε ↔ UA identity, heat sink** | UA 70 % (unit 1) and 93 % (units 2/3) from ε objective 0.95 ↔ printed 0.920 and 0.946 | At C\* = 0.87 pure counterflow: **−0.56 pts** and **−0.23 pts**, same sign. Expected: the unit is 8-pass cross-counterflow with mixing between passes. Assuming instead that "predicted" carries the 10 % design margin **overshoots** (+0.51, +0.59) ⇒ **"predicted UA" = analytical prediction for the as-built core, not the required UA**. That disambiguation matters for how A2 is scored | green |
| 10 | **Liquid ΔP arithmetic closure** (5 printed statements) | ×2 / ×1.5 / ×1.3 and 12.3 vs 6.2 psi and "75 % / 65 % of unit 1" ↔ Table 33 vs Table 34, all 7 points | T33/T34 = 1.333, 1.300, 1.333, 1.304, 1.344, 1.340, 1.327 vs expected 1.3333 — **max residual 0.033 (2.5 %)**, all from 2-sig-fig printing. 12.3/6.2 = **1.984** vs "factor of 2" (−0.016); 0.75×1.984 = **1.488** vs stated 1.50; 0.65×1.984 = **1.290** vs stated 1.30. Back-solves the **never-printed original prediction: 3.0 psi at design** | green |
| 11 | Off-design conditions printed twice | CR Table 4 ↔ **CR Table 30** | **0 of 30 numbers differ.** Two OCR artefacts in Table 30's text layer ("7.40", "J2.8") resolved against page images — transcription-layer noise, not source disagreement | green |
| 12 | **Typo detector on the sweep** | Table 4 cold-side pressures ÷ Table 4 hot gas flows | 33.672 / 33.684 / 33.636 / 33.684 / 33.700 / 33.667 / 33.700 psia per lb/s — mean 33.678, **max deviation 0.12 %** over a 6.58× turndown. A single transposed digit in those 14 numbers would show up as a several-percent outlier; none does. Hot-side p/ṁ is likewise constant (18.13 ±0.4 %) over the six off-design points, with the design point **+3.8 %** high — consistent in sign with its lower ΔP (3.9 % vs up to 7.5 %) | green |
| 13 | **The map is printed twice** | CR Table 5 ("Design and Off-Design Performance", p. 12) ↔ CR Table 34 ("BHXU's 2 and 3 Performance with Xe-He 83.8", p. 154) | **0 of 28 numbers differ** | green |
| 14 | Working-fluid Δε | TM p. 3 recuperator (0.035 @ 25, 0.050 @ 45) ↔ TM p. 3 heat sink ("about 0.04" @ 35, equal flow-rate ratios) and Concluding Remarks ("as much as 0.05") | Interpolating the recuperator pair to 35 psia gives 0.0425 vs "about 0.04" → **0.003**. Sign identical in both exchangers and in the Concluding Remarks; the 0.05 matches the 45 psia value exactly | green |
| 15 | Design gas ΔP: map vs breakdown | Table 5 design 3.9 % ↔ Table 6 total 4.11 % | **−0.21 pts (−5.1 %).** Not the same quantity: p. 11 says Table 6 is "based on design calculations" and Table 5 "based on the results of the performance and acceptance tests". Direction explained by test/predicted 111 % (HP) and 86 % (LP) | **amber** |
| 16 | Package weight and envelope | CR p. 4: 440 lb, 22.5 × 49.5 × 56.0 in ↔ TM p. 1: 450 lb, 22 × 49 × 56 in | **+10 lb (2.3 %)**; envelope agrees to rounding. CR says "estimated" (final design report, 1971); TM reports as-tested hardware (1970). Both transcribed | **amber** |
| 17 | Low-pressure outlet manifold | CR p. 55: "about 10 percent of the pressure drop in the heat sink exchanger core" ↔ Table 6: hot outlet 0.019 %, heat sink 0.56 % | 0.019/0.56 = **3.4 %, not 10 %**. May not be the same manifold, and the two percentages refer to different local pressures. Open ambiguity; changes no transcribed value | **amber** |
| 18 | Liquid design flow rate | TM p. 3 / Fig. 12: "design flow rate of about **0.19 lb/sec**" ↔ CR Table 31: **0.365** lb/s (test 3 design) and **0.400** lb/s (single-unit test) | **Factor 1.9**, unreconciled by anything printed. CR p. 130 explains the 0.400 (liquid flow raised until C* ≈ 1 for measurement accuracy) but not obviously the 0.365. Open `[?]` | **amber** |

---

## 5. What turned out different from what report 06 expected

1. **The heat-sink UA ratio is not one number — it is two populations.**
   Report 06 §2.3 quotes only *"the heat sink: the design point is recalculated
   with UA equal to 93 % of the original design prediction."* The report
   actually publishes **two** sweeps: **unit 1 at 65 / 70 / 74 %**, measured
   *with one of sixteen liquid passages blocked off to stop a leak*, and
   **unit 2 at 92 / 93 / 94 %**. Criterion **A2 must name which unit**, or it is
   being scored against a deliberately defective exchanger. Recommendation:
   score A2/A3 for the heat sink against **units 2/3 (93 %, span 92–94)** and
   keep unit 1 as a separate, declared-defect case.

2. **Table 5 is not a design prediction — it is the post-test map for units 2
   and 3.** It is bit-for-bit identical to Table 34, whose title says so
   explicitly. The title on report page 12 does not. This matters: a model
   compared against Table 5 is being compared against numbers that **already
   contain** the 86 % and 93 % factors — which is exactly why check #8 closes to
   0.06 points, and exactly why **UA and not ε is the primary quantity**.

3. **The original liquid-ΔP prediction is recoverable and is 3.0 psi.**
   It is printed nowhere, but Table 34 = 1.5× it and Table 33 = 2.0× it, and the
   ratio between the two tables is 1.333 at all seven points. Report 06's
   "AiResearch erred +100 % on the liquid side" is confirmed and now has its
   baseline.

4. **"6.6×" and "6.4×" are different sweeps, and both are right.** The Xe-He
   conditions of Table 4 span 0.38 → 2.5 lb/s = **6.58×**. The **air** test on
   which the UA ratios were measured spans 12.5 → 80 lb/min = **6.40×**.
   Criterion A3 should state which abscissa it sweeps.

5. **41.1 %, not 43 %,** of the gas ΔP is outside the recuperator core. The
   conclusion is unchanged and the arithmetic is now exact.

6. **The non-core ΔP is real, and so is axial conduction.** CR-120816 p. 55
   states that axial conduction reduces the recuperator **equivalent UA by about
   8 %**, and the heat sink by about 8 % as well; the fin-set selection on p. 19
   deliberately penalises the more compact surfaces for it; Appendix B is
   devoted to it. Removing an 8 % conduction penalty at the design point would
   raise ε by ≈**0.48 points**. **A Phy-HX prediction that omits axial
   conduction is not comparable to the "predicted UA" in the 86 % ratio.**
   Roadmap item F1.5 (axial conduction from F1, not backlog) is confirmed
   necessary by the anchor case itself.

7. **The heat-sink liquid fin is the weakest-provenance surface in the case.**
   CR-120816 p. 17: its *j* and *f* *"were estimated from test data on a
   different fin set (20 fins per in., 0.1 in. high)"*; Stanford data received
   later showed actual heat transfer coefficients **20–25 % below** the
   estimate; because the liquid-side conductance dominates, that cost only
   ≈6 % of overall UA, inside the margin, so the exchanger was not redesigned;
   and **all the 0.05-in fin data were taken with air and applied to liquid
   flow**. Any Phy-HX heat-sink result inherits this and must say so.

8. **Two incompatible property conventions live in the same appendix.**
   `PLATE-FIN 5`/`7B` use **bulk average**; `H 0415` (tubular) uses **film**.
   Report 06 §9.4-2 predicted this trap for HX-2/HX-3; it is already present
   inside the anchor case.

9. **The uncertainty budget is quantified by the source itself.** CR-120816
   p. 139: **1.1 to 0.7 effectiveness points per °F** of thermocouple error in
   the heat-sink combined-unit tests, and *"the data scatter shown in Figure 64
   can be fully accounted for by instrumentation accuracy."* Criterion A6's
   |Δε| ≤ 1.5 points is competing directly against that number — one more reason
   A6 cannot be an approving criterion.

10. **A measured, signed maldistribution statement exists in a full-size
    machine** (CR p. 139): good distribution across the flow *width* (outer-area
    averages both 148 °F) but higher low-pressure mass velocities at the *top*,
    attributed to an inlet manifold that could not be tapered to zero area at
    the top for manufacturing and structural reasons. It is a temperature map:
    **no percentage of flow non-uniformity is printed**, so it cannot by itself
    unblock A8(b).

---

## 6. Remaining `[?]`

| # | Open item | Consequence |
|---|---|---|
| 1 | **Offset length of the heat-sink liquid fin** (20 fpi, 0.05 in, 0.002 in). Not in Table 7, not in Table 3, not in TM Table III. | The liquid-side geometry of HX-1 cannot be closed to [V]. Combined with note 7 above, the heat-sink liquid side is the declared soft spot of the case. |
| 2 | **Numeric gas properties** (k, c_p, μ, Pr) for krypton and He-Xe 83.8. | Criterion A7 must be scored on **Δε** as published, not on a reproduction of the source's property values. Phy-HX supplies its own properties and the test is whether the *difference* comes out right, with the sign. |
| 3 | **Liquid design flow rate**: TM's 0.19 lb/s vs CR's 0.365–0.400 lb/s. | Must be resolved before any liquid-side Reynolds number for HX-1 can be claimed. Does not affect any ε or ΔP transcribed here. |
| 4 | **Which manifold is Table 6's "hot outlet"** — the recuperator low-pressure outlet or the heat-sink gas outlet. The text's "10 % of the heat sink core drop" does not match the tabulated 3.4 %. | The manifold sub-breakdown cannot be mapped one-to-one onto physical manifolds without a further source. The four sub-values and the 0.38 subtotal are unaffected. |
| 5 | **σ, β, D_h, A_c, A_ht for all four surfaces** — not published. | Not a defect of the transcription: it is a property of the source. Phy-HX derives them, declares the derivation, and asserts `D_h = 4σ/β` as a test. **None of them is [V] for HX-1.** |

---

## 7. Bearing on the F0 gate and on criteria A2–A7

| Criterion | Status after F0.2 |
|---|---|
| **A2** — UA at design | Anchor transcribed and verified: recuperator **86 %**; heat sink **93 % (units 2/3)** / **70 % (unit 1, one passage blocked)**. **The criterion text must name the unit.** |
| **A3** — UA over the sweep | **83 → 90 %** over the **6.40× air** sweep, monotone, single-signed. The **6.58×** Xe-He sweep of Table 4 is a different abscissa; A3 should say which. |
| **A4** — ΔP per side | Gas: 111 % (HP) / 86 % (LP) test-to-predicted at the simulated design point. Liquid: ×2 / ×1.5 / ×1.3 revisions, and **−4.4 %** in TM X-52844 (4.3 vs 4.5 psi). Baseline original prediction recovered: **3.0 psi**. |
| **A5** — ΔP by block | Table 6 transcribed exactly; the five blocks sum to the printed total with **residual 0.000**. Non-core fraction **41.1 %**. **A5 must be scored against Table 6 (design calculations) and A4 against Table 5 (post-test map)** — mixing them builds in a 5 % bias (check #15). |
| **A6** — ε as a report quantity | All 7 points transcribed for both exchangers and both unit populations, each with its basis C* and with **dε/d(ln UA)** stored. At design dε/d(ln UA) = **0.0597**, so −14 % of UA is **−0.96 points** of ε — and the source's own instrumentation budget is 0.7–1.1 points per °F. A6 stays subordinate to A2/A3. |
| **A7** — working-fluid sensitivity | **Δε = 0.035 (25 psia) and 0.050 (45 psia)**, sign stated, corroborated by an independent heat-sink statement (≈0.04 at 35 psia) and by the Concluding Remarks. Gas properties are **not** published, so A7 is a test of Phy-HX's own property chain — which is exactly what it was meant to be. |
| **Gate F0 items** | HX-1 reconstructible in CAD from the JSON: **yes for the recuperator**, **partially for the heat sink** (liquid fin offset length open). Seven operating points with the ε↔UA identity verified: **yes** — recuperator to **0.06 points**, heat sink to **0.23–0.56 points** with the residual's sign explained. |

---

*Sources: NASA CR-120816 (NTRS 19720010402) and NASA TM X-52844 (NTRS
19700022685), both works of the US Government and in the public domain,
downloaded to `validation/sources/` and hashed. Written under the Phy family
VV&UQ protocol: [V]/[S]/[M]/[?] markers, every block cross-checked against a
second printed place, and every residual reported whether it is green or not.*
