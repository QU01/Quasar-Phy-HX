# F0.1-4 — Creep-strain (1 %) and oxidation data for thin-foil recuperator alloys

**Phase**: F0.1, item 4 of the consolidated priority list (roadmap §3).
**Purpose**: supply the data that makes `g13` (`ε_creep(T_metal, σ(τ), τ_life) ≤ 1 %`) and
`g18` (`t_eff(τ_life) ≥ 0,7·t₀`) implementable, and to arm the **hard check that forbids the
rupture-based Larson-Miller of Phy-AT / Phy-CT / Phy-AC from being ported into
`structures_hx.py`** (report 05 §6.5, roadmap §1.7 and §5 / F2.2).
**Language of record**: English. **Date**: 2026-08-27.

Confidence legend (family convention): `[V]` verified against a primary source read in this
session · `[S]` secondary / reported by a source I could read but whose primary I could not
open · `[M]` model or engineering judgement of mine · `[?]` open.

---

## 0. Verdict in five lines

1. **Time-to-1 %-strain data were FOUND, for three of the four alloys asked for**, at
   producer-table quality for **HR-120** and **alloy 625 (sheet)** `[V]`, and as a
   directly-read creep-strain-vs-time curve for **347 SS foil** `[V]`. Alloy 803 and alloy 230
   were not closed.
2. The **non-conservatism of the rupture transplant is now quantified**: in the recuperator
   band (700–800 °C) the stress that gives 1 % strain is **0.43–0.87 of the rupture stress**,
   and the *time* to 1 % strain is **3–12× shorter** than the time to rupture at the same
   stress. That is the size of the silent error.
3. **`k_p` is NOT closed.** No measured parabolic constant for 347 / 625 / HR-120 **foil in
   wet exhaust at 650–800 °C** was obtained in machine-readable form; the source that has it
   is identified (Pillai–Dryepondt–Pint, ORNL) but **OSTI.gov was unreachable from this
   environment for the whole session** (`ECONNREFUSED` / timeout on every attempt).
   `t_eff(τ)` therefore ships `[M]` with a declared band.
4. A **structural finding that changes the law**: at 900 °C in lab air the chromia-forming
   foils gain mass **linearly, not parabolically** `[V]` — the `√τ` thinning law is only valid
   inside the protective regime. This is independent confirmation of `g17`
   (`T_metal ≤ 800 °C` if `scale_former == "Cr2O3"`), and the law must **refuse**, not
   extrapolate, above it.
5. The material-vs-inlet-temperature map and the 150 °F transient ΔT are **both confirmed
   verbatim against their primary sources** `[V]`.

**Recuperator life check can be built `[V]` for the creep-strain criterion and must ship
`[M]`-declared for the oxidative-thinning correction.**

---

## 1. THE HARD CHECK — what must be forbidden in the migration

This section is the deliverable that protects the recuperator. It is written as a
specification for `structures_hx.py` and for its test module.

### 1.1 The failure mode, restated from the primary source

ORNL/TM-2000/304, p. 12 (Fig. 9 and its text), read directly `[V]`:

> "Figure 9 compares a PSR air cell under normal operating conditions and with no creep (left)
> with cells experiencing excessive creep, in which the hot gas channels are closing up. The
> closed air cell causes inefficient operation of the PSR, resulting in reduced power
> production and increased fuel consumption."

and, on the coupling with oxidation (same report, p. 14):

> "This oxidation damage leads to a decrease in effective cross section and a consequent
> failure of the PSR due to creep (Figure 9)."

The component therefore fails **thermo-hydraulically, by deformation**, while the metal is
still far from rupture. A rupture criterion cannot see this failure at all.

### 1.2 What is forbidden

| # | Forbidden | Why |
|---|---|---|
| **F1** | Instantiating a life model from a material record whose only creep dataset is a **rupture** curve (LMP-of-rupture, σ_r(t), t_r(σ)). | The model would silently return a life 3–12× too long (§1.4). |
| **F2** | Deriving `σ_allow` for the recuperator core from `σ_rupture / SF`. | The safety factor hides the criterion change; a SF of 1.5 does not cover a factor of 12. |
| **F3** | Reusing `larson_miller_rupture(...)` from Phy-AT / Phy-CT / Phy-AC **under any alias** inside the `recuperator` mechanism path. | Direct port of the family's hot-part sizing; this is the observed transplant risk. |
| **F4** | Evaluating the criterion at the **mean** metal temperature. | Report 07 `[?]-c`: the limit is set at the **hot-end** metal temperature. |
| **F5** | Applying the parabolic thinning law `t_eff = t₀ − 2·k_p·√τ` **above the protective-regime ceiling** of the declared scale former (~800 °C for Cr₂O₃). | Kinetics are linear there (§5.3, Fig. 13 `[V]`); the √τ law under-predicts loss without bound. |
| **F6** | Reporting a life number without the `strain_criterion` field alongside it. | Makes the transplant undetectable downstream. |

### 1.3 The contract-level guard

The material block must carry an explicit criterion tag, and the constructor must refuse
anything else:

```python
# materials.core.creep  (contract phyhx-1)
{
  "strain_criterion": "1pct",          # REQUIRED. Only "1pct" is accepted for the
                                       # recuperator mechanism. "rupture" -> raise.
  "dataset": "sigma_1pct_table",       # or "norton", or "lmp_1pct"
  "lmp_constant_C": 20.0,              # only meaningful if dataset == "lmp_1pct"
  "lmp_time_unit": "h",                # REQUIRED if lmp_* present
  "lmp_temperature_unit": "K",         # REQUIRED if lmp_* present  <-- the family unit trap
  "product_form": "foil",              # foil | sheet | plate | bar
  "thickness_m": 1.0e-4,
  "source": "..."
}
```

`structures_hx.py` raises a **typed** exception (family invariant 3, honest failure):

```python
class MissingStrainCriterion(PhyHXContractError):
    """Material record carries only rupture data; the recuperator criterion is
    1 % accumulated creep strain at t_life (report 05 §6.5)."""
```

### 1.4 How a test detects the transplant

Four independent detectors. **All four must be in the suite**; any single one can be
defeated by a plausible refactor.

1. **Contract detector (cheap, exact).** Feed a material record with
   `strain_criterion: "rupture"` and assert `MissingStrainCriterion` is raised. Feed one with
   `lmp_constant_C` but no `lmp_temperature_unit` and assert the contract validator rejects it.
2. **Magnitude detector (the real one).** For each anchor alloy, assert that the life the
   module returns is **shorter than the rupture life at the same (T, σ)** by at least the
   measured factor, with a band:

   ```
   assert 2.0 <= t_rupture(T, sigma) / t_life_module(T, sigma) <= 20.0
   ```

   A rupture transplant makes this ratio **exactly 1.0**. This is the test that catches a
   correct-looking but wrong port.
3. **Ordering detector (unit-free, cannot be tuned away).** For every (T, t) in the anchor
   tables, assert `sigma_allow_1pct(T, t) < sigma_rupture(T, t)` **strictly**, and that the
   ratio lies in `[0.35, 0.95]`. Equality anywhere means the rupture curve is being served.
4. **Anchor-regression detector.** The ORNL Fig. 12 point (§2.1) is a frozen regression
   anchor: commercial 347 SS foil at **732 °C / 48.3 MPa** must reach 1 % strain in
   **150–250 h**, not in thousands of hours.

> **Unit trap, stated explicitly (the family's known bug).** The only Larson-Miller
> parameterisation found for these foils is `PLM = T·(C + log₁₀ t_r)` with **C = 20**,
> **T in kelvin**, **t_r in hours**, giving PLM ≈ 20 000–24 000 over the tested range
> `[V]` (Osman et al. 2020, Fig. 7 axis). The same expression with T in **°R** gives
> ≈ 36 000–43 000. A guard assertion `19_000 < PLM < 27_000` for any recuperator-band
> evaluation catches the °R/K swap immediately. Note also that **this LMP is a
> rupture LMP** and is recorded here only so that it can be recognised and refused, and
> so the ratio test (2) has a rupture reference.

---

## 2. Creep-STRAIN data found (item 1)

### 2.1 347 SS foil — the anchor `[V]`

Read directly off **Figure 12 of ORNL/TM-2000/304** (page rendered at 600 dpi and read;
the figure is an embedded raster, so the *values* below are my reading of the curves and
carry a digitisation band, while the *source and axes* are `[V]`). Original source of the
figure: Maziasz et al., "Stainless Steel Foil with Improved Creep-Resistance for Use in
Primary Surface Recuperators for Gas Turbine Engines", *Gas Turbine Materials Technology*,
ASM-International, Materials Park OH (1999), pp. 70-78.

Conditions printed on the plot: **732 °C, 48.3 MPa (1350 °F, 7 ksi)**. Y-axis is
**creep strain (%)**, X-axis **time (h)**, 0–10 000 h. This is a *creep-strain* curve —
exactly the quantity the criterion needs, not a rupture curve.

| Curve | ε = 1 % at | ε at 10 000 h | Note | Mark |
|---|---|---|---|---|
| **Reference 347 SS** (commercial foil) | **≈ 160 h** (band 150–250 h) | off-scale; **> 5 % before ≈ 900 h** | this is the incumbent PSR material | `[V]` source / `[S]` values |
| "Goal 1 Target" (program target) | ≈ 380 h | > 5 % before ≈ 1 150 h | ORNL's own stated target, not a material | `[V]`/`[S]` |
| **347 SS TMT #1** (ORNL thermo-mechanical processing) | ≈ 4 500 h | ≈ 2.9 % | 1.63 % at 6 000 h | `[V]`/`[S]` |
| **347 SS TMT #2** | ≈ 6 000 h | record **ends at 6 000 h / 1.0 %** | ~1.3–1.5 % if extrapolated | `[V]`/`[S]` |

> **Correction to report 05 §6.5.** Report 05 states "TMT #1 and #2 reach ~3 % and ~1 % at
> 10 000 h". TMT #1 at ≈2.9 % at 10 000 h is confirmed; **TMT #2's plotted record stops at
> ≈6 000 h**, where it is at 1.0 %. The pair (T, σ, ε, τ) to freeze as the regression anchor
> is therefore **(732 °C, 48.3 MPa, 1 %, ≈160 h) for commercial 347 foil** — which is the
> conservative and design-relevant one — with the TMT curves as the "what processing buys"
> comparison, not as the design basis (they are laboratory-scale, and the report says so:
> "These modified processes need to be translated into a full-scale, continuous foil
> process").

Supporting text from the same report, p. 15 `[V]`:
> "Research at the Oak Ridge National Laboratory (ORNL) has shown that 347 stainless steel
> can be modified to operate at up to 730 °C with creep resistance superior to the standard
> commercial material… creep-tested for up to 10,000 hours."

### 2.2 347 SS foil — rate law and rupture reference `[V]`

Osman, Ahmed, Tamin & Faris, *Life Prediction and Determination for Austenitic Stainless
Steel*, **Int. Research J. of Advanced Engineering and Science 5(4) 26-29 (2020)** — full
text read. Companion: Osman & Tamin, *Material Parameters for Creep Rupture of Austenitic
Stainless Steel Foils*, **J. Mater. Eng. Perform. 23:2858 (2014)**, DOI
10.1007/s11665-014-1070-0 (abstract only, `[S]`); and *Creep Deformation Characteristics of
Austenitic Stainless Steel Foils*, **Key Eng. Mater. 462-463:906**.

| Quantity | Value | Units | Mark |
|---|---|---|---|
| Material | AISI 347, rolled + annealed **foil**, 17.8Cr–11.0Ni–0.64Nb–0.03C–1.6Mn–0.6Si–0.1Mo, bal. Fe | wt.% | `[V]` |
| Foil thickness | **0.25** (PSR-relevant range quoted as 0.1–0.25) | mm | `[V]` |
| Test envelope | 650–750 °C, **54–221** | MPa | `[V]` |
| Rupture-life power law | `t_r = B·σ⁻ⁿ`, **n = 3.3** | — | `[V]` |
| Norton law on **minimum creep rate** | `ε̇_min ∝ σⁿ`, **n = 5.7** (dislocation creep) | — | `[S]` (2014 paper abstract) |
| Rupture point | **700 °C, 100 MPa → t_r = 184 h**, rupture strain **8.6 %** | h, % | `[S]` |
| Rupture-life range in the campaign | 10–2 000 | h | `[S]` |
| Apparent creep activation energy at 96 MPa | **676.4** | kJ·mol⁻¹ | `[V]` |
| Value used for Orr-Sherby-Dorn (dislocation-pipe diffusion, 0.5·Q_c) | **332** | kJ·mol⁻¹ | `[V]` |
| Orr-Sherby-Dorn parameter as plotted | `P_OSD = log₁₀(t_r) − 16283/T` | T in K, t in h | `[V]` |
| Larson-Miller (RUPTURE — recorded to be refused) | `PLM = T·(20 + log₁₀ t_r)`, **C = 20** | **T in K, t in h**; PLM ≈ 20 000–24 000 | `[V]` |
| Manson-Succop | `P_MS = log₁₀(t_r) + B·T` | — | `[V]` |

> **Internal-consistency note `[M]`.** `Q/R = 16283 K` implies `Q = 135 kJ/mol` if the OSD
> parameter is written with natural log, but `Q = 2.303·R·16283 = 312 kJ/mol` with log₁₀ —
> which matches the paper's own stated 332 kJ/mol to within its rounding. **The parameter is
> log₁₀-based.** Anyone re-implementing this must not assume `ln`. Record this as a second
> unit trap in `docs/CONVENCIONES.md`.

> **Creep-curve shape, which matters for the 1 % criterion `[V]`.** "The primary creep stage
> is brief and creep life is dominated by tertiary creep deformation." A foil therefore spends
> most of its life in an *accelerating* regime: a secondary-creep-only (`ε = ε̇_min · τ`)
> model **under-predicts** accumulated strain at long times. The L0 law in §4 must be
> calibrated on time-to-1 %, **not** on ε̇_min alone.

### 2.3 Alloy 625, sheet — producer table `[V]`

**HAYNES® 625 alloy brochure** (Haynes International, © 2020), table "Creep and Rupture
Properties — Cold-Rolled and 1925 °F (1052 °C) Mill-Annealed **Sheet**":
*Approximate Initial Stress to Produce Specified Creep in 10 / 100 / 1 000 h.*
Product form is **sheet**, i.e. thin section — directly relevant, unlike bar data.

Stresses in **MPa** (the brochure prints ksi and MPa; MPa reproduced):

| T (°C) | ε | 10 h | 100 h | 1 000 h |
|---|---|---|---|---|
| 593 | 0.5 % | 517 | 476 | 441 |
| 593 | **1 %** | **524** | **490** | **462** |
| 593 | Rupture | — | 621 | 552 |
| 649 | 0.5 % | 365 | 359 | 345 |
| 649 | **1 %** | **400** | **365** | **352** |
| 649 | Rupture | 579 | 510 | 379 |
| 704 | 0.5 % | 228 | 207 | 179 |
| 704 | **1 %** | **248** | **214** | **186** |
| 704 | Rupture | 469\* | 338 | 228 |
| 760 | 0.5 % | 127 | 90 | 67 |
| 760 | **1 %** | **138** | **100** | **79** |
| 760 | Rupture | 283 | 186 | 123 |
| 816 | 0.5 % | 67 | 39 | 22 |
| 816 | **1 %** | **78** | **48** | **29** |
| 816 | Rupture | 165 | 105 | 68 |
| 871 | 0.5 % | 36 | 18 | 8.3 |
| 871 | **1 %** | **43** | **23** | **11** |
| 871 | Rupture | 97 | 55 | 29 |
| 927 | **1 %** | 23 | 12 | — |
| 927 | Rupture | 55\* | 30 | 19 |
| 982 | **1 %** | 12 | 3.4 | — |
| 982 | Rupture | 28 | 18 | 10 |

\* brochure footnote: "Significant extrapolation".

### 2.4 HR-120 (alloy 120) — producer table, plate AND sheet `[V]`

**HAYNES® HR-120® alloy brochure** (Haynes International, © 2019), tables
"HR-120 Plate, Solution-annealed" and "HR-120 **Sheet**, Solution-annealed, **Limited Data**".
Same column definition. Stresses in **MPa**.

**Plate** (extends to 10 000 h — the only alloy here with a 10 000 h 1 %-strain column):

| T (°C) | ε | 10 h | 100 h | 1 000 h | 10 000 h |
|---|---|---|---|---|---|
| 649 | 0.5 % | — | — | 159 | — |
| 649 | **1 %** | — | — | **183** | — |
| 649 | Rupture | 469 | 372 | 241 | 159 |
| 704 | 0.5 % | — | 140 | 97 | — |
| 704 | **1 %** | — | **162** | **110** | — |
| 704 | Rupture | 310 | 221 | 150 | 103 |
| 760 | 0.5 % | 133 | 100 | 74 | 55 |
| 760 | **1 %** | **153** | **109** | **85** | **66** |
| 760 | Rupture | 207 | 148 | 105 | 76 |
| 816 | 0.5 % | 95 | 72 | 55 | 39 |
| 816 | **1 %** | **105** | **79** | **58** | **43** |
| 816 | Rupture | 150 | 105 | 76 | 54 |
| 871 | 0.5 % | 72 | 58 | 42 | 28 |
| 871 | **1 %** | **79** | **63** | **45** | **30** |
| 871 | Rupture | 97 | 74 | 53 | 34 |
| 927 | **1 %** | 59 | 46 | 30 | 19 |
| 927 | Rupture | 77 | 54 | 35 | 21 |
| 982 | **1 %** | 43 | 30 | 17 | 9 |
| 982 | Rupture | 54 | 35 | 21 | 12 |

**Sheet** ("Limited Data") — the thin-section comparison:

| T (°C) | ε | 100 h | 1 000 h |
|---|---|---|---|
| 760 | **1 %** | **101** | **72** |
| 760 | Rupture | 149 | 99 |
| 816 | **1 %** | **79** | **61** |
| 816 | Rupture | 103 | 72 |
| 871 | **1 %** | **57** | **46** |
| 871 | Rupture | 71 | 50 |
| 927 | **1 %** | **41** | **29** |
| 927 | Rupture | 48 | 30 |
| 982 | **1 %** | **23** | **17** |
| 982 | Rupture | 30 | 19 |

### 2.5 Alloy 803 / mod. 803, alloy 230, mod. 20-25Nb — NOT closed `[?]`

No 1 %-strain dataset located. Alloy 230's Haynes brochure was not opened in this session;
mod. 803 and mod. 20-25Nb are ORNL/Allegheny-Ludlum **developmental** compositions (ORNL
Table 1 lists them with "n.a." fields "due to CRADA restrictions") — public creep-strain
data for them is unlikely to exist. Alloy 230's producer table almost certainly has the same
"Approximate Initial Stress to Produce Specified Creep" structure and is a cheap follow-up.

### 2.6 The derived quantity that closes the hard check

From §2.3 and §2.4, the ratio `f₁ = σ_1%(T,t) / σ_R(T,t)`:

| Alloy / form | 649 °C | 704 °C | 760 °C | 816 °C | 871 °C | Mark |
|---|---|---|---|---|---|---|
| HR-120 plate, 1 000 h | 0.76 | 0.73 | 0.81 | 0.76 | 0.85 | `[V]` |
| HR-120 plate, 10 000 h | — | — | 0.87 | 0.80 | 0.88 | `[V]` |
| HR-120 sheet, 1 000 h | — | — | 0.73 | 0.85 | 0.92 | `[V]` |
| **625 sheet, 100 h** | 0.72 | 0.63 | **0.54** | **0.46** | 0.42 | `[V]` |
| **625 sheet, 1 000 h** | 0.93 | 0.82 | **0.64** | **0.43** | 0.38 | `[V]` |

And the **time** factor, obtained by finding the rupture time at the stress that gives 1 %
strain at 1 000 h (log-log interpolation of the rupture columns) `[M]` on top of `[V]` data:

| Case | σ at ε=1 %/1 000 h | t_rupture at that σ | **Over-prediction factor** |
|---|---|---|---|
| 625 sheet, 760 °C | 79 MPa | ≈ 11 800 h | **≈ 12×** |
| 625 sheet, 704 °C | 186 MPa | ≈ 3 300 h | **≈ 3.3×** |
| HR-120 plate, 760 °C | 85 MPa | ≈ 4 500 h | **≈ 4.5×** |
| HR-120 plate, 871 °C | 45 MPa | ≈ 2 300 h | **≈ 2.3×** |
| 347 foil, 732 °C (Fig. 12) | 48.3 MPa | ≥ 1 000 h (ε=5 % at ≈900 h; ε_rupture=8.6 %) | **≳ 6×** |

> **This is the number that justifies the whole check.** A rupture-based Larson-Miller port
> would tell the optimiser that a 45 000 h service life is met when the air cells have
> already closed. Report 05 called the error "a large factor"; it is **3× to 12× in time**
> across the recuperator's own temperature band, worst exactly where the advanced alloys are
> supposed to buy headroom (760–820 °C).

---

## 3. The thin-section penalty (item 2)

### 3.1 Qualitative, primary, verbatim `[V]`

DOE Microturbine Materials Program FY-1999 Annual Report (ORNL), *Creep Behavior of Advanced
Alloys for Microturbine Recuperators*, Maziasz & Swindeman:

> "there is little or no information on these alloys fabricated into the 0.003 - 0.004-in-thick
> foils used for PSRs. **Foils with very fine grain sizes tend to have less creep resistance
> relative to coarse-grained products of the same alloy**, unless the alloy composition and/or
> processing are adjusted."

> "Of particular concern in this study is **how fabrication into fine-grained,
> 0.003-0.004-in-thick foil affects these native, microstructural, strengthening mechanisms
> especially during lower-stress, long-term creep.**"

ORNL/TM-2000/304, p. 14 `[V]` (the Cr-reservoir statement):
> "However at higher temperatures, this protective layer grows at a faster rate, which can
> lead to oxide spallation and Cr depletion. This oxidation damage leads to a decrease in
> effective cross section and a consequent failure of the PSR due to creep."
and p. 16:
> "This is due to the **limited reservoir of Cr in those stainless steel foils** and the fast
> Cr consumption (oxidation) at 900 °C."

Osman & Tamin (2014) `[S]`:
> "Thin foil 347SS specimens were found to have **higher creep rates and higher rupture
> ductility** than their bulk specimen counterparts." (foil compared against bulk at 98 and
> 162 MPa)

### 3.2 Quantitative — what could actually be measured

The literature statement is unambiguous in sign but I could not retrieve a published
"foil is N× faster than bar" number. What **is** available is a same-producer,
same-alloy, same-test-definition sheet-vs-plate comparison, which brackets the effect from
below (sheet is thicker than foil, so this is a **lower bound** on the penalty):

**HR-120, σ for 1 % creep — sheet / plate ratio** `[V]` (derived from §2.4):

| T (°C) | 100 h | 1 000 h |
|---|---|---|
| 760 | 101/109 = **0.93** | 72/85 = **0.85** |
| 816 | 79/79 = 1.00 | 61/58 = 1.05 |
| 871 | 57/63 = **0.90** | 46/45 = 1.02 |
| 927 | 41/46 = **0.89** | 29/30 = 0.97 |
| 982 | 23/30 = **0.77** | 17/17 = 1.00 |

Mean 0.94, range 0.77–1.05. So **sheet-vs-plate costs 0–23 % of 1 %-creep strength and is
not monotone** — the thin-section penalty is *not* visible at sheet gauge for HR-120.

The penalty that matters appears at **foil** gauge, and the only direct evidence of its
magnitude is the ORNL Fig. 12 contrast: commercial 347 **foil** reaches 1 % in ≈160 h at
732 °C / 48.3 MPa, whereas the same steel in the same figure, merely **re-processed** to
coarsen and stabilise the grain structure, reaches 1 % in ≈4 500–6 000 h `[V]/[S]`. That is
a **≈30× spread from microstructure alone at fixed composition and fixed thickness** — which
is the real message: *for foil, the processing/grain state dominates the alloy label.*

### 3.3 The "N grains through thickness" rule of thumb — `[?]`

**Not found.** No published rule of the form "≥ N grains through the thickness" was located in
this session for recuperator foils. The classical reference for the underlying effect is
ASTM STP "Effects of Specimen Thickness and Grain Size on the Mechanical Properties of Types
304 and 316 Austenitic Stainless Steel" (paywalled, not read). Two practical consequences:

- **Do not invent the rule.** `structures_hx.py` must not carry a hard-coded grain-count
  constraint that has no source.
- **Do carry the observable instead**: a `materials.core.creep.product_form` /
  `thickness_m` pair and a **declared derating factor** with `source: "declared"`.
  Recommended `[M]`: `f_foil = 0.70` applied to σ_1% when
  `product_form == "foil"` and the dataset came from sheet/plate/bar, with the value
  reported in the HTML report as a named, visible assumption. 0.70 is chosen as
  ≈ the low end (0.77) of the measured sheet/plate ratio, rounded down — it is an
  admittedly weak extrapolation and is labelled as such.

---

## 4. The implementable law

Units are declared in the block; every symbol carries one.

```python
# ---------------------------------------------------------------------------
# Phy-HX creep-strain life check.  UNITS ARE PART OF THE CONTRACT.
#   T      : K            metal temperature, HOT-END (never the mean)  [F4]
#   sigma  : Pa           membrane stress in the foil
#   tau    : s            elapsed service time
#   t0     : m            as-built load-bearing wall thickness
#   k_p    : m^2/s        parabolic THINNING constant (metal loss, per face),
#                         NOT a mass-gain constant.  See §5 for conversion.
#   eps    : dimensionless (1.0 == 100 %); the limit is 0.01
# ---------------------------------------------------------------------------

EPS_LIMIT = 0.01                       # 1 % accumulated creep strain  (g13)
T_SCALE_CEILING = {"Cr2O3": 1073.15,   # 800 C   (ORNL/TM-2000/304 p.16) [V]
                   "Al2O3": 1473.15}   # 1200 C  [S], out of v0.1 scope

# --- 1. allowable stress for 1 % strain -----------------------------------
# PRIMARY PATH [V]: bilinear interpolation in (log10 T? no -- linear in T,
# log10 t) of the producer / ORNL tables of sigma_1pct(T, t).
#   sigma_1pct_table[alloy][product_form] -> grid over (T_K, t_h)
# Interpolation is linear in T and linear in log10(t).  Extrapolation in t
# beyond the tabulated span is CLAMPED and tagged source="extrapolated".

def sigma_1pct(alloy, T, t_h, product_form):          # -> Pa
    ...
# FALLBACK PATH [M], used only when a 1 % table is absent but a rupture
# curve exists.  It is DELIBERATELY not silent:
#     sigma_1pct = f1(T) * sigma_rupture(T, t)
# with f1 from the measured ratios of section 2.6:
#     f1(T) = 0.80                       for T <= 950 K   (677 C)
#     f1(T) = 0.80 - 0.0035*(T - 950)    for 950 < T < 1075 K   -> 0.36 at 1075 K
#     f1(T) = 0.40                       for T >= 1075 K
# clamped to [0.35, 0.90].  Emits degradation tag source="ratio_from_rupture"
# and NEVER satisfies the F1 contract guard on its own: the material record
# must still declare strain_criterion, and the ratio path must be explicitly
# enabled by `allow_ratio_fallback=True` at the call site.

# --- 2. oxidative thinning, two faces -------------------------------------
def t_eff(t0, k_p, tau, T, scale_former):             # -> m
    if T > T_SCALE_CEILING[scale_former]:
        raise ProtectiveRegimeExceeded(                # [F5]
            "parabolic thinning is invalid above the breakaway ceiling; "
            "kinetics are LINEAR there (ORNL/TM-2000/304 Fig. 13)")
    return t0 - 2.0 * math.sqrt(k_p * tau)             # 2 faces

# NOTE ON FORM.  Report 05 writes  t_eff = t0 - 2*k_p*sqrt(tau).  That is
# dimensionally consistent only if k_p has units m/s^0.5.  The physical
# parabolic constant has units m^2/s, and the loss per face is sqrt(k_p*tau).
# THE FORM IMPLEMENTED HERE IS  t_eff = t0 - 2*sqrt(k_p*tau)  with k_p in
# m^2/s.  This must be corrected in report 05 §6.5 and in CONVENCIONES.md.

# --- 3. positive feedback: thinner -> higher stress -> faster creep --------
def accumulated_strain(alloy, T, sigma0, t0, k_p, tau_life,
                       scale_former, product_form, n_steps=64):
    """Integrate creep strain with the section shrinking under it.
    Returns (eps, t_eff_final, limiting_mechanism)."""
    eps, tau = 0.0, 0.0
    dtau = tau_life / n_steps
    for _ in range(n_steps):
        te   = t_eff(t0, k_p, tau + 0.5*dtau, T, scale_former)
        if te <= 0.30 * t0:                            # g18 hard floor
            raise SectionConsumed(...)
        sig  = sigma0 * t0 / te
        # time-fraction (Robinson) rule on the 1 %-strain curve:
        #   d(eps)/EPS_LIMIT = dtau / t_1pct(T, sig)
        eps += EPS_LIMIT * dtau / t_1pct(alloy, T, sig, product_form)
        tau += dtau
    return eps, te

# t_1pct(alloy, T, sigma) is the inverse of sigma_1pct(alloy, T, t):
# solved by monotone bisection on log10(t) over the tabulated span.

# --- 4. the g constraints -------------------------------------------------
# g13 :  accumulated_strain(..., tau_life)[0]  <=  EPS_LIMIT
# g18 :  t_eff(t0, k_p, tau_life, ...)         >=  0.70 * t0
# g16 :  T_gas_in   <= T_max(material_family)      (section 6)
# g17 :  T_metal    <= T_SCALE_CEILING[scale_former]
```

### 4.1 Proposed unit tests

| Test | Assertion | Catches |
|---|---|---|
| `test_lmp_units_kelvin` | `PLM(973.15 K, 100 h, C=20) == pytest.approx(973.15*22.0)` and `19_000 < PLM < 27_000` for every recuperator-band point | °R/K swap (family bug) |
| `test_rupture_only_record_rejected` | `MissingStrainCriterion` raised for `strain_criterion: "rupture"` | **F1** |
| `test_lmp_without_units_rejected` | contract validator rejects `lmp_constant_C` without `lmp_temperature_unit` | contract |
| `test_sigma_1pct_strictly_below_rupture` | for all tabulated (alloy, T, t): `0.35 <= σ_1%/σ_R <= 0.95` | **F3** — a rupture curve served as 1 % gives 1.00 |
| `test_life_shorter_than_rupture_life` | `2.0 <= t_R(T,σ)/t_life(T,σ) <= 20.0` at the five §2.6 cases | the *correct-looking* transplant |
| `test_ornl_fig12_anchor` | 347 foil, 732 °C, 48.3 MPa → `150 h <= t_1pct <= 250 h` | frozen regression anchor |
| `test_haynes_hr120_roundtrip` | `sigma_1pct("HR120", 1033.15, 1000, "plate") == 85e6 ± 1 %` (table point) | interpolator |
| `test_haynes_625_sheet_roundtrip` | `sigma_1pct("625", 1033.15, 1000, "sheet") == 79e6 ± 1 %` | interpolator |
| `test_t_eff_monotone_and_dimensional` | `t_eff` strictly decreasing in τ; `t_eff(t0,k_p,0)==t0`; passing `k_p` in mg²cm⁻⁴h⁻¹ without conversion raises | the §4 dimensional bug |
| `test_breakaway_ceiling_refused` | `t_eff(..., T=1173.15, "Cr2O3")` raises `ProtectiveRegimeExceeded` | **F5** |
| `test_feedback_increases_strain` | `accumulated_strain(k_p>0) > accumulated_strain(k_p=0)` by ≥ the declared band | positive feedback present |
| `test_hot_end_not_mean` | life computed with `T_hot` differs from `T_mean` version and the API has no way to pass a mean | **F4** |
| `test_foil_derate_declared` | when `product_form=="foil"` and dataset form is sheet, result carries `source="foil_derate_declared"` and `f_foil` is in the report payload | §3.3 |

---

## 5. Oxidation (item 3) — `k_p`

### 5.1 Units, and the conversion that has to be tested

Three incompatible conventions circulate; all three were met in this session.

| Convention | Symbol | Typical units | Measures |
|---|---|---|---|
| Wagner mass-gain | `k_p^(m)` | **g²·cm⁻⁴·s⁻¹** (also mg²·cm⁻⁴·h⁻¹) | `(Δm/A)² = k_p^(m)·t` |
| Scale-thickness | `k_p^(x)` | **µm²·h⁻¹** (also cm²·s⁻¹) | `x_ox² = k_p^(x)·t` |
| **Metal-loss** (what Phy-HX needs) | `k_p` | **m²·s⁻¹** | `Δt_metal_per_face = √(k_p·τ)` |

Conversion mass-gain → metal loss, for a **Cr₂O₃** scale that stays adherent `[M]`:

```
metal consumed per unit area  =  (Δm/A) · (2·M_Cr)/(3·M_O)  =  (Δm/A) · 104.0/48.0
                             =  2.167 · (Δm/A)
metal thickness lost per face =  2.167 · (Δm/A) / rho_metal
   with rho ~ 7.9 g/cm^3 :        1 mg/cm^2 of mass gain  ==  2.74 um of metal
so   k_p [m^2/s]  =  ( 2.167 / rho )^2 · k_p^(m)      (SI throughout)
```

`1 g²·cm⁻⁴·s⁻¹ = 3.6e9 mg²·cm⁻⁴·h⁻¹`, and `1 mg²·cm⁻⁴·h⁻¹ = 2.78e-10 g²·cm⁻⁴·s⁻¹`.
**Both conversions must be unit-tested**; they are the same class of trap as the °R/K one.

### 5.2 Values found

| Alloy / material | Environment | T (°C) | Value | Units | Source | Mark |
|---|---|---|---|---|---|---|
| **Alloy 347** | air, 50 000 h exposure | not stated in the snippet | `k_p^(m) = 2.2e-16` | g²cm⁻⁴s⁻¹ | Pint et al., ORNL review (OSTI 1798625), reported in a search abstract; **primary not opened** | `[S]` |
| Reference 12Cr steel | **dry air**, parabolic >400 h | 900 | `k_p^(m) = 8.76e-13` | g²cm⁻⁴s⁻¹ | Henry et al., via NPL Report MATC(A)90 (read) | `[V]` (secondary) |
| Same steel | **water vapour**, parabolic *before* breakaway at 8 h | 900 | `k_p^(m) = 2.42e-12` | g²cm⁻⁴s⁻¹ | ibid. | `[V]` (secondary) |
| — | — | — | **wet/dry k_p ratio = 2.76** (→ 1.66× in rate), and **breakaway at 8 h vs >400 h parabolic** | — | derived from the two rows above | `[M]` |
| TP347H | steam | 650 | `Δm = 0.00796·t^0.5` → `k_p^(m) = 6.34e-5` | mg²cm⁻⁴h⁻¹ | Materials 2019, PMC6416569 (read) | `[V]` |
| TP347**HFG** (fine grain) | steam | 650 | `Δm = 0.00526·t^0.5` → `k_p^(m) = 2.77e-5` | mg²cm⁻⁴h⁻¹ | ibid. | `[V]` |
| TP347HFG | steam | 700 | `Δm = 0.00537·t^0.5` → `k_p^(m) = 2.88e-5` | mg²cm⁻⁴h⁻¹ | ibid. | `[V]` |
| TP347HFG | steam | 800 | `Δm = 0.00595·t^0.5` → `k_p^(m) = 3.54e-5` | mg²cm⁻⁴h⁻¹ | ibid. | `[V]` |
| TP347H | steam | 700, 800 | **breakaway — non-parabolic, no constant reported** | — | ibid. | `[V]` |
| 20/25/Nb, 4 mil foil | lab air, 500-h cycles | 900 | 1.05 / 1.58 / 2.19 mg·cm⁻² at 500 / 1000 / 1500 h → **≈ LINEAR**, >3.0 by ≈1 900 h | mg·cm⁻² | ORNL/TM-2000/304 Fig. 13 (read at 450 dpi) | `[V]` |
| 253MA, 4 mil foil | lab air, 500-h cycles | 900 | 0.52/0.85/1.16/1.46/1.75/2.00/2.52/2.95 mg·cm⁻² at 500…4000 h → **≈ LINEAR**, ≈6.1e-4 mg·cm⁻²·h⁻¹ | — | ibid. | `[V]` |
| FeCrAl+Mm, 2 mil foil (Al₂O₃) | lab air | 900 | ≈ **0.49 mg·cm⁻² at 12 000 h** — plateau | — | ibid. | `[V]` |
| Fe-16Al-5Cr+Y, 2 mil (Al₂O₃) | lab air | 900 | ≈ 0.67 mg·cm⁻² at 12 000 h | — | ibid. | `[V]` |
| FeCrAl+Y₂O₃, 2 mil (Al₂O₃) | lab air | 900 | ≈ 0.88 mg·cm⁻² at 12 000 h (step at ≈7 000 h) | — | ibid. | `[V]` |
| generic | environment effect | 600–1100 | environment moves `k_p` by **up to one order of magnitude**, ordering **steam/water > lab air > CO₂** | — | *npj Mater. Degrad.* 5 (2021) 41 (read) | `[V]` |
| austenitics, steam vs dry | crossover | 600 / 700 / 800 | `k_p,dry > k_p,steam` at 600 °C; `≈` at 700 °C; **`k_p,dry < k_p,steam` at 800 °C** | — | NPL MATC(A)90 (read) | `[V]` |
| Arrhenius `Q` for chromia growth | — | — | **250–300** | kJ·mol⁻¹ | *npj Mater. Degrad.* 5 (2021) 41 | `[V]` |
| Arrhenius `Q` for alumina growth | — | — | 300–400 | kJ·mol⁻¹ | ibid. | `[V]` |

### 5.3 The structural finding: the √τ law has a ceiling `[V]`

ORNL Fig. 13 read directly: at **900 °C the two chromia-forming foils gain mass essentially
linearly in time**, not as `√t`. Forcing a parabolic fit on the 253MA points gives
`k_p^(m) = 7.2e-4 mg²cm⁻⁴h⁻¹` at 1 000 h but `2.18e-3` at 4 000 h — a **factor-3 drift**,
which is the arithmetic signature of a non-parabolic process. The mechanism is stated in the
report text: Cr-reservoir exhaustion in a thin foil, then spallation.

Consequences for `t_eff(τ)`:

- The law is **valid only in the protective regime** and must raise above the ceiling
  (`Cr₂O₃` → 800 °C `[V]`), not extrapolate. This makes `g17` a *modelling* constraint,
  not just a materials annotation.
- Consumption check with the read numbers `[M]`: 253MA at 900 °C reaches
  2.95 mg·cm⁻² in 4 000 h → **≈ 8.1 µm of metal per face** → for a 100 µm foil,
  **≈ 16 % of the section gone in 4 000 h**. That is the arithmetic behind the report's
  "excessive weight gained in <4 000 hours", and it shows `g18` (`t_eff ≥ 0.7·t₀`) is a
  *binding* constraint at that temperature, not decoration.
- Under **cyclic** exposure with spallation, "total mass gain" **under-reports** metal loss.
  Any `k_p` taken from a mass-gain curve is therefore a **lower bound** on thinning.
  Declare it.

### 5.4 Status of item 3 — honest statement

**`k_p` for 347 / 625 / HR-120 foil in wet exhaust at 650–800 °C is NOT closed.** The
correct primary sources were identified but could not be opened:

- Pillai, Dryepondt & Pint, *Effect of Water Vapor on Lifetime of 625 and 120 Foils During
  Oxidation Between 650 and 800 °C*, **High Temp. Corros. Mater.** (2021), DOI
  10.1007/s11085-021-10069-0 — foils of **alloy 625 and alloy 120**, dry air **and flowing
  air + 10 % H₂O**, to **10 000 h (625)** and **30 000 h (120)**; lifetime criterion is the
  time `t₁₀` to a critical **10 wt.% Cr** at the oxide/alloy interface `[S]`.
- Pillai, Dryepondt & Pint, *Oxidation Lifetime Modeling of 625 and 120 Foils After
  Long-term Exposure in Flowing Air + 10 % H₂O at 700 and 800 °C*, DOI
  10.1007/s11085-022-10124-4 (2022) — **time-dependent** oxidation and volatilisation rate
  constants, explicitly aimed at "a more appropriate lifetime criterion for microturbine
  recuperator foils" `[S]`.
- Pint et al., ORNL review, OSTI 1798625.

**Blocker**: `www.osti.gov` was unreachable from this environment for the entire session
(`ECONNREFUSED 192.107.175.222:443` via WebFetch and connection timeout via curl, retried
four times over ~20 min). `nickelinstitute.org`, `link.springer.com`, `researchgate.net`
and `academia.edu` returned 403. **This is a network condition, not a negative finding** —
these three papers are open-access accepted manuscripts on OSTI and should be retried in the
next session before declaring the gap permanent.

**Interim recommendation `[M]`.** Ship `t_eff(τ)` with:
`k_p` derived from the TP347HFG **steam** fit at 700 °C (`k_p^(m) = 2.88e-5 mg²cm⁻⁴h⁻¹`
→ `k_p ≈ 6.0e-19 m²·s⁻¹` metal-loss, via §5.1), tagged
`source: "steam_tube_data_not_foil"`, with a **declared band of ×/÷ 3** (the one-order-of-
magnitude environment spread of the npj review, halved because the datum is already wet),
and the `g18` floor doing the real protecting. Report it in the HTML output as a named
assumption on the same line as the life number, per invariant 6.

> Note the second-order finding worth carrying: TP347**HFG** (fine grain) oxidises
> **1.7–2.3× slower** than TP347H in steam at 650 °C and stays parabolic at 700 and 800 °C
> where TP347H goes to breakaway `[V]`. Fine grain is **bad for creep** (§3.1) and **good for
> oxidation**. The recuperator foil sits on both horns; the model must not assume the two
> effects point the same way.

---

## 6. Material vs gas-inlet-temperature map (item 4) — CONFIRMED `[V]`

Confirmed **verbatim** against the primary source, ORNL/TM-2000/304 p. 13 (full text read):

> "Figure 11 essentially defines the recuperator materials requirements based on the hot-gas
> inlet temperatures: **400 series ferritic alloys up to 600 °C; 300 series austenitic alloys
> up to 700 °C (considered the limit for stainless steel); 800 to 850 °C, the limit for
> advanced austenitic alloys and nickel-based superalloys; and 900 °C, the limit for
> cobalt-based superalloys.** Both figures show that when the inlet temperature is above
> 900 °C, ceramics or oxide dispersion strengthened (ODS) alloys will most likely be needed.
> These temperature limits are based on the materials properties that determine recuperator
> failure, such as corrosion, oxidation, creep, and strength."

| T_gas_in | Admissible family | Mark |
|---|---|---|
| ≤ 600 °C | 400-series ferritics | `[V]` |
| ≤ 700 °C | 300-series austenitics — *"considered the limit for stainless steel"* | `[V]` |
| 800–850 °C | advanced austenitics and Ni-base superalloys | `[V]` |
| ≤ 900 °C | Co-base superalloys | `[V]` |
| > 900 °C | ceramics or **ODS** | `[V]` |

**The oxide axis**, same report p. 16 `[V]`:

> "This study, as well as others, indicates that alloys that are protected by Cr₂O₃ formation
> can be used to **~800 °C**; beyond that, only alloys protected by Al₂O₃ formation will
> survive."

and the measurement behind it (p. 16, and Fig. 13 read in §5.2) `[V]`:

> "The Cr₂O₃-forming foils show excessive weight gained in **<4,000 hours** whereas the
> thinner (2 mil) Al₂O₃-forming foils show minimal weight gained after **12,000 hours**. This
> is due to the limited reservoir of Cr in those stainless steel foils and the fast Cr
> consumption (oxidation) at 900 °C."

Cr₂O₃ formers named: **SS 347, SS 310, 20/25/Nb, 253MA, Haynes 230**.
Al₂O₃ formers named: **Haynes 214, ODS FeCrAl (PM2000, Inco MA956 HT)**. `[V]`

**Citations.**
- Primary: O. O. Omatete, P. J. Maziasz, B. A. Pint, D. P. Stinton, *Assessment of
  Recuperator Materials for Microturbines*, **ORNL/TM-2000/304**, Oak Ridge National
  Laboratory, December 2000, prepared for U.S. DOE, Contract DE-AC05-00OR22725.
  Full text: `https://info.ornl.gov/sites/publications/Files/Pub57521.pdf` (reachable; OSTI
  is not). Fig. 11 and Fig. 13 on pp. 13 and 16.
- Underlying source of Fig. 10/11 (the McDonald reference report 05 cites): **C. F. McDonald,
  "Heat Recovery Exchanger Technology for Very Small Gas Turbines", *International Journal
  of Turbo and Jet Engines* 13, 239-261, London (1996)** — cited verbatim in the ORNL figure
  captions `[V]`; the McDonald paper itself was **not opened** in this session, so the map is
  `[V]` *as transmitted by ORNL*, which is the form report 05 already used.
- Fig. 9 (closed air cells) source: **Maziasz et al., ASM-International (1999), pp. 70-78**
  (see §2.1).
- Fig. 8 (PSR design/operation) source: **M. E. Ward, "Primary Surface Recuperator Durability
  and Applications", Turbomachinery Technology Seminar, TTS006/395, Solar Turbines Inc.,
  San Diego CA (1995)** `[V]` as cited.

**Alloy compositions** (ORNL Table 1, wt.%) were re-read and **match report 05 §6.5 exactly**
for 347, Alloy 120, Alloy 625, Alloy 230, Alloy 214 and Thermie; the report additionally
lists **Mod. 20-25Nb (Fe 53 / Cr 20 / Ni 25 / Mo 1.5 / Nb 0.3, developmental)** and
**Mod. 803 (Fe 40 / Cr 25 / Ni 35, C 0.05, developmental)** `[V]`.

**Anchor for `g16`.** Same report, p. 14: *"The current recuperators can be used where the
gas inlet temperature is less than 650 °C"*, and FY-1999 program report: PSRs "made from Type
347 stainless steel foil and are **limited to temperatures of 660 °C and below**" `[V]`.
Report 05 §7's "347 SS ≤650 °C, with ORNL processing to 730 °C" is confirmed on both ends.

---

## 7. Thermal-fatigue input (item 5) — CONFIRMED `[V]`

### 7.1 The 150 °F number — source located and confirmed

Report 05 §6.3 cites ΔT ≈ 150 °F between adjacent plates near the header. **Primary source
found**: **US Patent 5,368,095, "Gas turbine recuperator support"**, filed by Avco
Corporation, assigned to AlliedSignal Inc. (1994), later Honeywell International.
Verbatim `[V]`:

> "temperature differences between adjacent plates in the neighborhood of the rear header 30
> can become as great as **150 °F** at the inner diameter of the core"

> "disks at the inner diameter that are forced flat against the rear header 30 experience
> very large compressive stresses which may **exceed the yield stress of the metal by a
> factor of between approximately 3:1 and 4:1**"

> "A cyclic operation between compression and tension causes **low cycle fatigue and
> eventually tearing of the disks nearest the rear header 30**"

> "Initially, this can cause leakage of air and can become sufficiently serious as to
> eventually require replacement of the assembly"

**150 °F = 83.3 K** — report 05's ≈83 K is confirmed.

### 7.2 Cycle counts — a hard number, better than expected

The same patent reports the failure and the fix in **hours**, on an annular plate-type core
of **275 pairs of annular disks** `[V]`:

| Quantity | Value | Mark |
|---|---|---|
| Production core: time to tearing of the blind A-plate | **≤ 100 h** | `[V]` |
| Improved (supported) core: no substantial crack or leakage at the inner diameter | **≥ 400 h** | `[V]` |

This is the only published cycle/life datum located for the transient failure. It is in
hours of engine test, **not in counted start-up cycles** — so the conversion to
`n_cycles_design` requires an assumed cycles-per-hour and must be declared. `[?]` remains
open on published **start-up cycle counts** for microturbine recuperators.

### 7.3 The compliance argument — confirmed verbatim

ORNL/TM-2000/304, p. 9 `[V]`, both halves of the argument in one paragraph:

> "The folded foils are free to move and absorb strain and accommodate the large thermal
> gradients associated with rapid startup or shut down. **The plate and fin design is much
> more constrained … due to continuous brazed joints between plates forming a more rigid
> structure for the air and exhaust gas air fins. The brazing makes manufacture more labor
> intensive and creates fatigue concerns due to thermal strains and stresses during transient
> operation.**"

and, on the PSR side, p. 10:

> "Each air cell is pressure-checked and then welded into the recuperator core assembly;
> **there are no internal welds or joints within the air cells**… The PSR is resistant to
> cyclic thermal fatigue because its flexibility accommodates thermal and mechanical strains
> as individual foils move relative to each other. In addition, **each cell within the
> recuperator moves freely, also accommodating thermal strains and serving as an inherent
> damper** of displacements from vibration sources."

and the failure taxonomy that justifies making `compliance_strategy` a **contract parameter**
rather than documentation, p. 9 `[V]`:

> "**Failures are due to restricted air paths (creep or tensile strain), or fatigue and/or
> oxidation/corrosion driven cracking that leaks air into the exhaust** and reduces power and
> efficiency."

Note the ordering: *restricted air paths* is listed **first**. The primary source ranks the
deformation failure ahead of the cracking failure — which is precisely why the rupture
criterion is the wrong one.

### 7.4 Life targets — confirmed `[V]`

DOE Advanced Microturbine Program goals, ORNL/TM-2000/304 p. 2, verbatim:

> "Durable — Designed for **11,00[0] hours of operation between major overhauls** and a
> **service life of at least 45,000 hours**"

(the "11,00" is a typo in the source; the program value is 11 000 h). Report 05's numbers are
confirmed. Also confirmed from the same page: efficiency ≥40 %, NOx <7 ppm, cost <$500/kW.

---

## 8. Summary table — every number found

| # | Alloy / material | Form | T | σ | Quantity | Value | Mark | Source |
|---|---|---|---|---|---|---|---|---|
| 1 | 347 SS, commercial | foil | 732 °C | 48.3 MPa | **t to 1 % strain** | **≈160 h** (150–250) | `[V]`/`[S]` | ORNL/TM-2000/304 Fig. 12 |
| 2 | 347 SS, commercial | foil | 732 °C | 48.3 MPa | t to 5 % strain | ≈900 h | `[V]`/`[S]` | ibid. |
| 3 | 347 SS TMT #1 | foil | 732 °C | 48.3 MPa | t to 1 % / ε at 10 kh | ≈4 500 h / 2.9 % | `[V]`/`[S]` | ibid. |
| 4 | 347 SS TMT #2 | foil | 732 °C | 48.3 MPa | t to 1 % | ≈6 000 h (record ends) | `[V]`/`[S]` | ibid. |
| 5 | AISI 347 | foil 0.25 mm | 650–750 °C | 54–221 MPa | rupture power law `t_r=Bσ⁻ⁿ` | n = 3.3 | `[V]` | Osman 2020 |
| 6 | AISI 347 | foil | — | — | Norton `ε̇∝σⁿ` | n = 5.7 | `[S]` | Osman & Tamin 2014 |
| 7 | AISI 347 | foil | 700 °C | 100 MPa | t_rupture / ε_rupture | 184 h / 8.6 % | `[S]` | ibid. |
| 8 | AISI 347 | foil | — | 96 MPa | apparent Q_c | 676.4 kJ/mol (332 used) | `[V]` | Osman 2020 |
| 9 | AISI 347 | foil | — | — | **LMP of RUPTURE** | C = 20, **T in K**, t in h | `[V]` | ibid. (to be refused) |
| 10 | Alloy 625 | **sheet** | 593–982 °C | — | **σ for 1 % creep**, 10/100/1000 h | full table §2.3 | `[V]` | HAYNES 625 brochure |
| 11 | Alloy 625 | sheet | 760 °C | — | σ_1%/σ_R at 1 000 h | **0.64** | `[V]` | derived |
| 12 | Alloy 625 | sheet | 816 °C | — | σ_1%/σ_R at 1 000 h | **0.43** | `[V]` | derived |
| 13 | HR-120 | **plate** | 649–982 °C | — | **σ for 1 % creep**, to 10 000 h | full table §2.4 | `[V]` | HAYNES HR-120 brochure |
| 14 | HR-120 | **sheet** | 760–982 °C | — | σ for 1 % creep, 100/1000 h | full table §2.4 | `[V]` | ibid. |
| 15 | HR-120 | sheet/plate | 760–982 °C | — | thin-section ratio | 0.77–1.05, mean 0.94 | `[V]` | derived |
| 16 | 625 sheet | — | 760 °C | 79 MPa | **rupture-vs-1 % time factor** | **≈12×** | `[M]` on `[V]` | derived §2.6 |
| 17 | HR-120 plate | — | 760 °C | 85 MPa | rupture-vs-1 % time factor | ≈4.5× | `[M]` on `[V]` | derived §2.6 |
| 18 | TP347H | tube | 650 °C | — | steam `k_p^(m)` | 6.34e-5 mg²cm⁻⁴h⁻¹ | `[V]` | Materials 2019 |
| 19 | TP347HFG | tube | 650/700/800 °C | — | steam `k_p^(m)` | 2.77/2.88/3.54 e-5 mg²cm⁻⁴h⁻¹ | `[V]` | ibid. |
| 20 | 12Cr ref. steel | — | 900 °C | — | `k_p^(m)` dry / wet | 8.76e-13 / 2.42e-12 g²cm⁻⁴s⁻¹ | `[V]` | NPL MATC(A)90 |
| 21 | — | — | 900 °C | — | wet/dry `k_p` factor; breakaway | **2.76×**; 8 h vs >400 h | `[M]` | derived |
| 22 | 20/25/Nb | 4 mil foil | 900 °C | — | mass gain, lab air, 500-h cycles | >3 mg/cm² by ≈1 900 h, **linear** | `[V]` | ORNL Fig. 13 |
| 23 | 253MA | 4 mil foil | 900 °C | — | mass gain | 2.95 mg/cm² at 4 000 h, **linear** | `[V]` | ibid. |
| 24 | FeCrAl+Mm | 2 mil foil | 900 °C | — | mass gain | 0.49 mg/cm² at 12 000 h | `[V]` | ibid. |
| 25 | 253MA | 4 mil foil | 900 °C | — | derived metal loss | ≈8.1 µm/face in 4 000 h (16 % of 100 µm foil) | `[M]` | derived §5.3 |
| 26 | Cr₂O₃ formers | — | — | — | protective ceiling | **~800 °C** | `[V]` | ORNL p.16 |
| 27 | any | — | — | — | environment spread on `k_p` | up to **1 order of magnitude**, steam>air>CO₂ | `[V]` | npj Mater. Degrad. 5:41 |
| 28 | chromia / alumina | — | — | — | growth activation energy | 250–300 / 300–400 kJ/mol | `[V]` | ibid. |
| 29 | recuperator core | plate-type | transient | — | **ΔT adjacent plates at ID** | **150 °F = 83.3 K** | `[V]` | US 5,368,095 |
| 30 | recuperator core | plate-type | transient | — | compressive stress vs yield | **3:1 to 4:1** | `[V]` | ibid. |
| 31 | recuperator core | plate-type | — | — | time to tear blind A-plate | **≤100 h** (fix: ≥400 h) | `[V]` | ibid. |
| 32 | microturbine | — | — | — | overhaul / service life | **11 000 h / 45 000 h** | `[V]` | ORNL p.2 (DOE AMP) |
| 33 | 347 SS PSR | foil | — | — | service ceiling | **650 °C** (660 °C in FY99 report; 730 °C with ORNL processing) | `[V]` | ORNL p.14 / FY99 |
| 34 | 347 SS PSR | foil | — | — | foil gauge | **3–5 mil = 76–127 µm** | `[V]` | ORNL p.10 |

---

## 9. What remains open

| # | Gap | Impact | How to close | Priority |
|---|---|---|---|---|
| **O1** | **`k_p` for 347 / 625 / HR-120 FOIL in air + 10 % H₂O at 650–800 °C** | `t_eff(τ)` ships `[M]`; `g18` band is guessed | **Retry OSTI when reachable**: `osti.gov/servlets/purl/1813193`, records 1813249 / 1883978 / 1798625 (Pillai, Dryepondt, Pint). These are open accepted manuscripts with 10 000 h (625) and 30 000 h (120) foil data. Blocked this session by network, not by paywall. | **1** |
| **O2** | The two Pillai papers use `t₁₀` (**time to 10 wt.% Cr at the oxide/alloy interface**) as the lifetime criterion, not a thickness criterion | Phy-HX's `t_eff` is a *thickness* model; the published model is a *composition* model. They may not be interchangeable. | Read O1 and decide whether to adopt `t₁₀` as a **second** g alongside `g18`, or to map it onto a thinning. | 2 |
| **O3** | 1 %-strain data for **mod. 803**, **mod. 20-25Nb**, **alloy 230** | Three of the six candidate 700–850 °C materials in report 05 §7 have no life model | Alloy 230: fetch `haynesintl.com` 230 brochure (same table structure, one request). Mod. 803 / 20-25Nb are ORNL/A-L developmental with CRADA-restricted data — probably `[?]` forever; declare them unsupported. | 2 |
| **O4** | **Published rule of thumb "≥ N grains through thickness"** | §3.3 — the foil derating factor `f_foil = 0.70` is `[M]` with a weak basis | ASTM STP on specimen-thickness/grain-size effects in 304/316 (paywalled). Alternatively Maziasz, *Overview of Creep Strength and Oxidation of Heat-Resistant Alloy Sheets and Foils for Compact Heat Exchangers*, **J. Turbomach. 128(4):814 (2006)** — the title promises exactly this and it was not opened (ASME paywall). | 2 |
| **O5** | A **measured** foil-vs-bulk creep-rate ratio for 347 | The sign is `[V]`, the magnitude is not | Osman & Tamin 2014 (JMEP 23:2858) compares foil against bulk at 98 and 162 MPa; the figure has the ratio. Springer 403 in this session; try the UTM institutional repository or the Key Eng. Mater. companion. | 3 |
| **O6** | **Start-up cycle counts** for microturbine recuperators | `g15` (`N_f ≥ 10·n_cycles_design`) has no published `n_cycles_design`; only the 100 h / 400 h test datum of §7.2 | Solar Turbines / Capstone field-return papers; Ward TTS006/395. | 3 |
| **O7** | **ASME design fatigue curves (VIII-2 Annex 3-F) above 650 °C** and the creep-fatigue bilinear rule | `g14` has no numbers; report 05 §9 item 9 unchanged | ASME III Div. 5 (ex-NH). The MIT OCW "Criteria of the ASME Boiler and Pressure Vessel Code" PDF was fetched but its text layer is corrupt — retry with OCR or another mirror. | 3 |
| **O8** | The **ASME 1 %-in-100 000-h allowable-stress criterion** as an independent citable anchor | It would let `g13` claim code lineage; today it is cited only from secondary sources | Confirmed only `[S]` this session ("100 % of the average stress to cause a total strain of 1 % in 100 000 h"). ASME BPVC II-D is paywalled. The Nickel Institute Designers' Handbook **9004** (`nickelinstitute.org/media/1699/…` and `/4657/…`) has it plus a Type 347 creep table but returned **403** to every UA tried. Retry, or find a library mirror. | 3 |
| **O9** | Report 05 §6.5 writes `t_eff = t₀ − 2·k_p·√τ`, which is **dimensionally wrong** for `k_p` in m²/s | Would silently produce nonsense if implemented literally | **Correct report 05 and `CONVENCIONES.md` to `t_eff = t₀ − 2·√(k_p·τ)`.** Already handled in §4 with a unit test. | **1 (free)** |
| **O10** | Report 05 §6.5's paraphrase of ORNL Fig. 12 ("TMT #2 ≈1 % at 10 000 h") is off | The frozen anchor would be wrong | Corrected in §2.1: TMT #2's record ends at ≈6 000 h / 1.0 %. Use the **commercial 347** point (732 °C, 48.3 MPa, 1 %, ≈160 h) as the anchor. | **1 (free)** |
| **O11** | **RTO-EN-AVT-131 §2 (Shah, *Compact Heat Exchangers for Microturbines*)** | Report 05 §9 item 2 — the canonical surface-density/`D_h` reference | Found at `publications.sto.nato.int/publications/STO Educational Notes/RTO-EN-AVT-131/EN-AVT-131-02.pdf` — **403 again** this session (same as before). Try `dc.engconfintl.org/heatexchangerfall2005/26`. | out of scope here |

---

## 10. Bibliography (only what was actually read in this session)

1. O. O. Omatete, P. J. Maziasz, B. A. Pint, D. P. Stinton, **ORNL/TM-2000/304**,
   *Assessment of Recuperator Materials for Microturbines*, ORNL for U.S. DOE, Dec. 2000.
   Full text read (incl. Figs. 11, 12, 13 rendered and read as images).
   `https://info.ornl.gov/sites/publications/Files/Pub57521.pdf`
2. **Microturbine Materials Program, Annual Progress Report for FY 1999**, ORNL —
   *Creep Behavior of Advanced Alloys for Microturbine Recuperators* (Maziasz & Swindeman)
   and *…for higher temperature recuperator performance* (Pint, Swindeman, Tortorelli, More).
   Full text read. `https://www.bioturbine.org/Publications/PDF/MicroturbineMaterialsProgram-annualrpt.pdf`
3. **US Patent 5,368,095**, *Gas turbine recuperator support*, Avco Corp. → AlliedSignal,
   1994. Description read.
4. **HAYNES® HR-120® alloy**, Haynes International, © 2019 — creep/rupture tables, plate and
   sheet. `https://haynesintl.com/wp-content/uploads/2024/08/HR-120.pdf`
5. **HAYNES® 625 alloy**, Haynes International, © 2020 — creep/rupture tables, sheet.
   `https://haynesintl.com/wp-content/uploads/2024/08/625-brochure.pdf`
6. H. Osman, M. Ahmed, M. N. Tamin, M. H. M. Faris, *Life Prediction and Determination for
   Austenitic Stainless Steel*, **IRJAES 5(4):26-29 (2020)**. Full text read.
7. **NPL Report MATC(A)90**, *Oxidation of Alloys in Steam Environments — A Review*,
   National Physical Laboratory. Full text read.
8. *Steam Oxidation of Austenitic Heat-Resistant Steels TP347H and TP347HFG at 650–800 °C*,
   **Materials** (2019), PMC6416569. Read.
9. *High temperature oxidation of corrosion resistant alloys from machine learning*,
   **npj Materials Degradation 5:41 (2021)**. Read.
10. **INCONEL® alloy 625**, Special Metals Corp. technical bulletin — read; creep data are in
    **figures only** (Figs. 11–14), no table. Superseded here by ref. 5.

*Identified but NOT read (403 / network): OSTI 1813193, 1813249, 1883978, 1798625;
Springer 10.1007/s11085-021-10069-0 and -10124-4; JMEP 10.1007/s11665-014-1070-0;
J. Turbomach. 128(4):814 (2006); Nickel Institute 9004; RTO-EN-AVT-131.*
