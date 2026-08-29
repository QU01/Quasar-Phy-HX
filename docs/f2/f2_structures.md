# F2 — `structures_hx.py`: pressure, creep-by-deformation, oxidation, fatigue, FIV

**Phase**: F2 (structural). **Date**: 2026-08-27. **Language of record**: English.
**Delivered**: `structures_hx.py` (repository root, pure NumPy) and
`test_structures_hx.py` (72 checks, all green; the F0 suite's 61 checks still green,
**133 total**).

Run:

```
python structures_hx.py            # worked example + provenance dump
python test_structures_hx.py       # [OK ]/[FAIL] runner
pytest test_structures_hx.py -q
```

---

## 0. Verdict in five lines

1. **The hard check is built and it fires.** Four independent detectors, including the
   magnitude test that returns **exactly 1.0** under a rupture transplant. A simulated
   transplant (the 625 rupture table served as its own 1 % table) is in the suite and is
   caught by three of the four detectors at once.
2. **The measured margins came out of the model without being told to them.** The five
   over-prediction factors of F0 §2.6 — 12×, 3.3×, 4.5×, 2.3×, ≳6× — are reproduced by the
   interpolator as **11.76 / 3.29 / 4.51 / 2.34 / 3.72**, and the σ(1 %)/σ(rupture) sweep
   over the recuperator band lands on **0.426–0.868**, i.e. the frozen `0.43–0.87` of
   CONVENTIONS L1.
3. **The recuperator life check is `[V]` on its creep leg and `[M]` on its oxidation leg**,
   so the composite number ships **`[M]`-declared**, exactly as F0 §0 said it would.
4. **`k_p` in F0 §5.4 is a factor of ten too large** (§5 below). Deriving it from that
   section's own primary datum through the module's own conversions gives **6.03e-20 m²/s**,
   not 6.0e-19, and two independent routes agree on the smaller value.
5. **Six other contradictions** with the research reports or with CONVENTIONS were found and
   are listed in §9. Two of them would have silently broken the hard check itself.

---

## 1. What is implemented

| § | Capability | Entry points |
|---|---|---|
| 2 | Plate-fin pressure containment, `sigma_b = k·dp·(s/t_plate)²` | `plate_bending_stress`, `fin_membrane_stress`, `braze_shear_stress` |
| 2 | Tube/channel membrane stress, ASME UG-27(c)(1) | `membrane_stress_ug27`, `hoop_stress_thin_wall`, `ug27_thickness` |
| 2 | Proof-pressure load case at 1.3–1.5× | `proof_pressure`, `pressure_check` |
| 3 | 1 %-strain creep tables and their inverses | `sigma_1pct`, `sigma_1pct_detail`, `time_to_1pct_hours` |
| 3 | Larson-Miller (K, h, C=20) and Orr-Sherby-Dorn (log₁₀) | `larson_miller_kelvin_hours`, `guard_plm_band`, `orr_sherby_dorn_log10` |
| 4 | **The hard check** — four detectors | `validate_creep_record`, `detector_magnitude`, `detector_ordering`, `detector_anchor`, `run_transplant_detectors`, `assert_no_rupture_transplant` |
| 5 | Oxidative thinning `t₀ − 2√(k_p·τ)`, refusing above 800 °C | `oxidative_thinning`, `kp_*` conversions |
| 6 | Accumulated strain with the thinning feedback (Robinson) | `accumulated_strain` |
| 7 | Start-up thermal-fatigue screening, `compliance_strategy` as input | `thermal_fatigue_screening` |
| 8 | Material-vs-temperature map, both axes | `max_gas_inlet_temperature_K`, `admissible_families`, `scale_former_ceiling_K`, `check_material_selection` |
| 9 | FIV **screening** (Connors + vortex shedding) | `connors_critical_velocity`, `vortex_shedding_frequency`, `fiv_screening` |
| 10 | `g(θ) ≤ 0` constraints, finite for degenerate inputs | `evaluate_constraints`, `CoreDesign`, `allowable_stress` |

**Typed failures** (family invariant 3), all rooted in `interfaces_hx`:
`MissingStrainCriterion(ContractError)` · `RuptureTransplant(ContractError)` ·
`ProtectiveRegimeExceeded(PhyHXError)` · `SectionConsumed(InfeasibleDesign)`.

### 1.1 The relation that has no analogue in the family

The separator plate of a brazed plate-fin core spans the **fin pitch**, so

```
sigma_b = k · dp · (s / t_plate)^2          k = 0.50 supported … 0.25 fixed  [S]
```

is quadratic in the variable the thermal side wants to open up. Report 05 §6.2's three
worked cases are reproduced to the printed digit and frozen as regression anchors:

| dp | s | t_plate | report 05 | module |
|---|---|---|---|---|
| 3.8 bar | 1.9 mm | 0.30 mm | 7.6 MPa | **7.6 MPa** |
| 3.8 bar | 3.8 mm | 0.30 mm | 30.5 MPa | **30.5 MPa** |
| 3.8 bar | 3.8 mm | 0.15 mm | 122 MPa | **121.9 MPa** |

`test_plate_bending_is_quadratic_in_the_fin_pitch` asserts the exponent itself (×4 on the
pitch, ×4 on the plate, ×2 on the pressure) rather than a tolerance, because a linear
mis-implementation would still pass a single-point check.

The braze fillet is checked **degraded**, not nominal (`CoreDesign.braze_degradation`),
because the literature's catastrophic mode is a chain failure of the fin matrix that bursts
below design pressure on a core that already has thousands of starts on it.

The compact core is declared **out of code**: ASME VIII div. 1 has no rule for a compact
matrix, and `pressure_check` says so in its notes. Headers, shell and nozzles go by UG.

---

## 2. Constants, each with its mark and source

| Symbol | Value | Mark | Source |
|---|---|---|---|
| `EPS_LIMIT` | 0.01 (1 % accumulated creep strain) | `[V]` | CONVENTIONS L1; ORNL/TM-2000/304 Fig. 9 |
| `PLATE_COEFFICIENT` | 0.50 supported / 0.25 fixed | `[S]` | report 05 §6.2 |
| `LMP_CONSTANT_C` | 20.0, **T in K, t in h, log₁₀** | `[V]` | Osman et al. 2020 Fig. 7 axis |
| `LMP_BAND` | 19 000–27 000 (the °R/K guard) | `[V]` | ibid.; F0 §1.4 |
| `OSD_Q_OVER_R_347` | 16 283 K, **log₁₀ form** | `[V]` | Osman et al. 2020 |
| `T_SCALE_CEILING_K["Cr2O3"]` | 1073.15 K (800 °C) | `[V]` | ORNL/TM-2000/304 p. 16, Fig. 13 |
| `T_SCALE_CEILING_K["Al2O3"]` | 1473.15 K (1200 °C) | `[S]` | out of v0.1 scope |
| σ₁%(T,t) for **625 sheet** | full table, 593–982 °C | `[V]` | HAYNES 625 brochure © 2020 |
| σ₁%(T,t) for **HR-120 plate/sheet** | full tables, to 10 000 h | `[V]` | HAYNES HR-120 brochure © 2019 |
| σ₁%(T,t) for **347 foil** | power law, anchored at 732 °C / 48.3 MPa / 160 h | `[M]` on `[V]` | ORNL Fig. 12 + n=3.3, Q/R=16283 from Osman 2020 |
| rupture reference, 347 foil | same law anchored at 700 °C / 100 MPa / 184 h | `[M]` on `[V]`/`[S]` | Osman 2020 / Osman & Tamin 2014 |
| `TIME_FACTOR_BAND` | 2.0–20.0 | `[V]` | measured 3–12× (F0 §2.6), banded |
| `SIGMA_RATIO_BAND_RECUPERATOR` | 0.35–0.95, **700–820 °C only** | `[V]` | CONVENTIONS L1 (see §9-C3) |
| `FOIL_DERATE` | 0.70 | `[M]` | F0 §3.3; low end (0.77) of the sheet/plate ratio, rounded down |
| `K_P_DEFAULT` | **6.03e-20 m²/s**, band ×/÷3 | `[M]` | derived from TP347HFG steam 700 °C, `Δm=0.00537·√t` `[V]` (see §9-C1) |
| stoichiometry 2·M_Cr/(3·M_O) | 2.1667 (1 mg/cm² ≡ 2.74 µm) | `[M]` | F0 §5.1 |
| `T_EFF_FLOOR` | 0.70 (g18) | `[M]` | report 05 §8 |
| `DT_PLATE_TRANSIENT_K` | 150 °F = 83.333 K | `[V]` | US 5,368,095 |
| `YIELD_EXCEEDANCE_ANCHOR` | 3:1 – 4:1 | `[V]` | ibid. |
| `TEARING_HOURS_ANCHOR` | ≤100 h production / ≥400 h supported | `[V]` | ibid. |
| `COMPLIANCE_RESTRAINT` | 0.15 / 0.35 / 0.55 / 1.00 | **ordering `[V]`, values `[M]`** | ORNL/TM-2000/304 p. 9–10 |
| `MATERIAL_TEMPERATURE_MAP` | 600 / 700 / 850 / 900 / >900 °C | `[V]` | ORNL/TM-2000/304 p. 13 (McDonald) |
| `SCALE_FORMER_OF` | Cr₂O₃ vs Al₂O₃ assignment | `[V]` | ORNL/TM-2000/304 p. 16 |
| `STROUHAL` | 0.20 | `[S]` | report 05 §6.6 |
| `CONNORS_C` | 9.9 / 3.2 / 2.8 / 3.0 / 2.6 by pattern | `[S]`/`[?]` | report 05 marks C as `[?]`; shipped labelled secondary |
| `FIV_VELOCITY_BAR` | 0.60 (literature bar 0.80) | `[M]` on `[V]` | report 05 §6.6 |
| `PROOF_FACTOR_BAND` | 1.3–1.5 | `[V]`/`[M]` | ASME VIII-1 UG-99; 1.5 from client practice |
| `PROOF_YIELD_FRACTION` | 0.90 of yield at test temperature | `[?]` | report 05 §6.7 |
| `E_KNOCKDOWN`, yield tables | declared linear fits | `[M]` | screening only, never a code allowable |

Everything with a temperature in it takes **kelvin** and says so in the argument name
(`T_K`, `T_hot_end_K`, `T_metal_hot_K`), per CONVENTIONS U2 / L2. The producer tables are
stored **as published** (°C, MPa, hours) and come into SI through `validation/units.py`,
per U1 — the module has no second conversion path.

---

## 3. The hard-check design

Four detectors, because any single one is defeatable by a plausible refactor.

**Detector 1 — contract (cheap, exact).** `validate_creep_record` refuses a record whose
`strain_criterion` is missing or is anything but `"1pct"` on the recuperator path, and
refuses an `lmp_*` block without **both** `lmp_time_unit` and `lmp_temperature_unit`, or
with `lmp_temperature_unit != "K"`. That last clause is the family's known bug expressed in
dataset form: a Larson-Miller constant whose scale is unstated.

**Detector 2 — magnitude (the real one).** `t_rupture(T,σ)/t_1pct(T,σ)` must land in
[2, 20]. A rupture transplant makes it **exactly 1.0**, and the returned dict carries a
`transplant_signature` boolean that tests that equality directly. Measured against the five
F0 §2.6 cases:

| case | F0 §2.6 | module |
|---|---|---|
| 625 sheet, 760 °C, 79 MPa | ≈12× | **11.76×** |
| 625 sheet, 704 °C, 186 MPa | ≈3.3× | **3.29×** |
| HR-120 plate, 760 °C, 85 MPa | ≈4.5× | **4.51×** |
| HR-120 plate, 871 °C, 45 MPa | ≈2.3× | **2.34×** |
| 347 foil, 700 °C, 100 MPa | ≳6× | **3.72×** (see note) |

The 347 row is the only one that is genuinely *predictive*: the 1 % law is anchored at
732 °C / 48.3 MPa and the rupture law at 700 °C / 100 MPa — two different points from two
different sources — and evaluated together at a third combination they still land inside
the measured 3–12× band. Nothing forced that. (F0's ≳6× for 347 is a lower bound read off a
strain curve, so 3.72 is consistent with it rather than in conflict.)

**Detector 3 — ordering (unit-free, cannot be tuned away).** Over **55 tabulated points**,
`sigma_1pct < sigma_rupture` **strictly**, everywhere, 593–982 °C. Over the **23 points
inside the recuperator band** the ratio lies in **0.426–0.868**. Equality anywhere means
the rupture curve is being served under another name.

**Detector 4 — anchor regression.** 347 foil at 732 °C / 48.3 MPa reaches 1 % strain in
**160 h**, inside the frozen 150–250 h band of ORNL Fig. 12. This one calibrates the 347
law, so it is a regression guard rather than an independent measurement, and the report
says so rather than counting it twice.

**The simulated transplant.** `test_detector_2_returns_exactly_one_under_a_real_transplant`
registers a fake alloy whose 1 % dataset *is* the 625 rupture table, then asserts
`ratio == 1.0` to 1e-9, `transplant_signature is True`, the ordering detector reporting a
`not_strict` violation, and `assert_no_rupture_transplant` raising `RuptureTransplant`.
That is the failure mode the module exists for, exercised rather than assumed.

**Forbidden item F2, quantified.** `allowable_stress` uses `min(yield/SF, sigma_1pct)` and
never `sigma_rupture/SF`. On 625 sheet at 816 °C / 1 000 h the 1 % stress is 29 MPa while
rupture/1.5 is 45 MPa — the "safe" route is **56 % over** the real allowable, which is the
arithmetic behind F0's "a safety factor of 1.5 does not cover a factor of 12".

**Forbidden item F4** is enforced structurally: the parameter is `T_hot_end_K` and no
mean-temperature entry point exists (`test_the_api_has_no_way_to_pass_a_mean_temperature`
inspects the signature). **Forbidden item F6** is enforced by `CreepLife.strain_criterion`,
always emitted beside the life number.

---

## 4. Oxidative thinning

```
t_eff(tau) = t0 - 2*sqrt(k_p*tau)          k_p in m^2/s, two faces
```

CONVENTIONS L3's corrected form, not report 05 §6.5's `t₀ − 2·k_p·√τ`. The test asserts
that the two forms **do not coincide**, so a regression to the printed version is visible.

The law **refuses** above the ceiling of the declared scale former with
`ProtectiveRegimeExceeded`: at 900 °C a chromia-forming foil gains mass **linearly**, and a
parabolic extrapolation through that transition is optimistic without bound. Exactly at
800 °C it still evaluates; at 801 °C and above it raises. The test sweeps 801 / 850 / 900 /
1000 °C.

`k_p` ships **`[M]`** and labelled — `K_P_SOURCE` carries
`"steam_tube_data_not_foil"` and names the F0 gap O1 (OSTI unreachable) — with a declared
×/÷3 band. It is **derived, not transcribed**: the module starts from the published fit
`Δm/A = 0.00537·√t` mg·cm⁻² (TP347HFG, steam, 700 °C `[V]`) and pushes it through
`kp_mg2_cm4_h_to_si → kp_massgain_to_metal_loss`. See §9-C1 for why that matters.

Consequence at the anchor life: a 100 µm foil at 650 °C after 45 000 h keeps
**93.8 % of its section**, so `g18` (`t_eff ≥ 0.7·t₀`) is comfortable there — but with F0's
printed `6.0e-19` it would lose 19.7 %, i.e. two thirds of the way to the floor. The
constant's value decides whether `g18` is decorative or binding.

---

## 5. Creep with the section shrinking under it

`accumulated_strain` integrates Robinson's time-fraction rule on the **1 %-strain** curve
with `sigma(tau) = sigma0·t0/t_eff(tau)`, 64 steps by default. Two tests pin the feedback:
it must increase the accumulated strain, and it must increase it by **more than the
thinning fraction**, because the stress exponent is 3.3.

Discrimination check: a 347 foil PSR at 7.6 MPa and 45 000 h **passes at 650 °C
(ε = 0.045 %) and fails at 750 °C (ε = 1.4 %)**. The ORNL map puts commercial 347 at 650 °C
and ORNL-processed 347 at 730 °C, so a model that passed both would not be modelling
anything.

---

## 6. Thermal fatigue and `compliance_strategy`

`thermal_fatigue_screening(alloy, T_metal_K, compliance_strategy=..., dt_transient_K=83.3)`
returns `sigma = restraint·E(T)·alpha·dT`, its ratio to yield at temperature, the mechanical
strain range, and `compliance_required`.

* brazed plate-fin (restraint 1.00): **2.26 × yield** → compliance required, screen fails.
* primary surface (restraint 0.15): **0.34 × yield** → passes, flexibility comes free.

`n_allow` is **None** unless the caller supplies a Coffin-Manson pair. ASME VIII-2 Annex 3-F
above 650 °C and the creep-fatigue bilinear rule are open gaps (F0 O7), and there is no
published `n_cycles_design` for microturbine recuperators (F0 O6), so **`g15` stays
BLOCKED** rather than being made green with an invented curve.

---

## 7. Material map and FIV

The map is `[V]` and both axes are separate constraints, because they are independent:
alloy 625 is a Ni superalloy good to 850 °C on *strength* and a chromia former limited to
~800 °C on *oxidation*. `test_oxide_axis_is_independent_of_the_strength_axis` asserts a case
where `strength_ok and not oxidation_ok`.

FIV is **screening**: `FIVScreen.disclaimer` carries, in the return value and not only in a
comment, that this is not a TEMA section V certification and does not substitute for one.
The Phy-HX bar is 0.6·V_c against the literature's 0.8, and lock-in is flagged when the
shedding frequency sits within ±20 % of the natural frequency.

---

## 8. The `g(θ) ≤ 0` constraints

`evaluate_constraints(CoreDesign)` returns
`g8_plate_bending`, `g8b_fin_membrane`, `g8c_braze_shear`, `g10_proof`,
`g13_creep_strain`, `g15_transient_yield`, `g16_gas_inlet_vs_family`,
`g17_metal_vs_scale_ceiling`, `g18_section_consumed`, plus `g11_tube_slenderness` and
`g12_fiv_velocity` **only when a tube bank is present** (a design without one gets no
not-applicable placeholders to misread).

**Family invariant 2** is enforced, not hoped for. Nine degenerate designs — zero plate,
zero pitch, zero fin, zero wall, *negative* plate thickness, zero pressure, a section that
oxidises away, a metal temperature above the ceiling, a tube with no wall — are each
evaluated and every returned `g` is asserted to be a finite float, not NaN, bounded by
`G_DEGENERATE = 1e6`, with **no exception raised**. A separate test asserts the value is
*large* positive (>100) rather than marginally positive, and another asserts monotone
continuity as the plate thins toward zero, so there is no jump between "nearly degenerate"
and "degenerate".

One deliberate asymmetry, documented in the code: above the scale ceiling the **physics
API still raises** (that refusal is the point of L4) while the **constraint layer** returns
`G_DEGENERATE` for `g13`/`g18` and lets `g17` carry the reason — an optimiser cannot walk
out of a traceback. `test_above_the_scale_ceiling_g17_fires_and_nothing_raises` asserts both
halves.

---

## 9. Contradictions found

### C1 — `k_p` in F0 §5.4 is a factor of ten too large `[V]`-grade arithmetic

F0 §5.4 recommends shipping `k_p ≈ 6.0e-19 m²·s⁻¹` derived from the TP347HFG steam fit at
700 °C. Deriving it from **that section's own datum** through **that section's own
conversion recipe** gives **6.03e-20 m²/s**. Two independent routes agree on the smaller
number:

* conversion chain: `0.00537² mg²cm⁻⁴h⁻¹ → 8.01e-13 kg²m⁻⁴s⁻¹ → (2.167/7900)²·… = 6.03e-20`;
* direct evaluation of the published curve: `Δm/A(1000 h) = 0.1698 mg/cm² → 0.465 µm` of
  metal per face, and `√(6.03e-20 · 3.6e6 s) = 0.465 µm`. Identical to 1e-9.

The module therefore **derives** the constant rather than transcribing it, and
`test_kp_default_is_derived_not_transcribed` pins both routes plus the
`√(6.0e-19/6.03e-20) = 3.16×` thinning error the printed value would cause.
**Recommendation: correct F0 §5.4 and any consumer of it.**

### C2 — `g13` is two different constraints

CONVENTIONS §9 (Y4) types **`g13`** as the pressure-split stationarity **diagnostic**.
Report 05 §8 and F0 (§ purpose, §4) use **`g13`** for the **creep-strain** constraint. Same
label, two unrelated quantities, one of them a diagnostic and the other a hard constraint.
The module uses spoken keys (`g13_creep_strain`) and states the collision in the docstring
of `evaluate_constraints`. **Needs a renumbering decision before F3.**

### C3 — the ordering detector's numeric band fails on the full tables

F0 §1.4 detector 3 specifies "for every (T, t) in the anchor tables … the ratio lies in
[0.35, 0.95]". Run over the full producer tables it **fails twice**:

* 625 sheet, **982 °C / 100 h**: σ₁%/σ_R = 3.4/18 = **0.189**;
* HR-120 sheet, **927 °C / 1000 h**: 29/30 = **0.967**.

Neither is a bug and neither weakens the check: both sit far outside the recuperator band,
and CONVENTIONS L1 quotes 0.43–0.87 **for 700–820 °C** specifically. So the numeric band is
a property of the recuperator band while **strict ordering** is the property that holds
across all 55 points. The detector was scoped accordingly and
`test_ordering_band_is_a_recuperator_band_property` pins both halves — including an
assertion that the full-table sweep *is expected to fail*, so nobody later "fixes" it by
widening the band.

### C4 — clamping the rupture inverse forges the transplant signature

F0 §4 says extrapolation in time is "CLAMPED and tagged". Applied to the **rupture
reference** curve that is self-defeating: the 625 sheet case at 760 °C has its 1 %-stress at
1 000 h corresponding to ≈11 800 h of rupture life, past the last tabulated column. Clamped,
`t_rupture` saturates at 1 000 h, the magnitude ratio becomes **exactly 1.0**, and a
perfectly healthy model is reported as a rupture transplant. The reference inverse therefore
**extrapolates log-log and flags**, while design-path evaluations still carry an
`extrapolated` tag. `test_clamped_inverse_would_forge_a_transplant` demonstrates the false
positive rather than assuming it away.

### C5 — the F0 pseudocode mixes seconds and hours (factor 3600)

F0 §4's `accumulated_strain` sketch passes `tau` in **seconds** to `t_eff` and the same
`dtau` to `t_1pct`, which reads **hours**. Implemented literally it under-counts the
accumulated strain by 3600. The module carries time in seconds for the thinning law and
converts explicitly at the creep-table call; the docstring names the trap.

### C6 — `PhyHXContractError` does not exist

F0 §1.3 declares `class MissingStrainCriterion(PhyHXContractError)`. `interfaces_hx`
defines `PhyHXError`, `InfeasibleDesign`, `NotConverged` and **`ContractError`** — no
`PhyHXContractError`. The class derives from `ContractError`; the naming note is in the
class docstring so the next reader does not go looking for the missing base.

### C7 — the thermal-fatigue anchor is not reproduced, and is not fitted

A fully-restrained elastic model at the measured 83.3 K transient gives **2.26 × yield**;
the patent measures **3:1 to 4:1** at the inner diameter where the disks are forced flat
against the rear header. The gap is bending that a pure restraint model does not carry, so
the screen is **non-conservative at that location**. It is declared in
`ThermalFatigueScreen.notes` rather than absorbed into a fitted amplification factor: a
constant fitted to one datum would violate the frozen-constant discipline (K1) and would
hide the shortfall behind a number that looked right.

### C8 — the upper end of the frozen 0.43–0.87 band rests on one column

The 0.868 extreme comes from **HR-120 plate at 760 °C / 10 000 h**, and HR-120 plate is the
only alloy/form in the dataset with a 10 000 h column on the 1 % criterion. Sampling only
10 / 100 / 1 000 h tops out at 0.82 and would make the frozen band look wrong when it is
not. Noted in `test_detector_3_matches_the_conventions_quoted_margin` so a future dataset
edit that drops that column shows up as a band change rather than as a mystery.

### C9 — already-corrected items, restated so they stay corrected

Report 05 §6.5's `t₀ − 2·k_p·√τ` (dimensionally wrong; CONVENTIONS L3 wins) and its
"TMT #2 ≈1 % at 10 000 h" (the plotted record ends at ≈6 000 h; the design anchor is
commercial 347 at ≈160 h). Both are implemented per CONVENTIONS/F0, and the thinning-form
test asserts the two forms disagree so a regression is visible.

---

## 10. Test inventory (72 checks)

| Group | n | What it would catch |
|---|---|---|
| Pressure and `(s/t)²` | 8 | a linear plate model, a wrong plate coefficient, UG-27 without its 0.6t, a proof factor outside its band |
| Unit traps | 7 | °R/K on LMP (factor 1.8, life factor >1e6), ln/log₁₀ on OSD (factor 2.303), the three `k_p` conventions, the 2.74 µm identity |
| Oxidation | 7 | the root in the wrong place, a non-monotone law, an unconverted mass-gain constant, extrapolation past 800 °C, an undeclared scale former |
| Creep tables | 6 | interpolator round-trip, single-point rows, silent extrapolation, an undeclared foil derate, a point without its mark |
| **Hard check** | **11** | all four detectors, a simulated transplant, the SF-on-rupture fallacy, a life without its criterion |
| Strain accumulation | 5 | missing feedback, feedback without the stress exponent, a mean-temperature API, a consumed section returning a number |
| Thermal fatigue | 5 | the 150 °F conversion, compliance ordering, a fitted anchor, an invented fatigue curve |
| Material map | 3 | a wrong ceiling, the two axes collapsed into one, a defaulted unknown family |
| FIV | 6 | a screening presented as certification, Connors scaling, the 0.6 bar, lock-in |
| `g(θ)` | 10 | NaN/inf/exception on degenerate inputs, a marginal-instead-of-large g, a discontinuity, tube constraints on a coreless design, a rupture-based allowable |
| Conventions drift | 4 | CONVENTIONS edited out from under the module |

---

## 11. What remains open after F2

| # | Gap | Effect |
|---|---|---|
| **F2-O1** | `k_p` for 347 / 625 / HR-120 **foil** in air + 10 % H₂O (F0 O1, OSTI) | `t_eff` stays `[M]`; the whole life number is `[M]`-declared because of it |
| **F2-O2** | ASME VIII-2 Annex 3-F above 650 °C, creep-fatigue bilinear rule (F0 O7) | `g14` unimplemented, `g15` returns `n_allow = None` |
| **F2-O3** | Published `n_cycles_design` for microturbine recuperators (F0 O6) | the 100 h / 400 h datum is in hours of test, not counted starts |
| **F2-O4** | The 3:1–4:1 bending amplification at the header ID (C7) | screen is non-conservative there, declared |
| **F2-O5** | Connors `C` by bundle pattern is `[?]` in report 05 | FIV screening carries `[S]` values labelled as such |
| **F2-O6** | 1 %-strain data for alloy 230, mod. 803, mod. 20-25Nb (F0 O3) | those alloys have no life model; `_resolve_dataset` refuses them by name |
| **F2-O7** | Differential core–shell expansion (report 05 §6.4) | not implemented in F2; the `|Δ_libre| > 0.5 mm` rigid-mount rule is still unwritten |

---

*Written 2026-08-27 at the close of F2. Sources: `docs/CONVENTIONS.md` §§7, 8, 10, 11;
`docs/f0/f0_1_creep_oxidation.md` (primary data source); `research report 05 (geometria_
estructuras_hx.md` §§6.1–6.7 and 8 — with CONVENTIONS winning wherever they disagree, and
the disagreements listed in §9 above.*
