# F1 — Properties and closures: the two modules that feed the marching core

**Project:** Phy-HX (QUASAR family) · **Phase:** F1 · **Date:** 2026-08-27
**Deliverables:** `properties_hx.py`, `closures_hx.py`, `test_closures_hx.py`
**Upstream:** `docs/CONVENTIONS.md` (frozen), `interfaces_hx.py` (unchanged),
`docs/f0/f0_1_correlations.md`, `docs/f0/f0_1_oracles_and_closures.md`,
`docs/f0/f0_2_hx1_bhxu.md`, report 01 §§3.1–3.4.

**Result: 134 checks, all green** — 35 in `properties_hx.selftest()`,
52 in `closures_hx.selftest()`, 47 pytest functions in
`test_closures_hx.py`. The pre-existing `test_phyhx.py` (63 checks) is
unaffected. `interfaces_hx.py` was **not modified**; nothing in it needed
to be.

---

## 0. Headline

Four things came out of this phase that were not in the plan, and three of
them are corrections to documents this phase was supposed to implement:

1. **The HX-1 case file is wrong about the anchor pair.** It records that
   krypton and He-Xe 83.8 *"differ in k, cp and Pr but NOT in molecular
   weight"*. They **cannot** differ in `c_p`: both are monatomic, and for
   any monatomic gas *or mixture* `c_p = (5/2)R/M` exactly, so equal molar
   mass forces equal `c_p`. That is not a defect — it is the point of the
   experiment, because it holds the capacity rate fixed while `k` and `Pr`
   move. §4.1.
2. **F0.1 §2.3 prints the Kroeger λ→∞ asymptote with a stray reciprocal.**
   It gives `1 − 1/(1 + 1/tanh NTU)`; the value tabulated *on the same
   row* (0.490842 at NTU = 2) is produced by `1 − 1/(1 + tanh NTU)`. The
   numbers are right, the formula as printed is not. §4.2.
3. **`validation/fin_geometry.py` and report 01 §3.4 state two different
   Manglik–Bergles validity boxes.** G4 uses δ 0.01–0.32 / γ 0.02–0.10;
   report 01 uses δ 0.01–0.14 / γ 0.02–0.20. Both accept all four HX-1
   surfaces, so nothing measured today changes — but a *new* surface could
   be called in-range by one and extrapolated by the other. §4.3.
4. **The "effectiveness never falls below 0.5" intuition is false at finite
   NTU**, and finding that out was a failed test that became a kept one.
   §4.2.

---

## 1. `properties_hx.py` — what is implemented

Pure NumPy, no CoolProp, no SciPy, no `ht`/`fluids` (**U3**). The
invariant is enforced twice: by a source-level scan for banned imports and
by an assertion that no banned module is in `sys.modules` after import.

Every function returns a frozen `FluidState` carrying `source`,
`in_range` and `notes`; every one of them accepts NumPy arrays and
evaluates the whole array in one call (**U4** budgets on property *calls*,
not on cells). Temperature is kelvin everywhere (**U2**); a non-positive
absolute temperature raises `PropertyRangeError` with a message naming
`validation/units.py` as the only legitimate door.

| Fluid | rho | mu | k | cp | Validity | Mark |
|---|---|---|---|---|---|---|
| `air` | ideal gas | Sutherland | Sutherland-type | NASA Glenn | 150–1900 K, ≤ 5 MPa | cp `[V]`, transport `[S]`, rho `[M]` |
| `combustion_gas(T,p,FAR)` | ideal gas, `M(FAR)` | air's | air's | NASA Glenn over the products | 150–1900 K, FAR ≤ 0.0676 | cp `[V]`, surrogate `[S]`, transport `[M]` |
| `krypton` | ideal gas | Chapman-Enskog | Eucken | `(5/2)R/M` | T\* 0.3–100 | `[M]` construction |
| `helium_xenon_83_8` | ideal gas | CE + Wilke | CE + Wassiljewa/Mason-Saxena | `(5/2)R/M` | same | `[M]` construction |
| `helium` | ideal gas **+ 2nd virial** | Chapman-Enskog | Eucken | `(5/2)R/M` | 50–1200 K, ≤ 20 MPa | `[M]` |
| `water` | Kell (1975) | Vogel-type | cubic | quartic fit | 273.15–373.15 K | rho/mu/k `[S]`, cp `[M]` |
| `water_glycol_50_50` | poly | **Vogel** | poly | linear | 238–373 K | anchors `[S]`, fits `[M]` |
| `silicone_oil_DC200_2cSt` | expansion | exp. VT | linear | linear | 233–423 K | **PLACEHOLDER `[M]`** |

### 1.1 Constants, with marks and sources

**NASA Glenn 9-coefficient polynomials** `[V]` — McBride, Zehe & Gordon,
*NASA/TP-2002-211556* (2002), public domain. Form
`Cp/R = a1 T⁻² + a2 T⁻¹ + a3 + a4 T + a5 T² + a6 T³ + a7 T⁴`, two
intervals per species (200–1000 K, 1000–6000 K), for **N2, O2, CO2, H2O,
Ar**. Argon is `Cp/R = 5/2` exactly on both intervals.

Verified against published specific heats rather than trusted:

| Check | Model | Published | Δ |
|---|---|---|---|
| dry air, 250 K | 1003.08 | 1003.1 | 0.002 % |
| dry air, 300 K | 1004.81 | 1004.8 | 0.001 % |
| dry air, 1000 K | 1141.01 | 1141.0 | 0.001 % |
| dry air, 1500 K | 1210.97 | 1211.0 | 0.003 % |
| air molar mass | 28.9651 g/mol | 28.9647 | 1.4e-5 |
| branch continuity at 1000 K | — | — | **4.2e-9** |

That last row is worth a sentence: the two intervals agree to 4.2e-9, not
to machine zero, because the published coefficients are rounded to ten
significant figures. The test asserts 1e-7, because asserting machine zero
there would be asserting a property of our arithmetic rather than of the
database.

**Air composition** `[S]`: N2 0.780840, O2 0.209476, Ar 0.009365, CO2
0.000319 (mole). Their molar-mass average is the cheapest available
check that they were typed correctly.

**Fuel-air ratio mixing rule.** Surrogate **C12H23** `[S]`; complete lean
combustion, every carbon to CO2 and every hydrogen to H2O.
`FAR_STOICHIOMETRIC = 0.06759` `[M]`. The fuel's molar mass is built from
the *same* atomic masses the product species carry (`M_C = M_CO2 − M_O2`,
`M_H = (M_H2O − M_O2/2)/2`) rather than from a separate table — the first
version used 12.011/1.00794 and left a 2e-5 mass-balance residual that
looked like rounding and was really two inconsistent atomic-mass tables.
With the derived masses, `mass_out = 1 + FAR` holds to machine precision
and is asserted as such. Result at FAR = 0.02, 1000 K: **1178 J/kg/K**
against ~1180 in the gas tables.

**Transport of air** `[S]`: Sutherland
`mu = 1.458e-6 T^1.5/(T + 110.4)` and
`k = 2.64638e-3 T^1.5/(T + 245.4·10^(−12/T))`.

**Chapman-Enskog kinetic theory** for the noble gases:
`mu = 2.6693e-6 √(M T)/(σ² Ω₂₂)` with M in g/mol and σ in Å, and the
**Neufeld, Janzen & Aziz (1972)** Ω⁽²'²⁾\* collision integral
`A = 1.16145, B = 0.14874, C = 0.52487, D = 0.77320, E = 2.16178,
F = 2.43787` `[S]`, valid 0.3 ≤ T\* ≤ 100. Monatomic Eucken
`k = (15/4)(R/M) μ`, which fixes `Pr = 2/3` exactly.

> **Trap recorded, because it produces a clean and plausible bias.** The
> Ω⁽¹'¹⁾\* set (`A = 1.06036, B = 0.15610, …`) is for **diffusion** and
> gives viscosities about **+9 %** high. It is easy to reach for. The
> defence is that the pure-gas values are checked against published data
> rather than against each other:

| Gas (300 K) | μ model | μ published | k model | k published |
|---|---|---|---|---|
| He | 20.23 µPa·s | 19.9 | 0.15759 | 0.1553 |
| Ar | 22.63 | 22.7 | 0.01766 | 0.01772 |
| Kr | 25.24 | 25.4 | 0.00939 | 0.00943 |
| Xe | 23.09 | 23.0 | 0.00548 | 0.00553 |

Worst deviation **1.7 % in μ, 1.5 % in k**. Lennard-Jones parameters
(σ Å, ε/k_B K) `[S]`, Hirschfelder–Curtiss–Bird as tabulated in Poling:
He (2.551, 10.22), Ar (3.418, 124.0), Kr (3.655, 178.9), Xe (4.047,
231.0).

**Mixture rules** `[M]`: Wilke for viscosity, Wassiljewa with the
Mason-Saxena `A_ij = φ_ij` for conductivity. Lindsay–Bromley — an
independent rule that carries the Sutherland constants
(S = 1.5 T_boil: He 6.33 K, Xe 247.6 K) — is implemented as a **second
opinion** and agrees to **0.05 %**. That bounds the *mixing-rule* spread;
it does not bound the absolute error, and the declared band on the
mixture conductivity is **±20 %**, against ~1 % for the pure gases.

**Helium second virial** `[M]`: `B = 10.5 + 300/T` cm³/mol, a two-point
fit to B(200 K) = 12.0 and B(600 K) = 11.0, labelled as one. Its purpose
is to *size* the correction, not to compete with an equation of state.

**Water** — Kell (1975) density `[S]` (998.20 kg/m³ at 20 °C against
998.21); `mu = 2.414e-5·10^(247.8/(T−140))` `[S]` (1002 µPa·s at 20 °C
against 1002); cubic `k` `[S]` (0.5942 against 0.5984, −0.7 %); quartic
`c_p` fitted here to the steam-table values at 0(10)100 °C, max residual
1.5 J/kg/K `[M]`. Declared band: rho 0.01 %, mu 1 %, k 1.5 %, cp 0.05 %.
Pr at 20 °C comes out 7.05 against the handbook 7.0.

**Water-glycol 50/50 by volume** — ASHRAE secondary-coolant anchors `[S]`,
polynomial fits `[M]`. At 20 °C: rho 1080, cp 3355, k 0.395, mu 3.51 mPa·s.
The viscosity is a **Vogel** form `4.7575e-5·exp(667.43/(T − 138))`, and
that is a finding of its own: the first attempt used two-parameter
Arrhenius and was **60 % out at −20 °C**, because the activation energy of
a glycol solution is itself temperature-dependent. The Vogel form holds
−20 to +100 °C to 0.9 %. The property matters — μ(−35 °C)/μ(100 °C) > 15,
so a single "cold coolant" constant decides laminar-versus-turbulent
wrongly across half a radiator's duty cycle.

**Dow Corning 200, 2 cSt** — **clearly marked placeholder.** Only two
numbers in it are not `[M]`: ν = 2.0 cSt and ρ = 873 kg/m³ at 25 °C, and
those are the **grade designation itself** `[S]`. `c_p = 1630 J/kg/K`,
`k = 0.109 W/m/K`, expansion 1.09e-3 /K and the viscosity–temperature
slope are all `[M]`. The manufacturer data sheet has not been read. The
warning string is in `source` *and* in `notes[0]`, and a test asserts both
— so a UA computed on the anchor's liquid side cannot be quoted without
the label travelling with it.

### 1.2 The C6 basis resolver

`basis_temperature(t_bulk, t_wall, basis)` resolves `"bulk"`, `"film"` and
`"wall"` and **refuses anything else** rather than defaulting.
`property_basis(fluid, t_bulk, t_wall, p, basis)` is the entry point the
core uses, and it stamps `property_basis=<basis>` into the returned
`notes`, so a `FluidState` can never be mistaken for one evaluated on the
other basis. That mistake is the heat-exchanger analogue of the Phy-CT bug
CONVENTIONS §0 is named after.

The choice is worth **32 % in viscosity** over a 400 K wall-to-bulk gap,
and **> 5 % in the resulting heat-transfer coefficient** on the HX-1 hot
surface — asserted end-to-end in the test suite, not just at the property
boundary.

---

## 2. `closures_hx.py` — what is implemented

Four `Closure` implementations plus the Kroeger function. Every closure
publishes the five **C10** descriptors, names its source **with a year**,
computes `in_range` honestly (naming the bound it crossed *and its value*)
and emits `hook_h = hook_f = 1.0` from module constants.

### 2.1 Manglik & Bergles offset-strip fin — the ANCHOR surface

Manglik & Bergles (1995), *Exp. Therm. Fluid Sci.* 10(2):171–180. All
sixteen constants `[V]` — report 01 §3.4, upgraded to `[V]` by F0.1 §1.7
with Modelica `Dissipation.mo` as the executable witness.

| j | value | | f | value |
|---|---|---|---|---|
| lead | 0.6522 | | lead | 9.6243 |
| Re | −0.5403 | | Re | −0.7422 |
| α = s/h | −0.1541 | | α | −0.1856 |
| δ = t/l | 0.1499 | | δ | 0.3053 |
| γ = t/s | −0.0678 | | γ | −0.2659 |
| bracket | 5.269e-5 | | bracket | 7.669e-8 |
| bracket Re | 1.340 | | bracket Re | 4.429 |
| bracket α,δ,γ | 0.504, 0.456, −1.055 | | bracket α,δ,γ | 0.920, 3.767, 0.236 |
| bracket power | 0.1 | | bracket power | 0.1 |

Validity `Re 120–1e4` `[S]`, α 0.13–1.0, δ 0.01–0.14, γ 0.02–0.20 `[S]`,
declared accuracy ±20 % `[V]`.

**The notation trap is closed by a signed test**, as report 01 demanded.
The orientation shipped is α = s/h, so `dj/dα < 0` for α < 1. The test
also evaluates the *inverted* reading on the real HX-1 hot surface
(α = 0.3926 → 2.55) and requires the two to differ by more than 15 %, so
the guard is known to be able to fire.

**The groups agree exactly with `validation/fin_geometry.py`** for all
three offset-strip HX-1 surfaces (worst residual 0.0), computed by two
independent code paths from the same four clear dimensions. Hot
(16 fpi, 0.153 in): α 0.3926, δ 0.0280, γ 0.0684. Cold and heat-sink gas
(16 fpi, 0.125 in): α 0.4835, δ 0.0320, γ 0.0684. All inside the box.

At Re = 700 on the hot surface: **j = 0.01619, f = 0.06121, f/j = 3.78**.

### 2.2 Plain internal flow, continuous through transition

Laminar `Nu` and `f·Re` from Shah & London `[S]` for six duct shapes, with
the constant-wall-temperature and constant-heat-flux tables kept separate
(3.657 vs 4.364 — 19 % apart, not interchangeable). Turbulent: Petukhov
`f_darcy = (0.790 ln Re − 1.64)⁻²` `[S]` and Gnielinski `[V]`, box
3000 ≤ Re ≤ 5e6 and 0.5 ≤ Pr ≤ 2000 (constraint g4).

**The transition blend is `[M]` and labelled as such in every result that
lands inside it.** A smoothstep in `ln Re` over 2300 → 4000, C1 by
construction, exact at both ends. The blend is not cosmetic: switching
abruptly at Re = 2300 would step Nu by **1.97×**, and an optimizer will
sit on a step like that.

`f·Re = 16` (Fanning) for the circular tube, and the only bridge to Darcy
is `fanning_from_darcy`. A test scans the module source and asserts that
exactly two function names contain `darcy` — the Petukhov friction and the
converter — so a Darcy factor cannot leak into a Fanning slot under a
neutral name.

### 2.3 Zukauskas tube bank

`Nu = C·Re_max^m·Pr^0.36·(Pr/Pr_s)^0.25·C₂(N)`, with the full eight-row
C-m table `[V]` (aligned 0.9/0.52/0.27/0.033, staggered
1.04/0.71/0.35·(S_T/S_L)^0.2/0.031·(S_T/S_L)^0.2) and the row correction
`[S]` reaching 1.0 by 20 rows. Validity 0.7 ≤ Pr ≤ 500, pitch ratios
1–4 `[V]`, N ≥ 3 `[M]` (constraint g6).

Two degradations, both declared in `notes` on every result:

* **Friction is Jakob (1938) `[S]`, not Zukauskas.** Zukauskas publishes
  `f` and `χ` as charts and F0.1 found no open algebraic form (gap H4).
  The substitution is named in `source` and in every result — convention
  M2. It is returned as an **Euler number per row**, not as a Fanning
  factor, and the function is named `euler_per_row_jakob` for that reason.
* **`(Pr/Pr_s)^0.25` degrades to 1.0 when no wall Prandtl is supplied.**
  On a liquid that silently costs **23 %** in `h` (measured: Pr_bulk 7,
  Pr_wall 3), so its absence is announced rather than assumed harmless.

The sub-2 mm / compressible caveats from F0.1 §3.2 (+17 to +32 % in Nu
against micro-tube bundles, 30–60 % at M ≈ 0.2) are attached
automatically for `d_o < 2 mm`.

### 2.4 Wang, Lee, Chang & Lin (1999) round-tube louvered — the C12 default

All `j` constants `[V]` (two independent sources, one executable), all `f`
constants `[S]` (one source). Two branches with the **C1 smoothstep blend
over 900 ≤ Re_Dc ≤ 1100** `[M]`, exact at both endpoints. Validity box as
F0.1 §1.4: N 1–6, D_c 6.93–10.42 mm, F_p 1.21–2.49 mm, P_t 17.7–25.4 mm,
P_l 12.7–22 mm, L_h 0.9–1.4 mm, L_p 1.7–3.75 mm, Re_Dc ≳ 300.
Accuracy: j 95.5 %, f 90.8 % within ±15 % over 49 samples `[V]`.

Two caveats ride on every result: it is a **round-tube** surface (a
flat-tube microchannel core must never be given this `f`), and the known
bias against the independent 49-coil dataset (**j over-predicts by ~14 %,
f under-predicts by ~42 %**) is recorded as the expected sign of the F1.3
hook and **not adopted**. A test asserts the hooks are still 1.0 in the
same breath, so "recorded" cannot quietly become "applied".

**Chang et al. (2000/2006) friction is not shipped**, per C12, and appears
in `DECLARED_ABSENCES` with its reason (no reading is continuous at
Re_Lp = 150; the majority reading gives a 17.9× jump).

### 2.5 Kroeger axial conduction — a function, not a Closure

`kroeger_balanced_effectiveness(NTU, λ)` with
`r = λ·NTU/(1+λ·NTU)`, `φ = √r·tanh(NTU/√r)`,
`ε = 1 − 1/(1 + NTU(1+λφ)/(1+λ·NTU))` `[S]`, and
`axial_conduction_lambda(k_w, A_k, L, C_min)` `[V]`.

It is deliberately **not** a `Closure`: it is a whole-exchanger
degradation, not a local `(h, dp/dz)`, and forcing it into the protocol
would be a category error. A test asserts it stays out of the registry.

Verified against F0.1 §2.3, digit for digit:

| Check | Expected | Got |
|---|---|---|
| λ → 0 | `NTU/(1+NTU)` exactly | **exact, 0.0e+00** |
| λ, NTU → ∞ | 0.5 | 0.500000000000 |
| NTU = 10 row, λ ∈ {0, 1e-4, 1e-3, 1e-2, 0.1, 1, 10, 100} | 0.90909 … 0.50211 | all within 5e-5 |
| penalty at NTU 10, λ 0.05 | 1–4 points (report 01 `[M]`) | **3.6 points** |
| placeholder inside the recuperator box | ≤ 0.35 points | 0.35 points |
| placeholder at λ = 1e6 | wrong by 50 points | **50.0 points** |

`epsilon_axial_conduction(NTU, C*, λ, ε₀)` is Kroeger outright at C\* = 1
and applies the balanced degradation ratio below it — pessimistic by
construction `[M]`, listed in `DECLARED_ABSENCES` because no closed form
exists in Kroeger for C\* < 1.

`DECLARED_ABSENCES` carries five entries with reasons: Chang friction,
wavy/herringbone, Kc/Ke chart interiors, Zukauskas friction charts, and
Kroeger unbalanced. Silence about a gap is a claim of coverage.

---

## 3. The tests

`test_closures_hx.py`, 47 pytest functions plus a `__main__` runner that
prints `[OK ]`/`[FAIL]` and a count, in the style of `test_phyhx.py`.
Written against the failure modes that produce a *plausible* wrong number.

Invariants asserted across **every** closure:

* satisfies the `Closure` protocol; `source` names a year;
* publishes exactly the five C10 descriptors, all non-trivial;
* **labels** an out-of-range state (`in_range = False`, a note naming the
  bound and its value, a finite `h`) and never raises — C11;
* `hook_h == hook_f == 1.0`, checked three ways: the module constants, the
  returned results, and a **source scan** that requires every `hook_*=`
  keyword to be `HOOK_H_INIT`, `HOOK_F_INIT` or `1.0`.

The end-to-end A7 test is the one worth naming: same surface, same mass
flow, properties from `properties_hx`, `j` from Manglik-Bergles, and the
model must produce a **higher `h` for He-Xe than for krypton** with no
fluid-specific constant anywhere. It does, by **2.0×**, from `k` and `Pr`
alone (both evaluations share every correlation constant, asserted).

---

## 4. What contradicts the research reports or CONVENTIONS.md

This is the section that matters.

### 4.1 The HX-1 case file is wrong about `c_p` of the anchor pair

`validation/data/hx1_bhxu.json` states, of the He-Xe/krypton molecular
weight match:

> *"Deliberately equal to the molecular weight of krypton, so the two
> fluids differ in k, cp and Pr but NOT in molecular weight. This is what
> makes the pair a clean test that a model uses real Pr and k."*

**They cannot differ in `c_p`.** For a monatomic gas `c_p = (5/2)R/M`, and
for a *mixture* of monatomic gases the mass-weighted sum collapses to the
same expression on the mixture molar mass:
`Σ w_i (5/2)R/M_i = (5/2)R Σ x_i / M_mix = (5/2)R/M_mix`. So He-Xe 83.8
and krypton have identical `c_p` — 248.05 J/kg/K — to the last bit once
the mixture is set to krypton's exact 83.798 g/mol, and to **24 ppm** when
it is set to the rounded 83.8 the source prints.

This is not a small correction to the sentence; it is the **design of the
experiment**. Equal `c_p` at equal mass flow means equal capacity rate,
which means C\* and `NTU = UA/C_min` change only through `UA`. That is
precisely what makes the pair a clean measurement of `k` and `Pr`. Saying
`c_p` differs would suggest the comparison is confounded, when in fact it
is controlled.

**Action:** the sentence should read *"…differ in k and Pr but NOT in
molecular weight, and therefore not in c_p either"*. The identity is
pinned as check P4b/P4b2 in `properties_hx.py` and as
`test_the_a7_pair_differs_in_k_and_pr_but_not_in_cp`. This check began as
a failure — it asserted a difference the case file claims — and became a
kept test in the inverted form.

### 4.2 F0.1 §2.3 prints the Kroeger λ→∞ asymptote with a stray reciprocal

F0.1 §2.3 row 3 reads:

> `lam -> inf at finite NTU` | expected `eps -> 1 - 1/(1 + 1/tanh(NTU))` |
> computed `NTU=10 → 0.500212; NTU=2 → 0.490842` | consistent `[V]`

The **numbers are right**; the **formula as printed is not**. At NTU = 2:

| Form | Value |
|---|---|
| `1 − 1/(1 + 1/tanh 2)` (as printed) | 0.509158 |
| `1 − 1/(1 + tanh 2)` | **0.490842** |
| `kroeger_balanced_effectiveness(2, 1e12)` | **0.490842** |

The tabulated 0.490842 is produced by the `tanh` form, not by the `1/tanh`
form printed beside it. Our implementation reproduces the source's own
numbers exactly, which is how the misprint was found. Per convention M4
the printed record is left as it is and the reading is recorded
separately — here, in this report and in
`test_kroeger_matches_the_value_f0_tabulated_at_ntu_two`.

**And the consequence is physical, not cosmetic.** A test written from the
intuition "axial conduction cannot push effectiveness below 0.5" **failed**
— correctly. 0.5 is the λ→∞ limit *taken at NTU→∞ as well*. At finite NTU
the floor is the curve `1 − 1/(1 + tanh NTU)`:

| NTU | 0.1 | 1 | 2 | 5 | 20 |
|---|---|---|---|---|---|
| floor | 0.0906 | 0.4323 | 0.4908 | 0.49998 | 0.5 |

So the floor is a curve, and it lies **below** 0.5 everywhere a radiator
lives. An optimizer told that 0.5 is a hard floor would be told something
false. The property is now pinned as
`test_kroeger_finite_ntu_floor_is_a_curve_not_the_number_one_half`.

### 4.3 Two different Manglik-Bergles validity boxes are in the repository

| Source | α | δ | γ |
|---|---|---|---|
| report 01 §3.4 (`[S]`) | 0.13–1.0 | **0.01–0.14** | **0.02–0.20** |
| `validation/fin_geometry.py` check G4 | 0.13–1.0 | **0.01–0.32** | **0.02–0.10** |

Neither pair matches the other, and G4's own comment attributes its box to
the same correlation. The four HX-1 surfaces (δ 0.028–0.032, γ 0.0684) sit
comfortably inside **both**, so **nothing measured today changes** and G4
still passes for the right reason. But the two boxes disagree by a factor
of 2.3 on the δ ceiling and a factor of 2 on the γ ceiling, so a candidate
surface with δ = 0.2 would be called in-range by one and *marked
extrapolation* by the other — and C11's whole point is that the
extrapolation label is a design-visible output.

`closures_hx.py` ships **report 01's box** (it is the F0 record of what was
read) and carries the disagreement in a named constant,
`MB_BOX_DISAGREEMENT`, asserted by
`test_the_manglik_bergles_validity_box_disagreement_is_declared`.

**Action for F0.D:** the Manglik-Bergles database ranges need one primary
reading to settle which is right. Until then the box is `[S]` on both
readings and the intersection (δ 0.01–0.14, γ 0.02–0.10) is the only part
that is safe under either.

### 4.4 Smaller notes on the F0 documents (no action needed, recorded)

* **F0.2 open item (2) is now closed by construction, not by reading.**
  The case file records "numeric gas properties for krypton and He-Xe 83.8"
  as `[?]` because neither NASA document prints them. `properties_hx`
  supplies them as `[M]` from kinetic theory, validated against published
  *pure-gas* data. That does **not** promote the item to `[V]` and it must
  not be recorded as such — but F0.2's own instruction ("A7 must be scored
  on Δε as published, not on a reproduction of the source's property
  values") is now executable.
* **The He-Xe conductivity band deserves a number, and it is `[M]`.**
  Mason-Saxena and Lindsay-Bromley agree to 0.05 %, which is *not*
  reassuring — they share the same φ-type structure. Both mixing rules are
  known to be least reliable for extreme mass disparity, which is exactly
  this mixture. **±20 % is declared** and the fact that the two rules agree
  bounds only the mixing-rule spread. The consistency check that does
  carry information is the end-to-end one: the resulting `h` ratio of
  ~2.0× is the right size to produce the published 0.035–0.05
  effectiveness step at NTU ≈ 10.
* **CONVENTIONS C5 lists "louvered fins use `Re_Lp`".** That is true of
  Chang & Wang (flat tube), which C12 then removes from the default path.
  The C12 default — Wang 1999, round tube — uses **`Re_Dc`**, on the fin
  collar diameter. The two conventions are consistent (C5's rule is that
  the length goes in the *name*, which `Re_Dc` obeys), but a reader taking
  C5's example literally would build the wrong Reynolds number for the
  default louvered closure. Worth one clarifying clause in C5 at the next
  amendment.

---

## 5. What could not be closed

1. **`C_loss` for laminar contractions, and the Kc/Ke chart interiors.**
   Unchanged from F0.1 §3.2 — still `[?]`, still F0.D, target Kays (1950)
   Trans. ASME 72:1067–1074. The Kc/Ke terms are **not** implemented in
   this phase; they belong to the pressure-drop assembly in the core, not
   to a side closure, and `interfaces_hx.PressureDrop` already has the
   slots for them.
2. **Zukauskas friction.** Chart-only. Jakob (1938) is substituted and
   labelled; the substitution changes the pressure drop by an amount
   nobody has measured, because the chart values are unavailable.
3. **Dow Corning 200, 2 cSt.** A placeholder until the manufacturer data
   sheet is read. Two of its numbers are the grade designation; the rest
   are `[M]`. The anchor's heat-sink liquid-side UA inherits that, and
   criterion A2 must say so.
4. **Wang plain-fin (2000) `P3` grouping** and the wavy/herringbone family.
   Neither is implemented — the plain-fin `A-HX-W1` test cannot be run
   until the correlation is transcribed, and the wavy family has no
   declared band at all. Both remain F0.D items.
5. **The He-Xe mixture conductivity is `[M]` and will stay `[M]`.** No
   open source with measured He-Xe 83.8 transport data was consulted in
   this phase. If A7 ever comes out with the right sign but the wrong
   size, this is the first thing to read.
6. **The Manglik-Bergles box disagreement of §4.3** needs a primary
   reading, not a decision.

---

## 6. Files

| File | Lines | Checks |
|---|---|---|
| `properties_hx.py` | ~880 | 35 |
| `closures_hx.py` | ~1000 | 52 |
| `test_closures_hx.py` | ~600 | 47 |
| `.github/workflows/ci.yml` | +3 steps (2d, 2e, 2f) | — |

All three modules are ASCII-only and every line is ≤ 79 columns, which is
the `ruff` line-length `pyproject.toml` sets (`ruff` itself is not
installed in this environment, so the check was done directly).
`interfaces_hx.py` is untouched and `test_phyhx.py` is still 63/63.
