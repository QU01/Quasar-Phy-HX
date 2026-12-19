# QUASAR Phy-HX — Autonomous Inverse Design of Multi-Mechanism Heat Exchangers

<p align="center">
  <img src="https://img.shields.io/badge/license-Apache%202.0-blue.svg" alt="License: Apache 2.0">
  <img src="https://img.shields.io/badge/python-%E2%89%A53.10-blue.svg" alt="Python >= 3.10">
  <img src="https://img.shields.io/badge/.NET-9-blue.svg" alt=".NET 9">
  <img src="https://img.shields.io/badge/checks-686-brightgreen.svg" alt="686 verification checks">
  <img src="https://img.shields.io/badge/phases-F0--F6%20%2B%20F8--F9-brightgreen.svg" alt="F0-F6 and F8-F9 done">
  <img src="https://img.shields.io/badge/release%20gate-blocked%20(7%20named)-orange.svg" alt="release gate blocked on 7 named items">
  <img src="https://img.shields.io/badge/F7%20flywheel-not%20built-lightgrey.svg" alt="F7 not built">
</p>

<p align="center">
  <img src="images/Recuperator.png" alt="QUASAR Phy-HX recuperator patch, built by layer 5c from a verified design" width="820">
</p>
<p align="center"><i>Microturbine recuperator built by layer 5c (C#/PicoGK) from a QUASAR Phy-HX verified design. The two fluid VOIDS are the design; this solid is what is left over. Four teardrop ports, two distributors per side, and the print supports that start on the outer tube face.</i></p>

> **A mechanism and seven to nine numbers → a verified core you can
> print.** The engineer picks a mechanism and writes between seven and
> nine numbers, and receives, on a laptop CPU and **without proposing any
> geometry whatsoever**: the physically verified feasible Pareto front,
> the recommended exchanger, the **thermal-resistance and pressure-drop
> breakdown by block**, the wall-temperature map with the critical life
> point, the versioned `phyhx-1` geometry contract, the self-contained
> HTML report, and the printable core (**STEP** and **STL**).
>
> And when the mechanism is the **recuperator**, the same module lets
> itself be driven as a subprocess by a cycle orchestrator that couples
> it to Phy-CC, Phy-CB and Phy-CT and returns the consistent operating
> point of the whole microturbine — **taking the user's spec from nine
> numbers down to five**.
>
> Documents:
> [docs/Quasar_PhyHX_Science.md](docs/Quasar_PhyHX_Science.md)
> (equations, sources, verified constants) ·
> `python validation/campaign.py` (the live acceptance campaign) ·
> `python phyhx_cli.py --info` (environment and what degrades).

---

## Why this one is different

Three things are unusual, and all three are deliberate.

**One system, many mechanisms — and that is the claim being tested.** No
sibling in the QUASAR family had this requirement. A recuperator, a
radiator, a condenser and a hypersonic precooler share one marching core,
one uncertainty model, one optimiser and **one set of constants**; only
the surface object and the fluid object change. That is criterion
**H13**, it is measured from phase F1 onwards, and if it falls the
premise falls — this would not be one system with many mechanisms, it
would be several programs sharing a README. It is green, and the evidence
is structural: a **fingerprint of 206 library constants, identical before
and after** running two mechanisms, with every calibration hook at
exactly 1.0.

**UA is the magnitude; effectiveness is a report.** At the NTU a
recuperator lives at, a **14 % error in UA moves ε by under one point**.
So the model watches UA, the uncertainty band is drawn on the **deficit**
`1−ε`, and effectiveness is derived and printed for the reader.
`guardrails_hx` refuses `j/f`, goodness factors and entropy-generation
numbers as optimisation targets **by name**, and `l1_hx` refuses
effectiveness, the LMTD F factor, the global UA and a percentage of an
outlet temperature as fidelity-window watch magnitudes — asking for one
raises instead of returning a reassuring number.

**Every number carries a traceability mark.** `[V]` verified in the
primary source, `[S]` read in a secondary source, `[M]` own estimate with
a declared band, `[?]` **not verified — forbidden as an anchor**. A
criterion whose evidence depends on a `[?]` is born **BLOCKED**, never
green: `python validation/cases.py` prints which ones and what they are
waiting on. Silence is not a pass.

---

## Pipeline

```
mechanism + 7-9 numbers
   │   phyhx_cli.py · optimizer_hx.design()          [Python, layers 1-4]
   ▼
verified design (theta + physical record + conformal band)
   │   geometry_hx.build_contract()                  [layer 5a]
   ▼
contract.json (phyhx-1) · report.html                [layer 5b]
   │                              │
   │  CadQuery                    │  HXDesigner + PicoGK
   ▼  [layer 5a]                  ▼  [layer 5c, C#/.NET 9]
cell_A.step                       hx_patch_solid.stl, _hot_void.stl,
envelope_B.step                   _cold_void.stl, _io_supports.stl
patch_C.step                      (printable, S1-S5 sealing proven)
```

Layers 1–5b are Python (core: NumPy only). Layer 5c is the C# library
**HXDesigner** (.NET 9 + [PicoGK](https://picogk.org)), and it inverts
the usual order:

<p align="center">
  <img src="images/RecuperatorInside.png" alt="The fluid voids of the same recuperator: the offset-strip channel matrix inside the core" width="760">
</p>
<p align="center"><i>The same part with the shell opened: the offset-strip channel matrix that IS the design. The wall is not modelled — it is what remains after subtracting the two voids from the envelope, so a leak between the two fluids is a topological impossibility rather than a tolerance.</i></p>

| Part | Exported file | Content |
|---|---|---|
| **Solid** | `hx_patch_solid.stl` | The derived wall: envelope minus both fluid voids |
| **Hot void** | `hx_patch_hot_void.stl` | The hot circuit, distributors and ports included |
| **Cold void** | `hx_patch_cold_void.stl` | The cold circuit, mirrored and counterflowing |
| **Print features** | `hx_patch_io_supports.stl` | Port supports and the print web |
| **Assembly** | `hx_patch.stl` | All of it in working position (inspection only) |

---

## Quickstart

The CLI is the QUASAR family entry point: colourised, flat (no
subcommands), with a wizard when it is called with no arguments — or when
it is called with flags but no mechanism.

```bash
python phyhx_cli.py                      # no arguments = guided wizard
python phyhx_cli.py --help-numbers       # the numbers each mechanism wants
python phyhx_cli.py --info               # environment, contracts, what degrades
```

```bash
# a recuperator, standalone, with the report and the printable core
python phyhx_cli.py --mechanism recuperator \
    --mdot-cold 0.78 --t-cold-in 477 --p-cold-in 4.0e5 \
    --t-hot-in 903 --p-hot-in 1.05e5 \
    --effectiveness 0.88 --dp-budget 0.04 \
    --envelope 0.62,1.25,0.70 --life-hours 60000 \
    --port-diameter-hot 0.30 --port-diameter-cold 0.16 --duct-length 0.5 \
    --report recuperator.html --contract-out phyhx-core-1.json \
    --outdir out --stl --patch 2,6,2

# the same exchanger inside the microturbine cycle: FIVE numbers
python phyhx_cli.py --mechanism recuperator --cycle c30 \
    --effectiveness 0.88 --dp-budget 0.03 \
    --envelope 0.46,0.46,0.34 --life-hours 60000 \
    --ports-out ports.json --report c30.html

# with the L1 distributed model as the expensive fidelity
python phyhx_cli.py --mechanism recuperator --quick --fidelity 1 ...
```

> **A design that does not reach its duty is an answer, not a failure.**
> The front is drawn in *deficit, pumping power and mass*, and the
> requirement is an **objective** on that front, not a constraint — so a
> feasible design is one that breaks no rule, not one that does the job.
> When the best feasible design falls short the CLI says by how much, in
> those words, and names the wall it is standing against. A 5.5 kW
> condenser in a 0.70 × 0.50 × 0.06 m box reaches 119 W/K of the 657 it
> needs, and the binding wall is the refrigerant-side Reynolds box: the
> tube-side closure has a declared validity range and the design is not
> allowed to leave it to look better.

Interface control: `--no-color` (plain text, also honours `NO_COLOR`),
`--quiet`/`-q`, `--strict` (an announced degradation becomes exit code
4 — for CI), `--json`. The styling lives in
[`cli_style.py`](cli_style.py), transplanted unchanged from Phy-CT, no
external dependencies. Full list: `python phyhx_cli.py --help`.

**Outputs in `<outdir>/`:** `report.html` (self-contained — open it in a
browser; every figure is a hand-written SVG, so matplotlib is *not*
required and neither is a network), `phyhx-core-1.json` (the `phyhx-1`
geometry contract), `ports.json` (the `phyhx-cycle-1` port contract),
plus `cell_A.step`, `envelope_B.step`, `patch_C.step` and the STLs when
asked for.

### The annular wrap: the same core, wound around the machine

A recuperated microturbine of the wrap-around kind puts the recuperator
*around* the combustor and the turbine instead of beside them. `--annulus`
stands in the `--envelope` slot (it is still the ninth number, not a
tenth) and asks for the same plate-fin counterflow core, bent into an
annulus:

```bash
# inside the cycle: bore radius, outer radius limit, length limit [m]
python phyhx_cli.py --mechanism recuperator --cycle c30 \
    --effectiveness 0.88 --dp-budget 0.03 --life-hours 60000 \
    --annulus 0.14,0.30,0.60 --outdir out

# around a real combustor and turbine: the bore is FITTED to the combustor
python phyhx_cli.py --mechanism recuperator \
    --mdot-cold 0.31 --t-cold-in 430 --p-cold-in 3.6e5 \
    --t-hot-in 886 --p-hot-in 1.05e5 \
    --effectiveness 0.85 --dp-budget 0.04 --life-hours 60000 \
    --annulus fit,0.30,0.60 \
    --wrap-combustor ../Quasar-Phy-CB/runs/x/geometry/combustor.json \
    --wrap-turbine   ../Quasar-Phy-CT/out/contract.json \
    --wrap-compressor ../Quasar-Phy-CC/out/geometry/impeller.json \
    --outdir out
```

The parting sheets are **involutes of one base circle**. An involute
family is equidistant, so the plate spacing — and with it the fin, the
hydraulic diameter and every closure — is the same at the bore and at the
rim. The stack height becomes the base circumference (`H = 2π·r_b`) and
the flow width becomes the involute arc (`W = (r_o² − r_i²)/(2·r_b)`), so
`W·H = π(r_o² − r_i²)`: the wound core has **exactly** the frontal area,
surface and metal of its flat twin. The thermal model is therefore not
re-rated; the contract carries the measured parity
(`parity_annular_vs_flat`, ~1e-5 % here, under the same 0.5 % lock as CAD
parity) and rule **R25** of the validator rejects a wound contract whose
identities do not close.

Cold air enters and leaves through two windows in the bore — front, from
the compressor; aft, straight into the combustor's air window — and the
exhaust crosses the matrix axially, aft to front. With `--wrap-*` the run
also writes `package.json` + `package.svg` (schema `phyhx-package-1`):
recuperator, combustor, turbine, compressor, collector, exhaust duct and
exhaust cap placed in one frame, with every fit and its margin.

Measured here with `--quick`. The first command gives r = 140–298 mm,
535 mm long, matched into the C30 cycle (30.0 kW at 27.1 % LHV, the five
guards held). The second, on the chain Phy-CC → Phy-CT → Phy-CB (wrap
mode) → Phy-HX for a 30 kW-class machine: bore 102.4 mm (combustor flange + 3 mm), outer
radius 277.6 mm, wound-core parity 7.4e-4 %, package 643 mm long × 555 mm
across, **42 % of that cylinder is heat-transfer matrix**, all five fits
met (`--strict` reports nothing degraded). The siblings are read through
their published JSON only.

### The mechanisms, and the one that is refused

| Mechanism | Numbers | Duty | Fluids | Status |
|---|---|---|---|---|
| **Recuperator** (Brayton microturbine) | 9 → **5 coupled** | 60–400 kW_t | air ↔ exhaust | **anchor** |
| **Automotive radiator** | 7 (+1 off-design) | 25–80 kW_t | water-glycol ↔ air | in |
| **A/C condenser** | 7 | 4–9 kW_t | refrigerant ↔ air | in |
| **Hypersonic precooler** | 8 | 1.6–400 MW_t | air ↔ helium | **L1 stress case**, no frost |
| **A/C evaporator** | 8 | 3–7 kW_t | refrigerant ↔ moist air | **REFUSED by name** |

The evaporator refusal is the product working, not a gap in it. The
wet-surface enthalpy-potential closure and its **measured** Lewis gate
exist and are green (criterion H8); what does not exist is a *boiling*
mode in the coil family of the design space, so there is no tube-side
closure for the search to call. Posing it through the condensing closure
would return a number that is wrong in a way nothing downstream could
see, so `--mechanism evaporator` prints what is missing and exits.

### Multi-fidelity: `--fidelity 1`

By default the whole search runs on the L0 marching core (0.5 ms per
point). `--fidelity 1` raises the **expensive** evaluations — the initial
Latin-hypercube sample and every acquisition batch — to the **L1
distributed model**, and trains the surrogate on the **L1−L0 residual**.
The inner NSGA-II loop stays at L0: it evaluates hundreds of points per
generation and the L1 costs **48×** an L0 evaluation.

That is the QUASAR family architecture (same as Phy-CC and Phy-CT), and
it is what makes the surrogate worth having: at L0 there is no residual
to learn, so NSGA-II simply runs on the exact physics — and the run says
so in those words rather than silently building a model of nothing.

Measured on the anchor recuperator:

| | |
|---|---|
| L1 converges | **100 %** of the design box |
| cost | **43 ms/point** against 0.9 ms at L0 |
| residual UA(L1)/UA(L0) − 1 | **−9 to −10 %** — the distributed model says the core delivers *less* conductance than the resistance network claims |
| surrogate R² across rounds | **0.35 → 0.87 → 1.00** as acquisition feeds it the region that matters |
| conformal coverage | **92.5 %** against a 90 % nominal |

**The L1 corrects the conductance and the pinch, and nothing else.** It
is handed UA and returns temperatures, so the pressure drop and the mass
are L0-exact by construction and a residual on them would be a residual
on noise. Both components are made dimensionless — `UA_L1/UA_L0 − 1` and
`(pinch_L1 − pinch_L0)/ΔT` — so **one** surrogate carries them across
specs and mechanisms, which is what H13 is about.

A design whose L1 did not converge keeps its L0 answer and is labelled
`fidelity_used: "L0"`. It still counts for the constraints and for the
verified front — it is valid physics — but it does **not** enter the
training set, because a zero residual where the L1 could not be computed
would teach the surrogate that the two layers agree exactly where nobody
checked.

---

## The cycle: Phy-CC ↔ Phy-CB ↔ Phy-CT ↔ Phy-HX

`--cycle c30` closes the recuperated microturbine on the **Capstone
C30**, the anchor application: compressor → recuperator (cold side) →
combustor → turbine → recuperator (hot side) → exhaust.

```
        fuel
         │
  ┌────┐ ▼ ┌────┐      ┌────┐
 1┤ CC ├─3─┤ CB ├──4───┤ CT ├──6──┐
  └─┬──┘   └────┘      └─┬──┘     │
    │2                   │        │
    │     ┌──────────────┴────────┘
    └────►│ Phy-HX  cold 2→3 · hot 6→7 ├──7──► exhaust
          └───────────────────────────┘
```

It is a **fixed point, not a chain**, and the three feedbacks are all
physical: the hot-side pressure drop raises the turbine's back pressure
and lowers its expansion ratio; the cold-side outlet temperature sets how
much fuel reaches T₀₄, which sets the fuel-air ratio, which sets both the
hot mass flow *and* the hot c_p; and the cold-side drop spends the
combustor's own budget.

**Measured on the C30**, against what Capstone and the EPA publish:

| Quantity | Model | Published | Δ | Mark |
|---|---|---|---|---|
| Electrical efficiency, LHV | **27.13 %** | 26.0 % | **+1.13 pts** | `[V]` data sheet |
| Electrical power | 30.00 kW | 30 kW | — | closure of the fuel control |
| Recuperator mass | **27.7 kg** | ~29.5 kg | −6.1 % | `[S]`, **the loop never saw this number** |
| Exhaust T₀₇ | 528.9 K | 548.2 K | −19.3 K | `[V]` data sheet, 275 °C |
| Turbine exit T₀₆ | 806.8 K | 922 K | **−115.2 K** | `[V]` EPA, *class* value |

It converges in **5 iterations**, the energy balance closes to **0.0
exactly**, and all five mandatory guards hold. The mass is the number
worth reading: the core is sized to the conductance the published
temperatures *imply*, so landing within 6 % of a mass the model was never
told is the only kind of agreement worth printing.

**Station 6 misses, and the tool says where the excess sits.** A
reconciliation diagnostic is allowed to move exactly three inputs — the
two isentropic efficiencies and the pressure ratio, all of which the
research reports already marked `[S]` or `[M]` — and **the exchanger is
not on the list**; asking for it by name raises. Two of the three land
station 6 *while keeping the efficiency criterion green*: η_is,turbine =
**0.768** or PR = **2.79**. The published set over-determines the machine
and the residual is on the cycle inputs, not on the heat exchanger.

**And the spec shrinks, measurably.** Coupled, Phy-CC and Phy-CT write
five of the nine numbers, and the CLI **refuses** to let you write them
too — two definitions of station 2 is the canonical bug of this family
and the answer is to make the second impossible, not to pick one. That
refusal is exercised flag by flag, and it is criterion **H11**.

---

## How to create a STEP (CAD solid)

```bash
pip install cadquery                     # optional dependency
python phyhx_cli.py --mechanism recuperator ... --step --outdir runs/geo
```

Three levels of detail come out, and the split is not a convenience:

| File | LOD | What it is |
|---|---|---|
| `cell_A.step` | A | One unit cell, exact |
| `envelope_B.step` | B | The core envelope plus the pattern that fills it |
| `patch_C.step` | C | A 3×3×3 inspection patch, instantiated for real |

**The full core is never emitted as a B-rep, and that is a rule, not a
limitation.** A 0.25 m³ recuperator at this fin pitch is on the order of
10⁵ unit cells; `geometry_hx` refuses a patch above its declared ceiling
with the arithmetic rather than running the machine out of memory. What
travels is the contract plus the pattern — LOD-B — and layer 5c
instantiates whatever window you ask for.

### And the printable STLs (layer 5c)

```bash
dotnet build HXDesigner/HXDesigner.sln         # once
python phyhx_cli.py --mechanism recuperator ... --stl --voxel 0.1 --patch 2,6,2
```

Requires .NET 9. Without it the CLI degrades with the exact command you
are missing and the contract still carries the whole geometry.

> **The voxel has a ceiling, not a preference.** An inter-fluid wall must
> span at least two voxels, so the coarsest legal voxel is `plate / 2` of
> that design — and the plate thickness is a *family constant*, so an
> illegal `--voxel` is refused **before the search**, not diagnosed after
> it. A coarser voxel does not produce a rougher part; it produces a part
> whose walls are not there. The first smoke run of phase F6 asked for
> 0.3 mm against 0.2 mm plates and read back six phantom components and
> 3.5 cm³ of phantom trapped powder.

The 5c gates — the S1–S5 sealing suite, the pattern parity and the
interference check — run separately:

```bash
python validation/run_f6_gate.py               # the full suite
python validation/run_f6_gate.py --profile-only # no PicoGK runtime needed
```

### The five sealing checks

| Check | What it proves | How it fails |
|---|---|---|
| **S1** | SDF separation between the two fluids | overlap in voxels |
| **S2** | Connected components of the complement — *the check of record* | `hot and cold MERGED (leak)`, orphan ports, blind channels |
| **S3** | Wall thickness by offset bisection | thinnest feature below the rule |
| **S4** | Closed cavities | a void with no path to a port |
| **S5** | Directional depowdering by morphological opening | powder that cannot leave |

All three negative tests bite: a drilled plate → `MERGED`; a box clip →
`hot OPEN TO OUTSIDE`; and the 3-strip variant → **10 S5 pockets**, which
is the phase's real finding — in a printed offset-strip core the powder
of the interior strips can only leave through the `p/2 − t` overlap
windows, **0.76 mm on the real recuperator against a 1.0 mm practical
floor**.

---

## When there is no feasible design

A spec with no solution is an **answer**. The CLI prints the walls the
returned design is standing against, ranked, with the margin of each:

```
--- The walls this answer is standing against ----------------------------------
  gC_envelope_height           g =  -0.00028  <- tightest
  gC_envelope_width            g =  -0.07809
  gA_pinch                     g =  -0.09118
  gC_dp_hot_budget             g =  -0.13729
  gC_envelope_length           g =  -0.48349
  g <= 0 is feasible. The one at the top is what stopped the design getting better;
  box checks that are comfortably satisfied are not listed - a satisfied box is not a wall.
```

That last line is a defect the table caught the day it existed: the `gA_`
box constraints report "inside, with margin" as a number of order 1e−6,
so ranking on magnitude put a comfortably satisfied box above the
envelope that actually stopped the design. A satisfied box is not a wall.

---

## Validation

Phy-HX is validated against **five published machines** plus a
user-supplied surface mode, with the reports read and their tables
transcribed. The dataset publishes **3 075 quantities** with a SHA-256
manifest and the page citation of every number.

| Case | Source | Role |
|---|---|---|
| **HX-1** | NASA CR-120816 + TM X-52844 | **Anchor**: the Brayton Heat Exchanger Unit — plate-fin counterflow recuperator with its pressure-drop breakdown *by block* and a krypton / He-Xe fluid swap on the same hardware |
| **HX-2** | NASA MEMO 4-30-59E (Gedeon, 1959) | Sodium-to-air finned tube bank, raw points — the published counter-example where a generic correlation fails |
| **HX-3** | NISTIR 3959 (+ 3941, 3965) | Rectangular channels with high-pressure helium, plus tubular and pin-fin siblings: **three geometries, one rig, one protocol** |
| **HX-4** | NASA CR-1150 | The only located report with axial-conduction tests |
| **HX-5** | NASA CR-135158 | Finned tubular core at 1140 K — the hot end and the thermal-structural coupling |
| **HX-6** | user-supplied | Not a case but a **mode**: any Kays & London surface S1…S6 |

```bash
python validation/campaign.py            # the acceptance campaign, scored
python validation/cases.py               # what is BLOCKED and what it waits on
python test_phyhx.py                     # 179 verification tests
python validation/run_f5_gate.py         # the L1 gate
python validation/run_f8_gate.py         # the product + cycle gate (58 checks)
python validation/scoring.py             # A3-A9, scored against the data
python validation/fuzz.py -n 500         # degenerate theta, typed failure
python validation/run_f9_gate.py         # the v0.1 RELEASE gate
```

### The criteria

**F0–F6, F8 and F9 are done; F7 (the L2/L3 CFD flywheel) is not built.**
All twenty-five criteria are now enumerated and scored, and the v0.1
release gate **blocks on seven named items** — see *Current status* below.

| | Criterion | What it measures | Result |
|---|---|---|---|
| 🟡 | **A1** | j and f at surface level | the bar is Wang/Chang's 88.6 % within ±15 %; the HX-3 specimen sits below every smooth-duct correlation and its own report says so |
| 🟡 | **A2** | UA at the design point | `UA_meas/UA_model` against the anchor's own 0.86 |
| 🟡 | **A3** | UA across the 6.6× flow sweep | **drift 9.0 pts (bar 10) and ONE sign throughout** — both structural halves pass; RMS 24.4 % against a 12 % bar |
| 🟡 | **A4** | pressure drop per side | **design point +2.7 %** (bar 20 %); map RMS 19.3 %, **shape correlation 0.9944** — the slope of f(Re), not its level |
| 🟡 | **A5** | ΔP breakdown by block | core **−2.6 %**; four of five blocks **NOT COMPUTABLE** from published geometry, each with its reason |
| ℹ️ | **A6** | effectiveness as a report | subordinate by construction: it may not approve while A2 or A3 are amber |
| 🟢 | **A7** | sensitivity to the working fluid | **+0.0285 vs +0.035** and **+0.0372 vs +0.050**, both signs right, growing with pressure — **no coefficient touched** |
| 🟡 | **A8** | axial conduction and maldistribution | axial UA penalty **7.13 % vs the 8 % the BHXU's own designers applied**; maldistribution scored on sign and trend only |
| 🟡 | **A9** | zero recalibration across families | **fingerprint identical**, ΔP RMS 19.3 % inside its 20 % bar; UA RMS 24.4 % is A2's residual from a third angle |
| 🟢 | **A10** | family structural invariants | L0 **0.067 ms**, L1 0.013 s, 686 checks, bit-reproducible, **26/26 broken contracts rejected** |
| 🟢 | **H3** | energy balance, all mechanisms | worst closure **3.1e−15** |
| 🟡 | **H7** | R134a → R1234yf with one set of constants | AMBER — 3 of 5 published observables are reachable by a coil model at all |
| 🟢 | **H8** | the wet-surface gate | a failed gate produces **declared** dry mode, never a silent wet number |
| 🟢 | **H9** | the precooler stress mode | ε = 0.9984 at L1, residual 1.2e−16, watched by **power and outlet temperature** |
| 🟡 | **H10** | cycle coupling | **+1.13 pts** on the C30's 26 % LHV, 5 iterations — AMBER because three of the four station models are declared reference stand-ins, not the sibling repositories |
| 🟢 | **H11** | spec reduction under coupling | 9 → **5**, and all five second definitions refused by name |
| 🟢 | **H13** | **zero recalibration across mechanisms** | 206 constants, identical fingerprint, every hook at 1.0 |
| 🟢 | **H14** | structural invariants at the release | **2 008 degenerate points** — LHS(500), every corner of both boxes, perturbations of feasible designs — all with finite `g` or a typed refusal |
| ⬜ | **H1, H4, H5, H6, H12** | ε of a commercial recuperator; radiator duty; coil capacity; the surface bank | **BLOCKED**: no data. Each names what it waits on |

**H13 is the one that matters most**, because it is the premise. Two
mechanisms run on one core with one set of constants and the constant
fingerprint does not move. It does *not* claim the residuals are small —
that is A1's and A2's job, and they own their size — it claims the
residuals were obtained **without tuning**, and the residuals point in
opposite directions (+28.3 % on UA against −29.0 % on f) with different
documented causes, so no single factor could have produced both.

### Current status: seven honest failures

```bash
python validation/run_f9_gate.py
```

The v0.1 rule, transcribed and not softened: **every A and H criterion
green, or amber with a NAMED cause; and A5, A9 and H13 admit no amber.**
A criterion with no measurement behind it is BLOCKED, and BLOCKED is not
met — silence is not a pass.

**The gate does not pass, and this section is the reason it does not.**
Seven items stand between here and v0.1. None of them is a rough edge, a
polish task or a known-issues list: each is a place where this project
tried to measure something and could not, and says so. They are listed
first, in full, and before anything else the tool does — because a
release note that leads with what works and buries what does not is a
sales page.

---

#### 1. A5 — the pressure-drop breakdown cannot be closed with what the source publishes

**The failure.** Criterion A5 exists because 41.1 % of the anchor's
pressure drop is *outside* its core: a model that only checks the total
can hit 4.11 % with a 3.5 % core and compensating manifolds and be wrong
in both. To check that, the five published blocks have to be computed
separately. **Four of them cannot be.**

The end sections publish a height and a "ratio" whose definition the
report never states, and the flow path through the wedge that turns the
stream from cross to counter is not described at all. The heat sink
publishes its gas flow length and its sandwich count but **not the width
of the face the gas enters** — the 20 in that is printed is the *liquid*
flow length per pass, a different dimension. The manifolds and the ducts
are taken by CR-120816 Appendix A as *"fixed multiples of the pertinent
velocity head"*, and neither the multiple nor any area appears anywhere
in either document.

**Why it is not fixed.** Each of the four has exactly one free parameter
and one target. Each would land. Four blocks that agree because they
were fitted to agree is precisely the compensation A5 was written to
forbid, so the model refuses to produce them and reports NOT COMPUTABLE
with the reason instead. What is computed is the one block whose flow
path is fully printed — the core — and it lands at **−2.6 %**.

**What would clear it.** Duct and manifold areas for the BHXU, or a
second machine that publishes a complete breakdown.

---

#### 2. A9 — one set of constants travels across families, but a 24 % residual travels with it

**The failure.** A9 has two halves. The zero-recalibration half is
**green**: a fingerprint of the constant library, identical before and
after both geometric families run, with every calibration hook at
exactly 1.0. The accuracy half is not: RMS UA is **24.4 %** against a
12 % bar. The pressure drop passes at 19.3 % against 20 %.

**Why it is not fixed.** This is the same defect as A2 and A3 seen from
a third angle, and naming it once is more honest than reporting it three
times as if it were three problems. The offset-strip closure was fitted
on air and water (Pr ≥ 0.7); the anchor runs on helium-xenon at
**Pr ≈ 0.23**, so the Colburn grouping `Pr^(−2/3)` is being evaluated
three times below the range it was fitted over. The Prandtl treatment
alone spans a ratio bracket that *contains* the anchor's own 0.86.

**Why it is not patched.** A single coefficient would close all three
criteria at once, and that is exactly what would make them meaningless —
the criteria exist to detect a model that was tuned to pass them. The
hooks are still 1.0.

**What would clear it.** Low-Prandtl `j` data for offset-strip surfaces.
Not a constant.

---

#### 3. H1 — the effectiveness of a commercial recuperator is not published, anywhere

**The failure.** H1 asks for the recuperator's effectiveness at the
design point within 3.5 points. No manufacturer publishes it. The only
reference available is a reconstruction: an `[M]` estimate resting on a
pressure ratio that is `[S]` with a `[?]` on it, whose own band is ±3.5
points — as wide as the criterion it would be judged against.

**Why it is not fixed.** A criterion whose evidence depends on a `[?]`
is born BLOCKED by the project's own rule. Scoring the model against a
number that is itself an estimate would produce agreement between two
guesses and call it validation.

**What exists instead.** H1b, the backup bar, which was written for
exactly this situation: the exhaust temperature **is** published
(275 °C), and the cycle reproduces it to −19.3 K against a 15 K bar.
Amber, with its cause named.

---

#### 4 and 5. H4 and H5 — the radiator has no measured duty to be judged against

**The failure.** H4 and H5 ask for the radiator's rejected heat at the
design point and over a 2–10 m/s ram-air sweep. Case HX-8 is registered
for exactly this and **its data file does not exist**: the core test
report was never located.

**Why it is not fixed.** The radiator mechanism runs, produces designs
and reports its shortfalls. What it has never been is *checked against a
measurement*. Reporting it as working on the strength of the model
agreeing with itself is the failure mode this whole project is built
against.

**What would clear it.** The core test report for an automotive
radiator, transcribed like the other five.

---

#### 6. H6 — the coil capacities are unmeasured, and the reference tools were not run

**The failure.** H6 asks for condenser and evaporator capacity within
10 %. Case HX-7 is registered and **has no data file**. The obvious
substitutes, EVAP-COND and HPDM, are third-party binaries **this project
has not executed**.

**Why it is not fixed.** Citing a tool's published output without having
run it would be a secondary source presented as a measurement. And the
evaporator has a second, independent problem: the coil family of the
design space has no *boiling* mode, so the product refuses that
mechanism by name rather than posing it through the condensing closure.

**What would clear it.** A coil bench, or running the binaries and
declaring exactly what was run.

---

#### 7. H12 — the surface bank the criterion names has not been transcribed

**The failure.** H12 asks for one set of constants across at least four
geometries of the Chang-Wang / Manglik-Bergles bank. The bank's
per-surface `j` and `f` tables are **not in the dataset**.

**Why it is not fixed.** What *is* transcribed is three geometries on
one rig with one protocol (HX-3), and those are scored — by A9. Claiming
a fourth geometry from a bank whose tables the project has not read would
be a claim wearing the clothes of a measurement.

**What would clear it.** Transcribe the bank, with the same page
citations and QA checks as the other five cases.

---

**None of these is a surprise, and that is the point.** Every one was
found by the release gate running the project's own rule against the
project's own evidence, and every one is printed by
`python validation/run_f9_gate.py` with the same words. The decision they
each ask for is the same: close it, or ship v0.1 with it declared here.

### Declared limits


Being explicit about what the numbers do **not** cover is part of the
method, not a disclaimer.

- **No frost model.** Frosting is not a correction to a steady design; it
  is a *dynamic* failure mode. The ATREX programme measured the passage
  blocked in **60 seconds**, and a steady design cannot see that.
- **No transients.** A recuperator's thermal inertia is a project of its
  own.
- **No two-phase maldistribution.** The header network resolves the
  single-phase split as a *consequence* of the geometry; the two-phase
  split is a flow-pattern phenomenon a 1-D balance cannot see, and it is
  declared uncertainty rather than modelled.
- **The area of a folded fin has two conventions and they differ by
  9–12 %.** The real folded surface exceeds the Kays & London catalogue
  formula, **and the gap grows as the voxel refines**, so it is genuine
  surface and not staircase error. The j/f data were measured *against
  the catalogue area*, so the thermal model keeps it; layer 5c builds the
  folded fin (that is what gets printed) and **declares the convention
  gap** instead of hiding it under either number. Hard parity lives on
  the volume: **+1.07 %** on the interior window.
- **The L2/L3 flywheel (F7) is not built.** `--hifi-pairs` is accepted,
  **ignored, and announced**; `--strict` refuses to finish on it. No pair
  is fabricated.
- **The fuel-air ratio the research reports carry for the C30 is twice
  what the data sheet's own arithmetic gives.** The reports state 0.016
  `[M]`; 457 MJ/h HHV at 0.31 kg/s, taken at the 0.9 LHV/HHV ratio the
  EPA table's own note declares, gives **0.0079**. The `[M]` is not
  derivable from the numbers it cites. The model uses the data sheet.
- **Life at the creep table's ceiling is a bound, not a number.** When
  the plate stress falls far below anything the table was measured at,
  the report prints `>= 1e6 h` and says why.
- **The annular wrap is an isometry of the core, and nothing more.** It
  proves the wound matrix is the flat one; it does not resolve what the
  winding adds. Not modelled: the loss of the front duct, of the
  collector into the nozzle ring and of the exhaust cap; thermal growth
  between the hot bore and the cold shell; the heat that crosses from the
  combustor casing into the bore; shaft and bearings. The bore windows
  are charged to the budgets as a flat 5 % + 5 % of the length and of the
  pressure drop before the search (convention P9), with a floor of
  0.35·W on the window `[M]`; the minimum bend radius is four plate
  pitches `[M]`; the compressor diffuser exit is taken at 1.15·R2 and
  the back-to-back gap at 0.60·r4 `[M]`. `annulus_sheets_C.stl` and
  `annulus_patch_C.stl` are LOD-C **inspection** meshes of the wound
  sheets: `--stl` (layer 5c) still builds the flat patch, the CadQuery
  route has no annular solid, and neither C# layer was run here.
- **Real-gas effects are outside the property fits**, and the precooler
  is carried as an L1 stress case with partial validation.

---

## Module map

| Module | Layer | Role |
|---|---|---|
| [`physics_hx.py`](physics_hx.py) | 1 | The marching core: segment ε-NTU assembly, the resistance network, the axial-conduction parameter and the pressure-drop terms. |
| [`closures_hx.py`](closures_hx.py) | 1 | Surface closures with their **declared validity ranges** — Manglik–Bergles offset-strip, Wang louvered fin, Gnielinski, Chen/Shah two-phase. A closure asked to run outside its range says so. |
| [`properties_hx.py`](properties_hx.py) | 1 | Air, combustion products, the noble-gas mixtures, water-glycol and the refrigerants, from NASA Glenn polynomials and Chapman–Enskog kinetic theory. |
| [`wet_surface_hx.py`](wet_surface_hx.py) | 1 | The enthalpy-potential closure and its **measured** Lewis gate: outside the band it declares dry mode with the reason. |
| [`l1_hx.py`](l1_hx.py) | 1 (L1) | The distributed model: block-tridiagonal Newton, **never shooting** — in counterflow the shooting mode grows like `exp(NTU(1−C*))`. Plus the exact crossflow sweep and the L0↔L1 window. |
| [`l1_network_hx.py`](l1_network_hx.py) | 1 (L1) | Circuits, headers and the two-phase march in `(p, h)` — never `(p, T)`. Maldistribution as a *consequence* of the header geometry, not a fudge factor. |
| [`structures_hx.py`](structures_hx.py) | 1s | Plate bending over the fin pitch (the relation ASME VIII has no rule for), creep to 1 % strain with the criterion attached, oxidative thinning, and the **rupture-transplant detectors**. |
| [`uncertainty_hx.py`](uncertainty_hx.py) | 1u | The frozen correlation-band table and how a band propagates to UA and to the deficit. |
| [`design_space_hx.py`](design_space_hx.py) | 1–2 | Families as plugins, the one sizing problem they are all posed, the objectives, `g(θ)`, the shared embedding, and the **L1 fidelity path with its residual**. |
| [`optimizer_hx.py`](optimizer_hx.py) | 2–4 | Deep ensemble, **Mondrian conformal** calibration, NSGA-II with Deb's constrained dominance, batch acquisition, and the orchestrator `design()`. |
| [`guardrails_hx.py`](guardrails_hx.py) | 4 | The four panels as data. Forbidden as objectives **by name**. |
| [`geometry_hx.py`](geometry_hx.py) | 5a | LOD A/B/C, the pattern lock, CAD parity and the CadQuery route. |
| [`annular_hx.py`](annular_hx.py) | 5a | The involute wrap: one flat counterflow core bent into an annulus with its area, surface and metal intact; the three annular constraints, the bore windows, the measured parity and the LOD-C meshes. |
| [`package_hx.py`](package_hx.py) | seam | The `phyhx-package-1` stack: reads the published combustor, turbine and compressor documents and places everything in one machine frame, with fits, margins and the list of what is not resolved. |
| [`contract_hx.py`](contract_hx.py) | 5a | The `phyhx-1` validator — no dependencies, and 26 broken contracts it must reject. |
| [`cycle_match.py`](cycle_match.py) | seam | The recuperated microturbine matched by damped Gauss–Seidel, the `phyhx-cycle-1` port contract, and the five mandatory guards. |
| [`report_hx.py`](report_hx.py) | 5b | The self-contained HTML report. Every figure is a hand-written SVG: a figure cannot fail because a dependency is missing. |
| [`HXDesigner/`](HXDesigner) | 5c | C# + PicoGK: the fluid voids are the design, the wall is derived, and S1–S5 prove the seal. |
| [`phyhx_cli.py`](phyhx_cli.py) | product | Flat end-to-end CLI: mechanism → front → geometry → report → STEP/STL, and the cycle seam. |
| [`cli_style.py`](cli_style.py) | product | The QUASAR family terminal style, transplanted from Phy-CT. |
| [`test_phyhx.py`](test_phyhx.py) | VV&UQ | 179 verification tests. |
| [`validation/scoring.py`](validation/scoring.py) | VV&UQ | One rating function, six criteria: the A3–A9 scoring against the transcribed operating points. |
| [`validation/fuzz.py`](validation/fuzz.py) | VV&UQ | Degenerate θ over three populations. A point passes if it rates with finite `g` **or** refuses with a typed failure — not if it merely fails to crash. |
| [`validation/`](validation) | VV&UQ | Dataset with SHA-256 manifest, the case registry, the acceptance campaign and the phase gates F3–F9. |

---

## Python API

```python
import design_space_hx as ds
import optimizer_hx as op

spec = ds.recuperator_spec()                  # or build your own SizingSpec
out = op.design(ds.PlateFinOSF(), spec, fidelity=1,
                n_init=60, rounds=2, batch_size=10,
                pop=30, generations=12)
best = min(out["front"], key=lambda i: i.f[0])
best.rec["ua"], best.rec["deficit"], best.rec["fidelity_used"]
```

The cycle seam, which never imports a sibling:

```python
import cycle_match as cm

result = cm.run_c30()                          # the anchor microturbine
doc = cm.emit(result)                          # a phyhx-cycle-1 document
assert cm.validate(doc) == []                  # or it is not handed on
result.performance["eta_electric_LHV"]         # 0.2713
cm.contrast(result)["recuperator_mass_kg"]     # 27.7 kg vs a cited 29.5
```

---

## Project structure

```
Phy-HX/
├── README.md                       (this file)
├── docs/Quasar_PhyHX_Science.md    equations, sources, verified constants
├── docs/CONVENTIONS.md             the frozen rules, and why each exists
├── images/                         hero renders (layer 5c output)
│
├── physics_hx.py                   layer 1    the marching core
├── closures_hx.py                  layer 1    surfaces, with validity ranges
├── properties_hx.py                layer 1    fluids, from primary polynomials
├── twophase_hx.py                  layer 1    two-phase closures and maps
├── zones_hx.py                     layer 1    zone boundaries, inserted
├── wet_surface_hx.py               layer 1    enthalpy potential + Lewis gate
├── refrigerants_hx.py              layer 1    R134a, R1234yf and the drop-in set
├── l1_hx.py                        layer 1    L1 distributed, three assemblers
├── l1_network_hx.py                layer 1    circuits, headers, (p,h) march
├── structures_hx.py                layer 1s   plate, creep, oxidation, margins
├── uncertainty_hx.py               layer 1u   the frozen band table
├── design_space_hx.py              layers 1-2 families, objectives, g, embedding
├── optimizer_hx.py                 layers 2-4 ensemble + conformal + design()
├── guardrails_hx.py                layer 4    panels, forbidden as objectives
├── geometry_hx.py                  layer 5a   contract, LOD A/B/C, STEP
├── contract_hx.py                  layer 5a   phyhx-1 validator
├── annular_hx.py                   layer 5a   the involute wrap (annular core)
├── package_hx.py                   seam       phyhx-package-1 machine stack
├── cycle_match.py                  seam       the microturbine fixed point
├── report_hx.py                    layer 5b   self-contained HTML report
├── phyhx_cli.py                    product    flat end-to-end CLI
├── cli_style.py                    product    QUASAR family terminal style
├── test_phyhx.py                   VV&UQ      179 tests
│
├── HXDesigner.sln
├── HXDesigner/src/HXDesigner/      layer 5c   C# + PicoGK library
├── HXDesigner/HXDesigner.Example/  layer 5c   contract.json -> STL runner
│
├── validation/
│   ├── campaign.py                 the acceptance campaign, scored
│   ├── cases.py                    case registry + blocked-criteria report
│   ├── build_dataset.py            manifest, SHA-256 integrity, mark census
│   ├── run_anchor.py               HX-1 end to end
│   ├── run_f3_gate.py … run_f9_gate.py   the phase gates + the release gate
│   ├── scoring.py                  A3-A9, one rating function
│   ├── fuzz.py                     degenerate theta, typed failure
│   ├── am_case.py                  the AM case + the x3 development scale
│   ├── units.py                    US customary -> SI, 43 checks of its own
│   ├── data/                       the transcribed cases + MANIFEST.json
│   └── sources/                    the reports (public domain, see its README)
│
```

---

## License

Apache 2.0. The NASA and NIST reports under `validation/sources/` are US
Government works in the public domain; each case file names its source.
