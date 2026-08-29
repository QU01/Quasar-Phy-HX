---
tags: [quasar, phy-hx, science, heat-exchangers, recuperator, compact-surfaces, offset-strip-fin, eps-ntu, two-phase, nasa, nist, validation]
created: 2026-08-29
related: [[Quasar_PhyCT_Science]], [[Quasar_PhyCC_Science]], [[Quasar_PhyAT_Science]]
status: Technical Document v1.0
author: Quasar Solutions Lab
---

# 🔬 QUASAR Phy-HX — Scientific Foundations
## The physics behind the multi-mechanism heat-exchanger model, and nothing else

> This document is the technical companion to [../README.md](../README.md).
> Where the README explains *what* the tool does, this one gives the
> *why*: the equations of the physical core, the closure chain, the
> distributed formulation, the cycle seam, and the source of every
> constant.
>
> **Admission rule.** To appear in this document a number must satisfy
> two conditions: (a) the source has been opened and read, and (b) the
> citation is literal or directly checkable in it. Everything else lives
> in the code with its `[S]`, `[M]` or `[?]` mark and is **not**
> reproduced here — §11 lists what was deliberately left out and why.
>
> Marks used across the repo: `[V]` verified in the primary source ·
> `[S]` secondary source read · `[M]` own estimate with a declared band ·
> `[?]` **not verified, forbidden as an anchor**. A criterion whose
> evidence depends on a `[?]` is born **BLOCKED**, never green:
> `python validation/cases.py` prints which ones and what they wait on.

---

## Table of Contents

1. [What the Literature Demonstrates Is Achievable](#1)
2. [The Marching Core](#2)
3. [The Closure Chain — the Verified Constants](#3)
4. [Where the Pressure Actually Goes](#4)
5. [Fluid Sensitivity: the Test the Model Cannot Fake](#5)
6. [Axial Conduction and Maldistribution](#6)
7. [The Wet Surface Has a Measured Gate](#7)
8. [The L1 Distributed Model](#8)
9. [Structures](#9)
10. [The Anchor Application and the Cycle](#10)
11. [What This Document Does *Not* Contain, and Why](#11)
12. [Validation: the Five Machines](#12)
13. [How to Check All of This](#13)

---

<a name="1"></a>
## 1. What the Literature Demonstrates Is Achievable

The single most important number in this project is not a correlation
coefficient. It is the accuracy an industrial programme actually reached
when it designed a compact recuperator and then measured it.

| Quantity | Value | Source `[V]` |
|---|---|---|
| $UA_{test}/UA_{predicted}$ at the design point | **0.86** | NASA CR-120816, the Brayton Heat Exchanger Unit |
| the same ratio across a **6.4× flow sweep** | **0.83 → 0.90**, one sign throughout | CR-120816 |
| $j$ and $f$, points within ±15 % | **88.6 %** and **85.1 %**, mean deviations 7.51 and 8.31 % | Wang / Chang, louvered-fin correlations |
| pressure drop with the surface's OWN measured $f$ | **< 10 %** | NISTIR 3959 |
| pressure drop, dense liquid, industrial prediction | **+100 %** | CR-120816 |

Two consequences that the whole acceptance campaign is built on:

1. **±5 % is not a target, it is a fantasy.** The programme that designed
   the hardware, with the drawings in front of it, landed at −14 %. A
   model that claims better than that on a machine it did not build is
   claiming something the literature does not demonstrate. The bar of
   criterion A2 is therefore ±15 %, and it is *the source's own number*.
2. **A bias that does not change sign is evidence; one that does is two
   errors cancelling.** The 83 → 90 % drift keeps one sign over the whole
   sweep, and criterion A3 requires the same of this model.

---

<a name="2"></a>
## 2. The Marching Core

### 2.1 UA is the magnitude; effectiveness is a report

The exchanger is rated by marching segments, and the primary output is
the conductance. Effectiveness is **derived**, and the reason is
arithmetic:

$$\varepsilon(NTU, C^*) \quad\text{with}\quad
\left.\frac{\partial \varepsilon}{\partial \ln UA}\right|_{NTU=16} \approx 0.06$$

At the NTU a recuperator lives at, a **14 % error in UA moves ε by 0.89
points** `[V]`. Effectiveness therefore cannot discriminate between a
correct model and a 14 %-biased one, so:

- the model watches **UA**;
- the uncertainty band is drawn on the **deficit** $1-\varepsilon$, never
  on $\varepsilon$;
- criterion A6, which scores ε, is **subordinate**: it may not be
  reported green while A2 or A3 are red or amber, and the campaign
  enforces that mechanically.

### 2.2 The energy balance is an identity, not a result

$$\dot Q_{hot} = \dot Q_{cold} \quad\text{to}\quad <10^{-10}\ \text{relative}$$

Verified inside every module, published in every contract, asserted as a
test. Worst measured closure across the mechanisms: **3.1 × 10⁻¹⁵**. An
exchanger that does not close this is wrong, and no correlation fixes it.
It is criterion **H3**, and it is verification rather than validation: if
it does not hold, nothing downstream means anything.

### 2.3 The resistance network

$$\frac{1}{UA} = \frac{1}{\eta_{o,h}\,h_h A_h} + R_{wall}
+ \frac{1}{\eta_{o,c}\,h_c A_c}$$

with the surface efficiency from the straight-fin solution,

$$\eta_f = \frac{\tanh(mL)}{mL}, \qquad
m = \sqrt{\frac{2h}{k_f t_f}}, \qquad
\eta_o = 1 - \frac{A_f}{A}\,(1-\eta_f)$$

The **split** is published beside UA on every report, because it decides
which correlation the answer is hostage to: a design whose resistance
sits 80 % on one film inherits that film's declared band almost
undiluted, and $r^\ast = \min/\max$ of the two film resistances is the
number that says so.

### 2.4 The compactness identity

$$D_h = \frac{4\sigma}{\beta}$$

This is an **identity**, not a correlation, and the compactness nomogram
of `guardrails_hx` is a plot of it. The iso-σ lines carry no fitted
content whatsoever — which is exactly why the panel is a *guardrail* and
not an axis. Optimising on it is forbidden by name.

---

<a name="3"></a>
## 3. The Closure Chain — the Verified Constants

| Block | Closure | Declared range | Source |
|---|---|---|---|
| Offset-strip fin, $j$ and $f$ | **Manglik & Bergles (1995)** | the correlation's own $Re$ box, enforced | `[V]` |
| Louvered fin, air side | **Wang (1999)** / **Chang & Wang** | 88.6 % / 85.1 % within ±15 % | `[V]` |
| Single-phase turbulent | **Gnielinski** | $Re > 2300$ | `[V]` |
| Flow boiling | **Chen** superposition / **Shah** | pattern map declared | `[S]` |
| Condensation | **Shah**, pattern-blended | $x$ window declared | `[S]` |
| Two-phase pressure drop | **Müller-Steinhagen & Heck** | exact at both ends by construction | `[V]` |
| Axial conduction | $\lambda = k A_w/(L\,C_{min})$ | **Kays & London** | `[V]` |
| Fin surface area | $2(s\ell + h\ell + t h) + t s$ | **Kays & London** catalogue convention | `[V]` |

**Every closure carries its validity range and refuses to leave it.** The
`in_range` flag travels with each side's result, appears in the run
report, and enters `g(θ)` as a constraint — so a design cannot buy
performance by walking a correlation off the end of its data. On the
5.5 kW condenser that constraint is precisely what binds.

### 3.1 The Colburn factor is a definition, and it is stored as one

$$j \equiv \frac{h\,Pr^{2/3}}{G\,c_p}$$

stored **per side** at evaluation time, so that $j/f$ in the shared
embedding is the London area goodness factor and not a proxy
reconstructed later from whatever survived into the record. Report 04's
leak, avoided by construction.

### 3.2 One set of constants, four mechanisms — the fingerprint

Criterion **H13** is the premise of the project, and its evidence is
structural rather than a claim about residuals. The check computes a
**fingerprint of 206 library constants** before and after running two
mechanisms on one core:

- the fingerprint is **identical**;
- every calibration hook is **exactly 1.0**;
- and the residuals point in **opposite directions** — +28.3 % on UA
  against −29.0 % on $f$ — with different documented causes, so no single
  factor could have produced both.

H13 does not claim the residuals are small. That is A1's and A2's job,
and they own their size. It claims they were obtained **without tuning**,
and a fingerprint is how you prove that rather than assert it.

---

<a name="4"></a>
## 4. Where the Pressure Actually Goes

**CR-120816, Table 6** `[V]` — the BHXU's own breakdown of its 4.11 %
total:

| Block | Share of $P$ |
|---|---|
| core | 1.86 % |
| end sections | 0.77 % |
| heat sink | 0.56 % |
| manifolds | 0.38 % |
| ducts | 0.54 % |

**41.1 % of the pressure drop is not core friction.** This single number
is why:

- the run report leads with the **breakdown by block** and not with a
  total;
- criterion **A5** scores the blocks separately, with each block within
  ±40 % and no block below 0.05 % absolute — a model can hit 4.11 % with
  a 3.5 % core and no manifolds, and be wrong in both;
- the pressure drop is stored as **six named terms** (entrance, core
  friction, acceleration, exit, headers, ducts) and never collapsed. The
  exit term may be a *recovery*, so it is drawn on the correct side of
  zero rather than folded into a magnitude.

### 4.1 The manifold is charged before the search, not after

The manifold drop does not depend on θ: it is fixed by the port geometry
and the mass flow. So it is a **fixed toll on the same budget the core is
spending**, and it is subtracted from the budget *before* the optimiser
starts. The first implementation added it afterwards and produced a
design at 8.1 % of Δp/p against a 4 % budget — the core had been sized
against money the piping had already taken. That is exactly the failure
mode A5 exists to name, met from the inside.

When the declared ports alone consume the whole budget the run is
**refused with the arithmetic**, because no core geometry can fix a port
that is too small.

### 4.2 An unmodelled block is named, never printed as a zero

With no manifold declared, the L0 record's `headers` and `ducts` are
identically zero. Printing *"0 % of the drop is outside the core"* would
be a false claim on a page whose whole argument is that 41.1 % of the
anchor's drop was. The report prints **NOT MODELLED** and quotes the
anchor's number.

---

<a name="5"></a>
## 5. Fluid Sensitivity: the Test the Model Cannot Fake

**NASA TM X-52844** ran the *same hardware* on krypton and on
helium-xenon 83.8 and published the difference `[V]`:

| Pressure | Δ effectiveness, Kr vs He-Xe |
|---|---|
| 25 psia | **0.035** |
| 45 psia | **0.050** |

One geometry, two gases, two published deltas with an unambiguous sign.

A model that reproduces both without touching a coefficient is using
**Prandtl and thermal conductivity**; one that does not is using a curve
fit of the first gas. That is criterion **A7**, and it is the exact
analogue of Phy-CT's air/argon test.

The properties are therefore **built**, not quoted, and their
construction is marked:

$$\mu = 2.6693\times10^{-6}\,\frac{\sqrt{M T}}{\sigma^2 \Omega^{(2,2)}},
\qquad k = \frac{15}{4}\frac{R}{M}\,\mu \ \Rightarrow\ Pr = \tfrac{2}{3}$$

Chapman–Enskog with the Neufeld collision integral, and for a
**monatomic** gas the Eucken relation is exact at first order, which
fixes $Pr = 2/3$ without a fit. The mixture uses Wilke for viscosity and
**Lindsay–Bromley** for conductivity. CR-120816 publishes neither $k$,
$c_p$, $\mu$ nor $Pr$ for krypton or He-Xe, so these are *constructed*
and the construction carries its mark.

For air and combustion products, $c_p$ comes from the **NASA Glenn
TP-2002-211556** polynomials `[V]` and the transport properties from
Sutherland's law as printed in the **US Standard Atmosphere 1976**.

---

<a name="6"></a>
## 6. Axial Conduction and Maldistribution

| Quantity | Value | Source |
|---|---|---|
| channel-to-channel flow spread | **+12 % / −19 %** | NISTIR 3959 `[V]` |
| axial-conduction $KA$ against calculated | **1.6 – 1.7×** | NASA CR-1150 `[V]` |
| the parameter itself | $\lambda = k A_w/(L\,C_{min})$ | Kays & London `[V]` |
| activation threshold | $\lambda > 5\times10^{-3}$ | `[M]`, declared |

**Maldistribution is a consequence, not a factor.** The header network
solves a dividing and a combining header as a hydraulic network
(Bajura & Jones, `[S]`), so the channel-to-channel spread comes out of
the header *diameter* — which is a design variable the optimiser is
moving. A fudge factor would hide exactly the variable being explored.
Its momentum-recovery coefficient and friction factor are `[M]` and are
printed with the result.

Single-phase **only**: the two-phase split is a flow-pattern phenomenon a
1-D balance cannot see. Declared, not modelled.

---

<a name="7"></a>
## 7. The Wet Surface Has a Measured Gate

The Lewis factor of a cooling-and-dehumidifying coil is **measured at
0.92 to 1.62** `[V]`. Outside that band the enthalpy potential is not the
driving force the closure assumes, so the closure does not run: the model
declares **dry mode with the reason** rather than returning a wet number
nobody can audit.

$$\dot q = \frac{h_c}{c_{p,a}}\,\eta_{o,wet}\,A\,(i_a - i_{s,w}),
\qquad Le^{2/3} = \frac{h_c}{h_D c_{p,a}}$$

That is criterion **H8**, and it is green. The **SHR is an output, never
an input** — declaring it would over-specify the problem and falsify the
design, because it is the *result* of the heat-and-mass coupling.

---

<a name="8"></a>
## 8. The L1 Distributed Model

### 8.1 Shooting is forbidden in counterflow

The counterflow boundary-value problem has a homogeneous mode that grows
like

$$\exp\!\big(NTU\,(1-C^*)\big)$$

At $NTU = 30$ the amplification is $1.1\times10^{13}$: a shooting method
does not converge slowly, it converges to noise. The L1 assembles the
coupled system and solves it with a **block-tridiagonal Newton** in
$\mathcal{O}(N)$ by block-Thomas. Crossflow unmixed-unmixed is a DAG and
is solved by an **exact one-pass antidiagonal sweep**.

### 8.2 State in $(p, h)$, never $(p, T)$

Across a two-phase zone the temperature is not a state: it is constant
while the enthalpy moves. The march therefore carries $(p, h)$, the zone
is decided **by enthalpy**, and a zone boundary is **inserted** into the
mesh rather than switched at. The quality clamps are declared
(`[-0.05, 1.05]`) rather than silent.

The cell energy balance is exact by construction because the specific
heat used is the **secant**, not the tangent:

$$\bar c_p = \frac{h(T_a) - h(T_b)}{T_a - T_b}$$

Below a declared guard the ratio is $0/0$ and $c_p(T_{mean})$ takes over.

### 8.3 The internal pinch is a DISCOVERY, and it rejects

The L1 sees approaches the L0 never could. If it finds an internal
approach below the declared minimum **on a design the L0 called
feasible**, the L0 is lying in that region of θ: the design is
**REJECTED** and the region labelled. Never averaged, never corrected
with a factor.

### 8.4 The L0↔L1 window, and the four magnitudes it refuses

| Watched | green | amber |
|---|---|---|
| duty $\dot Q$ | 2 % | 5 % |
| deficit $1-\varepsilon$ | 5 % | 12 % |
| normalised $T_{out}$ | 2 % | 5 % |
| Δp, single phase | 10 % | 25 % |
| Δp, two phase | 25 % | 40 % |
| energy balance | 1e−10 | 1e−8 |

**Forbidden as watch magnitudes, by name:** effectiveness, the LMTD $F$
factor, the global UA, and a *percentage* of an outlet temperature.
Asking for one of them raises. Each is forbidden for a different reason —
ε compresses, $F$ hides the arrangement, a global UA averages the very
thing the L1 resolves, and a percentage of a temperature depends on the
scale zero.

### 8.5 What the L1 is allowed to correct

It is handed UA and returns temperatures. So it corrects the **duty** —
and through it the *effective* conductance, the UA a constant-property
counterflow would need to deliver the same duty — and it **discovers the
pinch**. It does **not** touch the pressure drop or the mass: those are
L0-exact by construction, and a residual on them would be a residual on
noise.

The residual vector therefore has exactly two components, and both are
dimensionless so that **one** surrogate carries them across specs and
mechanisms:

$$r_1 = \frac{UA_{L1}}{UA_{L0}} - 1, \qquad
r_2 = \frac{\text{pinch}_{L1} - \text{pinch}_{L0}}{T_{h,in} - T_{c,in}}$$

Measured on the anchor: $r_1 \approx -0.09$ to $-0.10$. The distributed
model says the core delivers **9–10 % less conductance** than the
resistance network claims — which is what axial conduction and variable
properties do to a high-NTU counterflow exchanger.

### 8.6 The design loop, and why the surrogate exists

Latin-hypercube sampling at the **expensive** fidelity; a surrogate
fitted to the **L1−L0 residual**; a cheap inner NSGA-II running on L0
plus that residual; an acquisition batch (exploitation + widest band +
the **feasibility frontier**, where $g$ is exact and therefore free to
aim at) spent on the expensive fidelity again; repeat.

Measured across the rounds on the anchor: $R^2$ climbs **0.35 → 0.87 →
1.00** as acquisition feeds the surrogate the region that matters, with
conformal coverage of **92.5 %** against a 90 % nominal.

**With L0 as the truth the surrogate is not built, and that is not the
flag being ignored:** the surrogate exists to predict the residual
between an expensive truth and a cheap model, and if the expensive truth
*is* the cheap model the residual is zero by construction. NSGA-II then
runs on the exact physics, which is better than on a model of it.

The residual is measured **only where the expensive truth exists**. A
design whose L1 did not converge keeps its L0 answer, counts for the
constraints and for the verified front — it is valid physics — and stays
out of the training set, because a zero residual where the L1 could not
be computed teaches the surrogate that the two layers agree exactly where
nobody checked.

**The front handed to the user contains only evaluations that really
happened.** A surrogate-corrected point may steer the search; it has
never been built.

---

<a name="9"></a>
## 9. Structures

### 9.1 The relation the rest of the family does not have

A brazed compact core is governed by **bending of the separator plate
over the fin pitch**:

$$\sigma_b = k\,\Delta p \left(\frac{s}{t_{plate}}\right)^2,
\qquad k = 0.50\ \text{(simply supported, conservative)}$$

It is **quadratic in the fin pitch**, so the cheapest way to relieve a
pressure drop — opening the fins up — is also the fastest way to
overstress the plate. ASME VIII division 1 has no rule for a compact
core; this is declared out-of-code and validated by pressure test.

A round-tube coil is governed by **hoop stress in the tube wall**, which
ASME does cover. Two constructions, two relations, and **neither borrows
the other's** — the report picks by what the family declares.

### 9.2 Creep, with the criterion attached

| Alloy / form | Curves | Source |
|---|---|---|
| 625, sheet | 1 % strain and rupture | HAYNES 625 brochure `[V]` |
| HR-120, plate and sheet | 1 % strain and rupture | HAYNES HR-120 brochure `[V]` |
| 347, foil | 1 % strain, power law | ORNL/TM-2000/304 Fig. 12 anchor (732 °C, 48.3 MPa, 1 %, ~160 h) `[M]` on `[V]` |

Two rules that are not conveniences:

- **the temperature argument is the HOT-END metal temperature**, and
  there is no way to pass a mean. A mean would put the criterion where
  the metal is not;
- **the strain criterion travels beside the life number**, always.
  Omitting it makes an alloy transplant undetectable downstream, and a
  set of **rupture-transplant detectors** refuses a record that quotes a
  rupture curve where a 1 %-strain one belongs.

Time is carried in **seconds** for the oxidative-thinning law and in
**hours** for the creep tables, and the conversion is explicit — mixing
them is a factor of 3600 and it is the kind of error that produces a
plausible number.

When the stress falls far below anything the table was measured at, the
life is reported as a **bound** (`>= 1e6 h`) with the reason, not as a
number.

---

<a name="10"></a>
## 10. The Anchor Application and the Cycle

### 10.1 The Capstone C30, and the fact that it closes on itself

Data sheet P/N 331031E, read in full `[V]`:

| Quantity | Value |
|---|---|
| electrical power | **30 kW** |
| electrical efficiency, LHV | **26 %** |
| net heat rate, LHV | **13.8 MJ/kWh** |
| fuel flow, HHV | **457 MJ/h** |
| exhaust mass flow | **0.31 kg/s** |
| exhaust temperature | **275 °C** |
| mass, grid connect | **405 kg** |

**The data sheet closes on itself.** $3.6/13.8 = 26.1\ \%$, which is the
published efficiency. And 457 MJ/h of HHV at the 0.9 LHV/HHV ratio the
EPA table's own note 2 declares gives 411 MJ/h, while 30 kW at 13.8
MJ/kWh gives 414 MJ/h — **two independent paths to the same fuel flow,
0.7 % apart**.

That closure has a consequence the research reports had not drawn: the
fuel flow it fixes is **2.43 g/s**, so the fuel-air ratio of this machine
is **0.0079** — *half* the 0.016 the reports carry as an estimate. The
estimate is not derivable from the numbers it cites; the data sheet's own
arithmetic is. The model uses 0.0079.

EPA CHP catalogue table 5-2 and §5 `[V]`, for context: the recuperator
inlet on the hot side is **~1200 °F (649 °C)**, typical; the gas leaves
at **500–600 °F (260–315 °C)**, consistent with the C30's published
275 °C; *"recuperators can more than double the efficiency of the
machine"*; and the pressure drop added on **both** sides costs **10–15 %
of the power output**.

### 10.2 The two derivatives that choose the design

Published for microturbine recuperators `[V]`:

> **+1 point of effectiveness ⇒ +0.35 % of cycle thermal efficiency.**
> **−1 point of pressure loss ⇒ +0.33 % of cycle thermal efficiency.**

They are within 6 % of each other. Effectiveness and pressure drop are
therefore worth **the same** to the machine, and a design chosen by
effectiveness alone is choosing one of two equal terms. The Pareto front
is drawn in the axes the engineer reads, and the **recommendation is made
on the combination**.

### 10.3 The cycle is a fixed point, and the turbine inlet is an output

Three feedbacks, all physical:

1. $\Delta p_{hot}$ raises the turbine's back pressure and lowers its
   expansion ratio — and the expansion ratio is one of the seven inputs
   of Phy-CT's own spec, so a generous pressure budget literally *changes
   the machine* the turbine module would design;
2. $T_{0,3}$ sets the fuel needed to reach $T_{0,4}$, which sets the
   fuel-air ratio, which sets both $\dot m_{gas}$ **and** the hot $c_p$ —
   both inputs of Phy-HX itself;
3. $\Delta p_{cold}$ sets $P_{0,3}$, on which the combustor spends its
   own budget.

**A microturbine holds shaft speed and modulates fuel to hold power.** So
$T_{0,4}$ is not an input: it is what the control law produces. The
published quantity is the 30 kW, not the turbine inlet temperature — and
fixing $T_{0,4}$ to a plausible value would turn the efficiency from a
*prediction* into the read-out of an assumption.

**Damping.** Report 07 prescribes $\lambda = 0.5$ and a budget of ≤8
iterations, and the two are incompatible for this map: its own
contraction factor is ≈0.06, so with λ frozen the error ratio per
iteration is $(1-\lambda) = 0.5$ and the **damping**, not the physics, is
the limiter — 8 iterations and still 13 K out. Relaxing λ while the
residual falls (the converse of the guard that already halved it on a
rise) converges in **5 iterations to 0.22 K**.

### 10.4 The five mandatory guards

| Guard | Statement |
|---|---|
| **G1** | A subprocess that does not converge produces no gradient. |
| **G2** | A step that loses points is not a step — and the converse, which is what makes the budget meetable. |
| **G3** | Station 3 has **one** definition, compared bit for bit. |
| **G4** | What does not converge counts as failed, never as absent. |
| **G5** | The energy balance is verified, not supposed. |

G3 is the canonical bug of this family, made impossible rather than
tested for: the temperature the combustor consumed and the temperature
the contract publishes are the same float, asserted with `==`. The rule
extends to the **code that names the numbers** — the nine spec numbers
live in one tuple that the CLI imports, because a criterion about not
defining things twice cannot itself be defined twice.

### 10.5 What the loop reproduces, and what it misses

| Quantity | Model | Published | Δ |
|---|---|---|---|
| η electric, LHV | **27.13 %** | 26.0 % `[V]` | **+1.13 pts** |
| recuperator mass | **27.7 kg** | ~29.5 kg `[S]` | −6.1 % |
| exhaust $T_{0,7}$ | 528.9 K | 548.2 K `[V]` | −19.3 K |
| turbine exit $T_{0,6}$ | 806.8 K | 922 K `[V]`, *class* value | **−115.2 K** |

The mass is the number worth reading: the core is sized to the
conductance the published *temperatures* imply, so landing within 6 % of
a mass the model was never told is the only kind of agreement worth
printing.

**Station 6 misses, and the excess is not on the exchanger.** A
reconciliation diagnostic may move exactly three inputs — the two
isentropic efficiencies and the pressure ratio, all already marked `[S]`
or `[M]` — and the exchanger is **not** on the list; asking for it by
name raises. Two of the three land station 6 while keeping the efficiency
criterion green: $\eta_{is,t} = 0.768$ or $PR = 2.79$. The published set
over-determines the machine.

---

<a name="11"></a>
## 11. What This Document Does *Not* Contain, and Why

Deliberately **absent** here, even though they are in the code:

- **The reconstruction of the C30's operating point** — pressure ratio
  (`[S]` with a `[?]` on it), the two isentropic efficiencies (`[M]`) and
  the turbine inlet temperature (`[M]`, an output of the control law).
  The reconstruction is auditable in report 07 §1.3 and its band is
  declared; it is not science.
- **The effectiveness deduced for a commercial recuperator.** ε is not
  published by any manufacturer. The deduction gives $\varepsilon \in
  [0.81, 0.88]$ with a **±3.5-point** band, which is wider than the bar
  anyone would want — so the acceptance criterion is placed on $T_{0,7}$,
  which *is* published.
- **The two-phase pattern boundaries.** The Wojtan $x_{di}/x_{de}$
  transitions are paywalled `[?]` and are **not shipped**. The dryout
  constraint refuses to return a number rather than shipping a boundary
  the project has not read.
- **Every declared correlation band.** They are `[M]` by construction —
  they are *our* statement of how much a closure may be wrong — and they
  live in `uncertainty_hx` with their derivation.
- **The target life.** `[?]`. 40 000–80 000 h is an industry range, not a
  measurement of any machine this project can name.
- **The L2/L3 flywheel.** Phase F7 is **not built**. There is no CFD pair
  in this repository and none is fabricated; `--hifi-pairs` is accepted,
  ignored and announced, and `--strict` refuses to finish on it.
- **The compressible correction of a tube bank.** The hypersonic
  precooler works at $M \approx 0.2$ compressible, where the classical
  correlations err 30–60 % `[S]`. Declaring that band honestly needs F7,
  so the family is carried without one — which is why `microtube_bank`
  may not emit a design.

---

<a name="12"></a>
## 12. Validation: the Five Machines

The dataset publishes **3 075 quantities** over five machines with a
SHA-256 manifest and the page citation of every number.

| Case | Source | What it is for |
|---|---|---|
| **HX-1** | CR-120816 + TM X-52844 | The anchor: a plate-fin counterflow recuperator with its ΔP breakdown *by block* and a krypton / He-Xe swap on the same hardware |
| **HX-2** | NASA MEMO 4-30-59E | Sodium-to-air finned tube bank, raw points — the published counter-example where a generic correlation fails |
| **HX-3** | NISTIR 3959 (+3941, +3965) | Rectangular channels with high-pressure helium, plus tubular and pin-fin siblings: **three geometries, one rig, one protocol** |
| **HX-4** | NASA CR-1150 | The only located report with axial-conduction tests |
| **HX-5** | NASA CR-135158 | The hot end at 1140 K and the thermal-structural coupling |

### 12.1 The anchor is scored by the SOURCE's own ratio

CR-120816 publishes $UA_{test}/UA_{predicted} = 86\ \%$. Scoring this
model as a percentage error against the *measured* UA would use a
different denominator from the anchor — and would judge the anchor itself
at +16.3 %, i.e. it would **fail the very programme whose achievement set
the threshold**. So the metric is the source's ratio,
$UA_{measured}/UA_{model}$, and the band is 0.85 to 1.15 with the anchor
sitting at 0.86.

### 12.2 The area convention, measured and named

The real folded fin surface exceeds the Kays & London catalogue formula
$2(s\ell + h\ell + t h) + t s$ by **9–12 %**, and — measured — the gap
**grows as the voxel refines** (8.7 % → 12.0 % from 0.15 to 0.10 mm with
the volume steady). It is therefore genuine surface — crest steps, strip
edges, transition faces — and not staircase error.

The $j$ and $f$ data were **measured against the catalogue area**, so the
thermal model must keep using it. Layer 5c builds the *folded* fin, which
is what gets printed and what the volume parity confirms at **+1.07 %**,
and **declares the convention gap** instead of hiding it under either
number. Hard parity lives on the volume; the area carries a declared
15 % convention band.

### 12.3 The published limits of the stress case

Two facts, and they are why the hypersonic precooler is an L1 stress case
rather than a design target:

- the SABRE-type precooler tube is **~1 mm in diameter with a 20–40 µm
  wall** (Reaction Engines, US 2015/0101334 A1) `[V]`. The family's own
  manufacturing rule — an inter-fluid wall spans at least two voxels —
  would demand a **10–20 µm voxel** over roughly 40 km of tube;
- the ATREX programme measured **frost blocking the passage in 60
  seconds** `[V]`. Frost is not a correction to a steady design; it is a
  dynamic failure mode a steady design cannot see. It is declared out of
  scope rather than approximated.

---

<a name="13"></a>
## 13. How to Check All of This

```bash
python validation/build_dataset.py           # dataset integrity (SHA-256)
python test_phyhx.py                         # verification: 179 tests
python validation/cases.py                   # what is BLOCKED, and on what
python validation/campaign.py                # the acceptance campaign
python validation/run_anchor.py              # HX-1 end to end
python validation/run_f5_gate.py             # the L1 gate
python validation/run_f6_gate.py             # layer 5c: S1-S5 and the sabotages
python validation/run_f8_gate.py             # product, cycle, H10, H11 (58 checks)
python cycle_match.py                        # the microturbine seam, 28 checks
python phyhx_cli.py --info                   # environment and what degrades
```

---

*This document is the counterpart of the `[?]` list. If a number is not
here and does not carry its mark in the code, that is a repo bug — not an
intentional omission.*
