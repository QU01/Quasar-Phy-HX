# F0.1 — Oracles, licensing and two open closures

**Project**: Quasar Phy-HX · **Phase**: F0.1 (roadmap §3, items 6–9) · **Date**: 2026-08-27
**Scope**: the four remaining F0.1 questions — EVAP-COND/HPDM scriptability and licence (Q1),
ACHP + `ht`/`fluids` licence and status (Q2), open correlation base for primary-surface and
micro-tube families (Q3), and whether the ΔP split between sides is fixed by the cycle (Q4).

**Marker convention** (inherited): `[V]` read in the primary source or in an open implementation
that publishes the whole formula · `[S]` reliable secondary · `[M]` own estimate/derivation ·
`[?]` unverified — forbidden as an anchor.

---

## 0. Summary

| # | Question | Verdict | Consequence for the roadmap |
|---|---|---|---|
| **Q1a** | Is **EVAP-COND** scriptable? | **YES — fully scriptable** `[V]`. The GUI is one thin front end; the physics lives in **Intel-Fortran console executables** (`EVAP5.0.exe`, `COND5.0.exe`, plus `IEVAP/ICOND/ISHED.exe`) driven by **plain-text decks** and writing plain-text `SI.res`/`BT.res`. **Public domain**, US Government work. | **HX-7 survives unchanged** as `oracle_agreement`. Risk row "EVAP-COND not scriptable" in §14 is **retired**. F5 item 6 stands as written. |
| **Q1b** | Is **ORNL HPDM** scriptable? | **YES** `[V]` — public domain (UT-Battelle disclaimer), PC executable reading `HPDATA.DAT` + `PARAMS.DAT` text files, **interactive *and* batch versions shipped**; desktop package re-released 2025-05-22. | Second, **independent** oracle for HX-7 confirmed. Cross-verification EVAP-COND ↔ HPDM is available, as report 06 §7 hoped. |
| **Q2a** | **ACHP** licence | **NO LICENCE DECLARED — anywhere** `[V]`. Unmaintained since 2021-11-02; Python 3.5-era; **hard CoolProp dependency**; broken on modern NumPy/SciPy. | **Read + cite the architecture, never copy a line.** ACHP stays a *design reference*, downgraded from `[?]` to a **verified "all rights reserved"**. §15 "ACHP (licence to be verified)" is resolved. |
| **Q2b** | **`ht` / `fluids`** | **MIT, actively maintained, pure-Python wheels** `[V]` — `fluids` 1.3.1 (2026-06-23), `ht` 1.2.0 (2025-10-26), both `py3-none-any`, Python ≥ 3.9. They **declare NumPy+SciPy as required**. | Confirmed as the transcription oracle. **They belong to the test extra, never to the runtime dependency set** — SciPy is a compiled binary and would break invariant 1 if it entered the core. |
| **Q3a** | Open j/f base for **primary-surface (PS/cross-corrugated)** | **EXISTS but narrow** `[V]`. One open-access, **experimental**, CC-BY closure (Seo et al., *Entropy* 2016) with complete constants — but **water only** (Pr ≈ 4–7), Re 156–921, D_h ≈ 1.56 mm. | Family **F3 stays in v0.1**, with a **declared inflated band of ±25 % on j and ±20 % on f** for gas, and an explicit `source: correlation_extrapolated` label. It will rarely win the pessimistic front — and that is the correct behaviour. |
| **Q3b** | Open j/f base for **cross-flow micro-tube banks** | **EXISTS, and better than expected** `[V]`. Two open sources with **complete published constants** (Bacellar 2014, Purdue open access, 13 constants; Gong 2023, CC-BY, sub-mm). | Family **F5 stays in v0.1** with a **declared band of ±20 %** inside the box. The **compressible** regime (M ≳ 0.1) remains uncovered by every open correlation — **F7.1's `calibration` exception for the precooler is confirmed as necessary, not optional**. |
| **Q4** | Is ΔP_cold/ΔP_hot fixed by the cycle? | **Two answers.** (i) The cycle penalty depends **only on the sum** (Δp/p)_c + (Δp/p)_h — an **exact first-order equality** `[V]`. (ii) The ratio itself is an **optimality (stationarity) condition, not a constraint** `[M]`, derived and verified numerically below. | **dim(θ) is NOT reduced.** The genuine reduction is in the **objective**: the two pressure objectives collapse to **one scalar**. The split relation becomes a **posterior consistency check + optimizer warm start**, and **g13 is re-typed from "equality" to "diagnostic"**. |

**Net effect on the roadmap**: one risk row retired (EVAP-COND), one `[?]` closed as "all rights
reserved" (ACHP), two families kept in v0.1 with declared inflated bands (F3, F5), and **one
change of substance** — g13 must be rewritten, because the ΔP-split relation cannot be imposed as
an equality on θ.

---

## 1. Q1 — EVAP-COND and ORNL HPDM: scriptability and licence

### 1.1 EVAP-COND — the finding

Report 02 flagged EVAP-COND as "ships as a GUI binary", and §14 carried the risk row *"EVAP-COND
not scriptable → HPDM only + reduced manual bench"*. **That risk is false.** The package was
downloaded and its installer opened without installing it; the payload was extracted and
classified. The result is unambiguous.

**Version and provenance** `[V]`
- **EVAP-COND 5.0**, last updated 2020-09-01, NIST (Piotr A. Domanski, David A. Yashar; ISHED
  module with Janusz Wojtusiak, GMU).
- Landing page: `https://www.nist.gov/services-resources/software/evap-cond-version-50`
- Download: `EVAP-COND 5.0 Setup.zip` (73.2 MB) and `TableGen2.zip` (2.65 MB).
- The archive fetched on 2026-08-27 is 76 757 262 bytes and contains exactly two members:
  `EVAP-COND 5.0 Setup.msi` (76 225 024 B) and `setup.exe` (531 968 B).
  **Pin the SHA-256 of the zip in the dataset manifest before any CI use.**

**Licence** `[V]` — **US Government work, public domain.** The NIST v4 page states the software
*"is not subject to copyright protection, and is in the public domain"*; the v5 page carries the
standard NIST "AS IS", no-warranty, no-liability disclaimer. This is **not** the "NIST Software
License" of some other NIST products — there is no reciprocal or attribution obligation. We may
redistribute the input decks and the result files we generate; we will **not** redistribute the
binary (it is large and versioned upstream), we will **pin** it.

**Architecture — the decisive evidence** `[V]`. The MSI payload holds **373 files**. Classified by
type: **11 PE32 *console* executables, 1 PE32 GUI executable**, 5 DLLs, and ~350 plain-text files.
The GUI is the single 2.47 MB GUI binary; its string table references, verbatim:

```
EVAP5.0.exe   COND5.0.exe   IEVAP.exe   ICOND.exe   ISHED.exe
EVAP.dat      COND.dat      evset.txt   cdset.txt   seeds.txt
SI.res        BT.res        DIAG.res
```

That is: **the GUI writes text decks and spawns console engines.** The engines are Intel Fortran
(their string tables contain `FORTRAN abort routine called`, `Fortran Pause -`, and `GETARG`), and
the payload even ships a batch file proving the engines accept command-line flags:

```bat
cd COILS
evapken.exe --vanilla
cd ..
```

**Input formats** `[V]` — all plain text, all recoverable from the shipped examples:

| File | Content |
|---|---|
| `EVAP<n>.dat` / `COND<n>.dat` | Coil deck. Line 1 = its own name; then comma-separated geometry records (tube ID/OD, pitches, fin data, lengths…); then the **circuitry map**, one row of ten integers per record, padded with `999`. |
| operating-conditions block | Line 1 = number of records; then `label,value` pairs — e.g. `Air inlet temperature (C) ,26.666700`, `Refrig. mass flow rate (kg/h) ,150.000000`, `Target subcooling (C) ,5.000000`. |
| `evset.txt` / `cdset.txt` | Solver/closure control, with inline `!` comments: `HTC evaporation correlation ,1 !1=Jung, 2=Thome`, `0=N, 1=Y for airflow adjust. ,1`, `Number of sections in a tube ,1`. |
| air-velocity profile | `n !number of rows` / `m !number of columns` / one `x , y , z` triple per cell — this is how the **non-uniform air distribution** is imposed. |
| `*.FLD` | REFPROP fluid files (e.g. `R1234ZEE.FLD`, `NITROGEN.FLD`), needed only outside the 21 pre-generated refrigerants. |

**Output formats** `[V]` — `SI.res` (SI units) and `BT.res` (IP units), plain text: a header block
(`EVAPORATOR SIMULATION SUMMARY` / `CONDESER SIMULATION SUMMARY` — the typo is upstream's), a
scalar summary (`HX sensible capacity`, `Refrigerant mass flow rate`, `Fan power`, …), then a
**per-tube table** (`REFRIGERANT SIDE DATA`: index, T_in, T_out, x_in, x_out, p, Δp, h, …). Plus a
CSV-style capacity line: `CAPACITY;TOTAL,SENSIBLE,LATENT;Mref,X2,Tsub,Tsatout (kW,kW,kW,kg/h,-,C,C)`.
`DIAG.res` carries diagnostics, including the literal string `This simulation encountered problems.`
— which is our **failure detector** for the harness.

**Windows without the GUI**: yes. The engines are console PE32 binaries; the GUI is not needed at
runtime. Practical driving pattern (the one we will use, because it does not depend on
undocumented argument parsing):

```bash
# per case: stage a working directory, drop the decks, run the console engine, parse the results
cp EVAP5n.dat  <workdir>/EVAP.dat
cp evset.txt   <workdir>/
cp conditions.txt <workdir>/
( cd <workdir> && "C:/Program Files (x86)/EVAP-COND 5.0/EVAP5.0.exe" )
# then parse <workdir>/SI.res   (+ DIAG.res for the failure string)
```

**Caveats to declare** `[V]`
1. NIST documents **no** supported command-line interface. Driving the console engines directly is
   **undocumented use**. Therefore: pin version + SHA-256, snapshot a golden `SI.res` for one shipped
   example as a smoke test, and mark the CI job **optional with announced degradation** (the rule
   report 06 §10 already imposes).
2. **Windows only.** The Phy-HX CI must tolerate its absence.
3. Beyond the 21 pre-generated refrigerants, REFPROP (a paid NIST SRD) is required to build new
   `.FLD` tables with `TableGen2`. Our v0.1 refrigerants (R134a, R1234yf, R410A) are all in the 21.
4. It ships **one** tutorial example — the bench of cases still has to be built. That workload is
   unchanged from report 06.

### 1.2 ORNL HPDM

- **Licence** `[V]`: **public domain**, with the UT-Battelle "AS IS" disclaimer on the download
  page; described by DOE as *"a well-regarded, public-domain, free-to-use equipment design and
  modeling tool"*.
- **Batch mode** `[V]`: the Enhanced Mark VII package explicitly ships **"both interactive and
  batch versions of the model"**. The PC/DOS executable reads two plain-text files, **`HPDATA.DAT`**
  and **`PARAMS.DAT`**, and an Excel input-key/template is provided that **auto-generates** them —
  which means the file format is fully specified by an artefact ORNL distributes.
- **Versions** `[V]`: a web version at `hpdmflex.ornl.gov/hpdm/wizard/` (case upload/download
  supported), and a **Windows desktop package `HPDM.Zip` released 2025-05-22** with an Excel add-in
  interface, template inputs (`Compressor.zip`, `HeatExchangers.zip`, `Fans.zip`, `Lines.zip`),
  ASHRAE Std-205 examples and co-simulation examples.
- **Script-drivability** `[V]`: same pattern as EVAP-COND — generate `HPDATA.DAT`/`PARAMS.DAT`,
  run the batch executable, parse the text output. Independent supporting evidence: ORNL publishes
  **`github.com/ORNL/HPDM-STD205` (MIT, Python)**, a package whose stated purpose is to *convert
  HPDM output to ASHRAE Std-205 format* — i.e. ORNL itself post-processes HPDM output from scripts.
- **Caveat** `[V]`: the **web** version is not a versionable binary. Anchor the **desktop** version
  and record its release date; report 06's warning stands.

**Value of the pair**: EVAP-COND and HPDM are **independent implementations of the same domain**.
Agreement between them is meaningful; agreement of Phy-HX with only one of them is not. Keep both,
and keep the label `oracle_agreement`, never `validated`.

> **DECISION Q1** — Phy-HX will drive **both** EVAP-COND 5.0 and the HPDM desktop batch executable
> as **file-based subprocess oracles** (write text deck → run console exe → parse text result),
> exactly the subprocess pattern already used for Phy-HL ↔ Phy-Wing. **HX-7 keeps its planned shape**
> and its `oracle_agreement` label with the full case count. Both are **public domain**; neither is
> vendored — both are pinned by version + SHA-256 in the dataset manifest, with a golden-output
> smoke test, and both CI jobs are marked **optional with announced degradation**. The §14 risk row
> *"EVAP-COND not scriptable"* is **retired**.

---

## 2. Q2 — ACHP, `ht` and `fluids`: licence and status

### 2.1 ACHP (Purdue CHPB / Ian Bell) — **no licence at all**

Checked, in order `[V]`:

| Where a licence would be | What is there |
|---|---|
| GitHub API `license` field of `CenterHighPerformanceBuildingsPurdue/ACHP` | `null` |
| Repository root file listing | `.gitignore`, `.project`, `.pydevproject`, `README.md`, `environment.yml`, `readthedocs.yml`, `setup.py` + dirs `ACHP/`, `ComponentTests/`, `CycleTests/`, `Documentation/`, `Extra/`, `GUI/` — **no `LICENSE`, no `COPYING`** |
| `setup.py` | authors `Ian Bell, Ammar Bahman, Davide Ziviani`, version 1.6, url `achp.sourceforge.net` — **no `license=` keyword, no classifier** |
| `README.md` | no licence statement |
| Source-file headers (`Evaporator.py`, `Correlations.py`, `FinCorrelations.py`) | plain `from __future__ import …` — **no copyright or licence header** |
| SourceForge project page `achp` | **no declared licence**; last project update 2014-12-24 |

**Verdict**: the code is published but **unlicensed**, which under default copyright means **all
rights reserved**. There is no open-source grant to rely on.

**Maintenance** `[V]`: last push **2021-11-02**; 70 stars, 6 open issues; not archived. The README
still says "v1.5" while `setup.py` says 1.6, and it points issues at a third repository (`TSTK/ACHP`).
It is **not maintained**.

**Python support and runnability** `[V]` — worse than "old":
- `environment.yml` pins **`python=3.5`**; `setup.py` imports `distutils` (removed in Python 3.12).
- `ACHP/Correlations.py` line 16 is `machine_eps=np.finfo(np.float).eps` — **`np.float` was removed
  in NumPy 1.24**; this raises at *import time*.
- The same file imports `quad, quadrature, trapz, simps, fixed_quad` from `scipy.integrate` —
  **`trapz`/`simps` removed in SciPy 1.14, `quadrature` removed in SciPy 1.15**.
- It also carries a `psyco` import (Python-2 only) in a `try/except`.
- **Conclusion: ACHP does not import on any modern scientific-Python stack without patching.**

**CoolProp dependency** `[V]`: **hard, at module import**. `FinCorrelations.py` opens with
`from CoolProp.CoolProp import HAPropsSI`; `Evaporator.py` and `Correlations.py` with
`import CoolProp as CP`. There is no property abstraction layer to swap. Any reuse would mean
rewriting the property boundary — precisely what invariant 1 forbids us from depending on.

**Readability as a design reference**: the segmented-coil code we care about is exactly where we
expected it — `Evaporator.py`, `Condenser.py`, `MultiCircuitEvaporator.py`, `MicroChannelEvaporator.py`,
`MicroChannelCondenser.py`, **`DryWetSegment.py`** (the dry/wet segment splitter, directly relevant to
our wet-surface gate), `PHEHX.py`, `Correlations.py`, `FinCorrelations.py`, `Solvers.py`. It is
readable, conventionally structured Python and the "moving boundary **inside** the finite volume"
pattern report 02 recommends is legible from it.

**The practical rule.** Copyright protects the **expression** (the source text), not the **idea,
method or architecture**. Reading a repository the authors published publicly, and citing what its
architecture does, is normal engineering practice and is what report 02 already did. Copying,
adapting, translating or vendoring any of its code is not available to us without a licence.
So — and this is the operative sentence:

- **Allowed**: read it; describe and cite its architecture in our documents; take *numerical
  correlations* from it **only** by going to the cited primary literature and transcribing from there.
- **Forbidden**: vendoring, copy-paste, line-by-line translation, or deriving our file layout from
  its file layout in a way that reproduces its expression.
- **Not needed anyway**: `ht` (MIT) covers the same correlation canon with a clean licence.

### 2.2 `ht` and `fluids` (Caleb Bell, ChEDL)

| | `fluids` | `ht` |
|---|---|---|
| Licence | **MIT** `[V]` | **MIT** `[V]` |
| Latest release | **1.3.1**, 2026-06-23 | **1.2.0**, 2025-10-26 |
| Repo activity | pushed 2026-07-26, 450 stars, not archived | pushed 2025-12-07, 250 stars, not archived |
| Python | **≥ 3.9** | **≥ 3.9** |
| Wheel | **`py3-none-any` — pure Python** | **`py3-none-any` — pure Python** |
| Declared deps | `numpy>=1.5.0`, `scipy>=1.6.0` | `fluids>=1.2.0`, `numpy>=1.5.0`, `scipy>=1.6.0` |

Both are **actively maintained** and both ship **pure-Python wheels — no compiled binaries of their
own**. The package documentation notes that *"Fluids was originally tightly integrated with SciPy
and NumPy; today they are optional components used for only a small amount of functionality which do
not have pure-Python numerical methods implemented"* — but the **distribution metadata still lists
them as required**, so a plain `pip install ht` pulls SciPy.

That matters for invariant 1. SciPy *is* a compiled binary. The resolution is the one the roadmap
already implies but should now be written down explicitly: **`ht` and `fluids` are a test-time
dependency, never a runtime one.** They live in the `[test]` extra, they are imported only from the
test suite (the transcription oracle for the correlation canon and for the ε-NTU identities), and
`physics_hx.py` must never import them. A CI check should assert that.

The two known transcription traps stay as planned tests: `ht`'s `Shah` condensation function taking
`Pr` where the source uses reduced pressure `p_r`, and the Manglik–Bergles `b` being the *fin
spacing*, not the fin height.

> **DECISION Q2** — **ACHP is a read-only architectural reference, never a code source.** Its
> licence status is now `[V]` ("no licence declared anywhere ⇒ all rights reserved"), it is
> unmaintained (2021), hard-bound to CoolProp, and broken on modern NumPy/SciPy. Report 02's
> "moving boundary inside the finite volume" recommendation stands and is cited to ACHP by
> **description**; not one line of ACHP enters Phy-HX. `ht`/`fluids` (MIT, maintained, pure-Python
> wheels) are confirmed as **the** transcription oracle and are pinned in the **test extra only** —
> with a CI assertion that the core never imports them. §15 is updated: *"ACHP (licence to be
> verified)"* → *"ACHP (no licence — reference by description only)"*.

---

## 3. Q3 — Open correlation base for primary-surface cores and micro-tube banks

Report 04 `[?]1` said: *"no open correlation base has been located for primary surface (HX-4) nor
for the precooler micro-tube bank (HX-6) … if none appears: drop HX-6 from v0.1 and declare HX-4
as sizing-only, no joint front."* **That fallback is not needed. Both bases exist.** But they are
narrower than the OSF/louvered bases, and the honest price is a wider declared band.

### 3.1 Primary surface / cross-corrugated (family F3)

**The one open closure with complete constants** `[V]`:

> **Seo, J.-W., Cho, C., Lee, S. & Choi, Y.-D. (2015/2016).** *Thermal Characteristics of a Primary
> Surface Heat Exchanger with Corrugated Channels.* **Entropy 18(1):15**, doi `10.3390/e18010015`.
> **Open access, CC-BY.** (Korea University + INNOWILL Corp. + Chungnam National University.)

| Item | Value |
|---|---|
| Nusselt (both sides, dimensionless form) | **Nu = 0.1248 · Re^0.6547 · Pr^(1/3) · (µ/µ_w)^0.14** |
| Cold-side HTC form | h_c = 0.0848 · Re_c^0.6547 · Pr^(1/3) (µ/µ_w)_c^0.14 · (k/D_h)_c, **128 < Re_c < 622** |
| Hot-side HTC form | h_h = 0.1248 · Re_h^0.6547 · Pr^(1/3) (µ/µ_w)_h^0.14 · (k/D_h)_h, **156 < Re_h < 921** |
| Friction factor | **f = 0.3424 · Re^(−0.2605)**, 156 < Re < 921 |
| Colburn j | **j = 0.1189 · Re^(−0.3382)**, 156 < Re < 921 |
| Validity box | 156 ≤ Re ≤ 921; **water**, T_h,in = 40 °C, T_c,in = 20 °C, counterflow |
| Reference definitions | **D_h = 4A_c/P = 4·A_c·L_f/A_s** (Cowell's method) ; **Re = G·D_h/µ** ; A_c = 696 mm², A_s = 187 060 mm², L_f = 104.8 mm ⇒ **D_h ≈ 1.56 mm** |
| Geometry | STS 316L, plate thickness **0.1 mm**; core 55 × 156 × 29 mm; hot channel 1.3 × 9.53 × 1.02 mm, cold channel 1.3 × 9.53 × 0.51 mm; 8 plates / 4 cells / 18 channels |
| Claimed accuracy | **±10 % on h**, **±7 % on f** |
| Mark | **`[V]`** — read in the primary source, formulas and constants printed |

This is a **primary-surface** exchanger in the exact manufacturing sense the family cares about:
a 0.1 mm sheet pressed into a corrugation, two sheets laser-welded at the edges into a cell, cells
stacked. It supplies **all five reference descriptors** required by report 03 §0.12 (D_h, A_c, A_ht,
T_ref, Nu type). It is the only open, experimental, fully-specified PS closure found.

**The gap, stated plainly**: it was measured **with water** (Pr ≈ 4.3–7.0) at 20–40 °C. Our
recuperator runs **air and flue gas at Pr ≈ 0.70 and 300–650 °C**. Riding the `Pr^(1/3)` term from
Pr ≈ 5 down to Pr ≈ 0.7 is a factor-of-0.52 extrapolation in that term — a **modelling**
extrapolation, invisible to the ±10 % fit band. It must be declared, not absorbed.

**Two independent numbers that size the extra uncertainty**, both from open sources `[V]`:

1. *Same paper, its own cross-source comparison*: against the **Kays & London corrugated-surface**
   data (Re 400–3000) the difference is **12.3 % in f and 15.3 % in j** on average; against Oyakawa
   *et al.*'s wavy fin, **38.8 % / 34.3 %**; against convex-louvre surfaces, **43 % / 53 %**.
   The first pair is the relevant one: **~15 % is the measured spread between two independent
   determinations of "the same" corrugated surface.**
2. *Geometry sensitivity within the family* — **Yang/Guo et al., Energies 16(24):7977 (2023)**,
   doi `10.3390/en16247977`, **open access CC-BY**, annular cross-wavy PSR (air channel D_e = 600 µm,
   gas channel D_e = 800 µm, 2H = 2200 µm, 2H/P = 2.5, L_c/A_c = 2.1): changing the **bending
   profile** of the annular plate at the same Re moves **Nu by up to 8 %** and **f by up to 10 %**.
   The same paper records the qualitative shape we must reproduce: f falls steeply for Re < 500 and
   then flattens.

**Sources located but not open** (declared, so nobody re-searches them): McDonald, *Appl. Therm.
Eng.* 20:471 (2000) and *J. Eng. Gas Turbines Power* 124(3):550 (2002); Utriainen & Sundén,
*Int. J. Numer. Methods Heat Fluid Flow* 10:634 (2000) and the CC/CW/CU/OSF comparison; Wang, Liang
et al., ASME Turbo Expo 2005; **Ma, Du, Sun, Zeng, Sundén & Wang, *Energy Convers. Manag.* 125:80–90
(2016)** — naphthalene-sublimation CW experiments **with published Nu and f correlations**, the single
best target if a paywalled acquisition is ever budgeted; Xi, Cai & Huai, *IJHMT* 122:1040 (2018)
(least-squares Nu(Re, Pr, geometry) for CW channels); Liang et al., *ASME J. Heat Transfer*
131(6):061802 (2009), GA-based CC-PSHE correlation. Solar Turbines **OSTI 926171** and Capstone
**OSTI 975026** are open but are **programme/materials reports — they carry geometry and materials,
not j/f**. Same for ORNL/TM-2000/304.

**Declared band for family F3** `[M]`, built from measured numbers, not invented:
RSS of (10 % fit on j) ⊕ (15.3 % cross-source on j) ⊕ (8 % geometry) = 19.6 % → **±25 % on j**;
RSS of (7 % fit on f) ⊕ (12.3 % cross-source) ⊕ (10 % geometry) = 17.6 % → **±20 % on f**.
Round-up covers the water→air Pr extrapolation, which has no measured proxy.

### 3.2 Cross-flow banks of ~1 mm tubes (family F5, precooler regime)

**Primary open source, complete constants** `[V]`:

> **Bacellar, D., Aute, V. & Radermacher, R. (2014).** *CFD-Based Correlation Development for Air
> Side Performance of Finned and Finless Tube Heat Exchangers with Small Diameter Tubes.*
> **15th Int. Refrigeration and AC Conference at Purdue, Paper 1410 / 2240.**
> **Open access** — `https://docs.lib.purdue.edu/iracc/1410/`.

Form (bare-tube, staggered), read from the primary source:

```
j = C1 · Re_Do^J1 · N_t^J2 · (P_l/D_o)^J3 · (P_t/D_o)^J4 · (P_l/P_t)^C2
f = C1 · Re_Do^F1 · N_t^F2 · (P_l/D_o)^F3 · (P_t/D_o)^F4 · (P_l/P_t)^C2
J1 = C3 + C4·ln(N_t) + C5·(P_l/D_o)^C6 / ln(Re_Do)
J2 = C7 + C8·(P_t/D_o)^C9 / ln(Re_Do)
J3 = C10 + C11·N_t / ln(Re_Do)
J4 = C12 + C13·ln(N_t)/Re_Do          (F1…F4 identical in form, own constants)
```

**All 26 constants are printed** (13 for j, 13 for f). Bare-tube column, for the record:

| | C1 | C2 | C3 | C4 | C5 | C6 | C7 | C8 | C9 | C10 | C11 | C12 | C13 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **j** | 0.31692086 | 0.34727050 | −0.51134999 | −0.00401654 | 0.09334736 | 0.52999408 | −0.97703628 | 3.10160601 | −0.30758351 | −0.73451673 | 0.002349867 | 1.34217805 | −0.07168253 |
| **f** | 0.37714526 | 0.26992253 | −0.04481229 | 0.01138922 | −0.04293416 | 0.77274225 | 0.21709950 | 1.73124835 | −4.97083301 | −0.18590460 | −0.01814594 | 0.56056314 | 0.04926124 |

- **Validity box**: D_o **2.0–5.0 mm**; P_t/D_o and P_l/D_o **1.5–3.0**; N_r **2–20**; face velocity
  **0.5–7.0 m/s**; staggered.
- **Reference definitions** (report 03 §0.12 satisfied): **j on maximum velocity** u_max = u_fr/σ,
  `j = h/(ρ u_max c_p) · Pr^(2/3)`; **f** by the Wang & Chi (2000) four-term reduction, also on
  u_max; UA-LMTD reduction; constant wall temperature; η_o = 1 for bare tubes.
- **Accuracy** (their Table 3, bare tubes): **h — 98.5 % within 10 %, 100 % within 15 %, ARD 3.60 %,
  R² 0.996; Δp — 91.9 % within 10 %, 97.9 % within 15 %, ARD 4.40 %, R² 0.987.** Mean GCI 1.6 % (h)
  and 2.0 % (Δp).
- **The honest label**: the source data are **CFD**, not experiment (Fluent 14.5, realizable k-ε,
  enhanced wall treatment, 2-D domain, ideal gas, **M_max ≤ 0.06** so compressibility explicitly
  neglected). The authors state plainly that experimental validation had not yet been done.
- **Transcription caveat** `[V]`: the constants above are read exactly from the paper's Table 2, but
  the **exponent ordering in the equation form was reconstructed** — the PDF's inline equations
  extract scrambled, and the parent form is Wang et al. (2000). During F0.2 the form must be
  confirmed against the rendered figure and then **validated by reproducing the paper's own Table 3
  accuracy percentages**; if the reproduction fails, the ordering is wrong, not the constants.

**Extension to the sub-2 mm regime** `[V]` for the box and accuracy, `[?]` for the constants
(paywalled): **Bacellar, Aute, Huang & Radermacher, *IJHMT* 98:448–454 (2016)** — *"Airside friction
and heat transfer characteristics for staggered tube bundle in crossflow configuration with
diameters from 0.5 mm to 2.0 mm"*. Design space **D_o 0.5–2.0 mm, 2–40 rows, pitch ratios 1.2–4.0,
0.5–7.0 m/s**; **>80 % of source data within 10 %, >90 % within 20 %**; experimental validation on
**one exchanger, 15 data points**. Bacellar's 2016 UMD dissertation (DRUM, doi `10.13016/M26R84`) is
open and is the route to the constants without paying Elsevier.

**A second open, CC-BY source below 1 mm** `[V]`: **Gong et al. (2023), *Energy Science &
Engineering*, doi `10.1002/ese3.1600`** — micro-bare-tube exchangers with bundle diameters
**gradually varying 1.0 → 0.4 mm**, 7–29 rows, 1–10 m/s, longitudinal pitch 0.2–1.0 mm. Publishes
j and f in a 25-coefficient power-law form (Table 1, three row-count bands); **70 % of data within
10 %, 90 % within 20 %**.

**How far Žukauskas is off in this regime** — the number that justifies the band `[V]/[S]`:
+16.8 % in Nu at pitch ratios 2.6/1.1; up to **32.1 % maximum deviation** for precooler-type tube
banks; at Re = 10 000 a 1 mm bundle shows **+25.2 % in Nu and +17.5 % in f** relative to its 5 mm
counterpart — i.e. the scale effect is real and Žukauskas, calibrated on ≥ 9 mm tubes, systematically
under-predicts.

**Declared band for family F5** `[M]`: **±20 % on j and on f inside the Bacellar box**
(their own 10 %/20 % percentiles, widened for the CFD-not-experiment provenance). Outside the box —
below 0.5 mm, above 40 rows, or above M ≈ 0.1 — the family is **infeasible-by-declaration**, not
extrapolated.

**The residual hole, and it is not closable from open literature**: every one of these correlations
is **incompressible** (Bacellar caps M at 0.06 by construction). Report 03 records Yu et al.
(`10.2514/1.T4921`) measuring **30–60 % error for incompressible Žukauskas at M ≈ 0.2**. No open
correlation covers it.

> **DECISION Q3** — **Neither family is dropped from v0.1.** `[?]1` of report 04 is **closed**, and
> report 04's own fallback ("drop HX-6, degrade HX-4 to sizing-only") is **not invoked**.
> **F3 (primary surface)** is implemented on **Seo et al., Entropy 18(1):15 (CC-BY)** —
> `Nu = 0.1248 Re^0.6547 Pr^(1/3) (µ/µ_w)^0.14`, `f = 0.3424 Re^−0.2605`, `j = 0.1189 Re^−0.3382`,
> 156 ≤ Re ≤ 921, D_h = 1.56 mm — with `surface.source = "correlation_extrapolated"` and a
> **declared band of ±25 % (j) / ±20 % (f)** built from the measured 15.3 %/12.3 % cross-source
> spread and the 8 %/10 % geometry sensitivity. **F5 (micro-tube bank)** is implemented on
> **Bacellar et al. (Purdue 1410, open, 26 constants transcribed)** with a **declared band of ±20 %**
> inside D_o 2–5 mm / pitch 1.5–3.0 / 2–20 rows / 0.5–7 m/s; the sub-2 mm extension is a **named F0.2
> transcription task** against Bacellar's open DRUM dissertation, with Gong et al. (CC-BY) as the
> sub-millimetre backup. **The cost is explicit**: both families carry bands ~2× the OSF/louvered
> families, so **under pessimistic conformal dominance they will win only when they are genuinely
> much better** — which is the intended behaviour, not a defect. **A1's ±15 % target does not apply
> to F3 and F5**: they are correlation-band families, not measured-data families, and the acceptance
> table must say so. Finally, **F7.1's `calibration` exception for the compressible precooler is
> confirmed as necessary**: no open correlation, at any tube scale, covers M ≳ 0.1.

---

## 4. Q4 — Is the ΔP split between the two sides fixed by the cycle?

### 4.1 The primary source, identified

> **F-07 = Stevens, T. & Baelmans, M. (2008).** *Optimal pressure drop ratio for micro recuperators
> in small sized gas turbines.* **Applied Thermal Engineering 28(17–18):2353–2359**,
> **doi `10.1016/j.applthermaleng.2008.01.018`** (KU Leuven). Companion: Baelmans, Rogiers,
> Van Eyndhoven & Voets, *Optimal micro channel recuperators for small-sized gas turbines*,
> **THETA 2008**, doi `10.1109/theta.2008.5167160`.

The DOI, volume, pages and authors are now `[V]`; report 07 carried the DOI as `[?]`. **Full text is
paywalled** — no open deposit was found in Lirias or elsewhere. The claim, from the abstract `[V]`:

- *"the optimal cold and hot side pressure drops of a micro recuperator are **uniquely correlated
  when integrated in a gas turbine**"*;
- *"for an **optimized** microchannel recuperator, the ratio of the cold side pressure drop over the
  hot side one is **only a function of gas turbine properties and primarily depends on the compressor
  pressure ratio**"*;
- it *"results in design relations for **hydraulic diameter ratios** and their related **number of
  channels ratio**"*;
- a **simplified** optimization built on it reproduces the full multi-dimensional optimization
  *"with an accuracy of approximately 1 % on geometrical parameters"* for a 1.5 kW gas turbine.

Report 07's own closure instruction was *"read F-07 and **re-derive**, not copy"*. Since the text is
not obtainable, the re-derivation below **is** the deliverable.

### 4.2 Part one — what the cycle actually fixes (exact, assumption-light)

Stations: compressor discharge `p₂ = PR·p_amb`; recuperator **cold** side at the high-pressure level;
turbine inlet `p₄`; turbine exit `p₅`; recuperator **hot** side at the low-pressure level, exhausting
to ambient. Write the **relative** losses δ_c ≡ ΔP_c/p₂ and δ_h ≡ ΔP_h/p_amb.

```
p₄ = p₂(1 − δ_c − δ_cc)          p₅ = p_amb(1 + δ_h)
ER = p₄/p₅ = PR·(1 − δ_c − δ_cc)/(1 + δ_h)
ln ER = ln PR − δ_c − δ_h − δ_cc + O(δ²)
```

With `w_T = c_p T₄ η_T (1 − ER^(−κ))`, κ = (γ−1)/γ:

```
dw_T = c_p T₄ η_T κ ER^(−κ) · d(ln ER) = −c_p T₄ η_T κ ER^(−κ) · (dδ_c + dδ_h)
```

**Therefore, to first order, the cycle sees only the SUM δ_c + δ_h.** A percentage point of
*relative* pressure loss costs the cycle exactly the same whether it is spent on the cold side or on
the hot side — the `PR` factor between the two pressure levels cancels exactly against the fact that
the same absolute Pascal is a `PR`-times larger fraction on the low-pressure side. This is the
classical Kays & London / Shah & Sekulić statement that **Σ(Δp/p) is the currency**, and it is
**exact to first order under only: ideal gas, constant κ, small losses.** Mark `[V]`.

**Corollary — the cycle is *indifferent* to the split.** So the split cannot be fixed by the cycle
alone. Whatever fixes it must come from the *exchanger*: how much conductance each Pascal buys on
each side.

**Consistency with the twin derivatives.** Report 07 records `+1 pt of ε ≈ +0.35 %` and
`−1 pt of ΔP ≈ +0.33 %` of cycle efficiency `[V]`. Their near-equality is not a coincidence to be
admired — it is the **exchange rate** that makes a single scalar objective legitimate:

```
Δη_cycle ≈ 0.35·Δε[pt] − 0.33·Δ(δ_c + δ_h)[pt]      ⇒   1 pt of ε ≈ 1.06 pt of total Δp/p
```

### 4.3 Part two — what fixes the split (re-derivation)

Take a two-stream core, both sides in the same surface family, at **fixed UA** (equivalently fixed
1−ε), with the free variable being how the flow area / channel count is allocated between the sides.
Standard compact-HX reductions, with `j` and `f` treated as locally constant in Re (this is the
key assumption, and it is exactly the assumption Stevens & Baelmans need too):

```
h_i = a_i G_i ,           a_i = j_i c_p Pr_i^(−2/3)
δ_i = b_i G_i² ,          b_i = (2 f_i L/D_h)·R_gas T_i / p_i²          [since ρ_i p_i = p_i²/(R T_i)]
1/UA = Σ_i c_i /(a_i G_i), c_i = 1/(η_i A_i)
```

Minimise `δ_c + δ_h` subject to `Σ u_i = R ≡ 1/UA`, with `u_i ≡ c_i/(a_i G_i)`. Then
`δ_i = K_i/u_i²` with `K_i = b_i c_i²/a_i²`, and the Lagrange condition `−2K_i/u_i³ = −λ` gives
`u_i ∝ K_i^(1/3)`, hence `δ_i ∝ K_i^(1/3)`:

```
        δ_c        ⎡  f_c   ⎛ j_h ⎞²   T_c   ⎛ Pr_c ⎞^(4/3)  ⎛ η_h A_h ⎞² ⎤^(1/3)
       ──── =      ⎢ ────·  ⎜ ─── ⎟ · ─── ·  ⎜ ──── ⎟      · ⎜ ─────── ⎟ ⎥        · PR^(−2/3)
        δ_h        ⎣  f_h   ⎝ j_c ⎠    T_h   ⎝ Pr_h ⎠         ⎝ η_c A_c ⎠ ⎦
```

and in **absolute** pressure drops (multiplying by p_c/p_h = PR):

```
   ΔP_cold                                                    ⎡ f_c (j_h/j_c)² (T_c/T_h) (Pr_c/Pr_h)^(4/3) (η_h A_h/η_c A_c)² ⎤^(1/3)
   ─────── = PR^(1/3) · Φ ,        Φ = ⎢ ──────────────────────────────────────────────────────────────  ⎥
   ΔP_hot                                                     ⎣                              f_h                              ⎦
```

**Symmetric case** — same surface both sides, equal areas and fin efficiencies, same Pr — reduces to
the form that reproduces the paper's claim:

```
   ΔP_cold / ΔP_hot = [ PR · (T_c/T_h) ]^(1/3)
```

**Degeneration test demanded by the roadmap** (§3, item 8: *"the derived relation must degenerate to
ΔP_cold = ΔP_hot when PR → 1"*): with PR → 1 and T_c → T_h the bracket → 1. **Passed.** `[V]`

**Numerical verification.** The closed form was checked against a direct bounded minimisation of
`δ_c + δ_h` at fixed 1/UA over the split (`scratchpad/dp_split.py`). Agreement is exact to the
solver tolerance across the sweep:

| PR | T_c [K] | T_h [K] | δ_c/δ_h numeric | δ_c/δ_h closed | ΔP_c/ΔP_h |
|---|---|---|---|---|---|
| 1.0 | 500 | 500 | 0.9876 | 0.9876 | 0.9876 (→1 as Pr_c→Pr_h) |
| 1.0 | 510 | 723 | 0.8791 | 0.8791 | 0.8791 |
| **3.8** | **510** | **723** | **0.3610** | **0.3610** | **1.3718** |
| 3.8 | 500 | 500 | 0.4055 | 0.4055 | 1.5411 |
| 8.0 | 600 | 900 | 0.2157 | 0.2157 | 1.7254 |

**For the C30 anchor** (PR = 3.8; cold-side mean ≈ 510 K, hot-side mean ≈ 723 K): the optimum is
**ΔP_cold/ΔP_hot ≈ 1.37 in absolute terms**, i.e. **δ_c/δ_h ≈ 0.36 in relative terms — about 27 % of
the Δp/p budget belongs to the cold side and 73 % to the hot side.** That is a directly testable
number, and it matches practice: the hot side of a recuperator carries the large volumetric flow at
the low pressure level and is where the relative loss naturally accumulates.

### 4.4 Verdict

**The literal claim is true only inside an assumption box that Phy-HX deliberately leaves open.**
`ΔP_c/ΔP_h` is *"a function only of cycle properties"* **only if** the two sides share a surface
family, share their heat-transfer-area allocation, share fin efficiency, and have `j`/`f` in the
same regime. The moment the two sides are allowed different surfaces or different areas — which
`phyhx-1` explicitly allows via `stages → surface_side[2]` — the factor `Φ` stops being a cycle
property and becomes a **geometry** property. Imposing the equality on θ would therefore silently
**forbid asymmetric recuperators**, a whole region of the design space.

More fundamentally: the relation is a **stationarity (KKT) condition of an optimum**, not a physical
constraint. Stevens & Baelmans obtain it by *solving* an optimization; their own framing confirms
this — they use it as a **simplification of the search**, validated to ~1 % against the full
multi-dimensional optimization. A Pareto front, by construction, visits points that are **not** the
scalar optimum. Applying an optimality condition as a hard equality on such a front is a category
error: it presupposes the very ε-vs-ΔP weight that the front exists to expose.

| Candidate verdict | Assessment |
|---|---|
| **Equality that reduces dim(θ)** | **NO** — it is an optimality condition, and it is not a pure cycle function once the two sides may differ. |
| **Inequality / hard constraint** | **NO** — there is no physical bound here; nothing is violated by a non-optimal split. |
| **Unproven** | **NO** — it is proven, and re-derived here in closed form, verified numerically, and it passes the roadmap's own PR→1 degeneration test. |
| **Optimality condition + a real objective-space reduction** | **YES — this is the verdict.** |

**And there *is* a genuine reduction, just not the one report 07 expected.** §4.2 proves an **exact
first-order equality**: the cycle penalty depends only on `δ_c + δ_h`. That collapses **two pressure
objectives into one scalar**, with a legitimate exchange rate against ε supplied by the twin
derivatives (0.35 / 0.33). The reduction is in the **objective**, not in **θ** — and that is the
better outcome, because it simplifies the optimizer without amputating the design space.

> **DECISION Q4** — `[?]`-b of report 07 is **closed** as **"optimality condition, not constraint"**.
> Three concrete changes:
> 1. **`g13` is re-typed.** It currently reads *"ΔP_cold/ΔP_hot split — **equality** tied to PR ⇒
>    **reduces dim(θ)**"*. It becomes a **diagnostic, non-binding** entry: *"the recommended design
>    is reported together with `ΔP_c/ΔP_h ÷ (PR·T_c/T_h)^(1/3)`; a value outside [0.7, 1.4] is
>    flagged in the report as a possibly non-stationary split, and is never an infeasibility."*
>    **dim(θ) is unchanged.** No dimension is removed from the optimizer.
> 2. **The pressure objective collapses to one scalar.** Phy-HX optimizes on
>    `Σδ = ΔP_c/p_c + ΔP_h/p_h`, not on two independent ΔP objectives, with the scalar cycle merit
>    `Δη ≈ 0.35·Δε[pt] − 0.33·Δ(Σδ)[pt]` for the recuperator, exactly as §6 of the roadmap already
>    intends. Per-side ΔP budgets remain as `g` (they are envelope limits, not objectives).
> 3. **Two new tests, both cheap.** (a) *Cycle-indifference test*: moving a fixed amount of relative
>    loss from the cold side to the hot side must leave the predicted cycle efficiency unchanged to
>    first order (< 0.02 pts) — this asserts §4.2 inside `physics_hx.py`.
>    (b) *Stationarity test*: on the symmetric benchmark, the free optimum of `Σδ` at fixed UA must
>    reproduce `ΔP_c/ΔP_h = [PR·(T_c/T_h)]^(1/3)` to ≤ 2 %, and must degenerate to 1.00 at PR = 1
>    with T_c = T_h — a free check that the optimizer is actually finding optima.
> The closed-form relation is additionally used as the **warm start** of the recuperator optimizer.
> F-07 is upgraded to `[S]` for its claim (abstract read, DOI verified) and the working relation is
> `[M]` — **our own derivation, numerically verified, not copied**, as report 07 §9.1 required.

---

## 5. Artefacts and reproduction

| Item | Where |
|---|---|
| EVAP-COND 5.0 installer (76 757 262 B), extracted MSI/CAB payload (373 files) | `scratchpad/evapcond5.zip`, `scratchpad/ec5/` — **hash and record in the F0.2 manifest, then discard the payload** |
| ΔP-split verification script (closed form vs. numeric optimum) | `scratchpad/dp_split.py` — **promote into `tests/` as the F1 stationarity test** |
| Bacellar 2014 (Purdue 1410) PDF + extracted text | `scratchpad/purdue1410.pdf`, `scratchpad/purdue1410.txt` |
| Seo et al., Entropy 18(1):15 PDF + text | `scratchpad/pshe_entropy.pdf`, `scratchpad/pshe_entropy.txt` |
| Yang et al., Energies 16(24):7977 PDF + text | `scratchpad/cwpsr.pdf`, `scratchpad/cwpsr.txt` |

**Follow-on tasks this report creates for F0.2**
1. Transcribe the **26 Bacellar bare-tube constants** into `validation/data/` with the five reference
   descriptors attached, plus a regression test against the paper's own accuracy table.
2. Transcribe the **Seo et al. PS closure** (5 equations + geometry + D_h derivation A_c·4·L_f/A_s)
   with its water-only provenance recorded in the `source` field.
3. Fetch **Bacellar's DRUM dissertation** (doi `10.13016/M26R84`) for the 0.5–2.0 mm constants —
   this is the only remaining open route to the sub-2 mm box without paying Elsevier.
4. Build the **EVAP-COND case bench**: one golden case from the shipped example (smoke test), then
   the HX-7 grid; mirror it on HPDM for the cross-oracle comparison.
