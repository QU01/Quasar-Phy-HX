# F0.2 — HX-2 and HX-3 transcription: the two raw-data cases

**Phase**: F0.2 (table transcription) · **Cases**: HX-2 (NASA MEMO 4-30-59E) and
HX-3 (NISTIR 3959, with siblings 3941 and 3965) · **Date**: 2026-08-27 ·
**Status**: transcribed and QA-crossed. HX-2 **8 green / 4 amber**, HX-3
**8 green / 4 amber**, siblings **5 green / 3 amber**. Three open `[?]` blocks,
all named in §8.

**Deliverables** (schema `phyhx-case-1`, ASCII-only, LF, `indent=2`):

| File | Bytes | Runs | QA checks | Marked leaves | Verified |
|---|---:|---:|---:|---|---:|
| `validation/data/hx2_memo43059e.json` | 127 853 | **79** | 12 | 776 — **767 [V] · 3 [M] · 6 [?]** | 98.8 % |
| `validation/data/hx3_nistir3959.json` | 168 076 | **53** | 12 | 984 — **967 [V] · 1 [M] · 16 [?]** | 98.3 % |
| `validation/data/hx3b_nistir3941.json` | 9 649 | 0 | 3 | 29 — **29 [V]** | 100 % |
| `validation/data/hx3c_nistir3965.json` | 12 610 | 0 | 2 | 40 — **40 [V]** | 100 % |

> **Neither case needed a single curve digitised.** Both sources publish their
> raw data as printed numerics. What they *did* need is the thing the roadmap
> §2 promised instead of a digitisation budget: **transcription with a second
> printed place**. In HX-2 the second place is arithmetic — the report prints
> `w`, `Δp`, `T_b`, `p₁`, `η₀` *and* the `f`, `Re`, `Nu/Pr^0.4` it derived from
> them, so every derived column can be recomputed from the raw columns on the
> same row. In HX-3 the second place is a different table — Table 5 reprints the
> mass flow of every heated run, and Table 4 reprints the uncertainty ranges
> that Table 3 lists point by point. Neither cross-check is a copy of the first.
>
> Both PDFs carry an OCR text layer and **in both cases it is unusable for the
> tables** (HX-2: the two Table II pages are printed rotated 90° and OCR to
> gibberish; HX-3: the NTRS copy is a scan of an NTIS microfiche reproduction).
> Every number below was read from a rendered page image at 4–14× zoom.

---

## 1. The four documents

| | **HX-2** | **HX-3** | **HX-3b** | **HX-3c** |
|---|---|---|---|---|
| Report | NASA MEMO 4-30-59E | NISTIR 3959 | NISTIR 3941 | NISTIR 3965 |
| Title | *Experimental Investigation of Gas-Side Performance of a Compact Finned-Tube Heat Exchanger* | *Heat Transfer in a Compact Heat Exchanger Containing Rectangular Channels and Using Helium Gas* | *Heat Transfer in a Compact Tubular Heat Exchanger with Helium Gas at 3.5 MPa* | *Heat Transfer and Pressure Drop in a Compact Pin-Fin Heat Exchanger With Pin Orientation at 18° to the Flow Direction* |
| Author / date | Louis Gedeon, NASA Lewis; written 23 Feb 1959, issued May 1959, **declassified 13 Jul 1961** | Douglas A. Olson, NIST Boulder, Jan 1991 | Olson & Glover, NIST Boulder, Jun 1990 | Douglas A. Olson, NIST Boulder, Feb 1991 |
| Sponsor | NASA (nuclear aircraft / nuclear space vehicle) | NASA Langley, contract L74000 (**NASP**) | same | same |
| NTRS ID | 19980228288 | 19910018192 | 19910008007 | 19910020213 |
| Local file | `validation/sources/memo43059e.pdf` | `nistir3959.pdf` | `nistir3941.pdf` | `nistir3965.pdf` |
| SHA-256 | `66ab19a16cebc1e13f378e48fb3baf0ef8ad42b6c5d1a3612ecfe9bb77dd67a7` | `8c85ce719ef19106758ad9780bfab6cb3614ab971ba46173d8bf44feb16d89ff` | `fa870200a9e7d6d082e24190509f821fe75390e1124c752abedcc250849ea7f9` | `58beebf4989163562246f66ff4bc3cf37ad5ae3871ab5669a3b10f6307d732d6` |
| Bytes / PDF pages | 946 234 / 26 | 3 637 186 / 101 | 4 478 982 / 67 | 2 541 279 / 86 |
| Text layer | present, **unusable for the tables** | present, **unusable for the tables** | partly usable for prose | partly usable for prose |
| Rights | US Government work, public domain | US Government work, public domain | idem | idem |

All four were located and downloaded from NTRS. **The three NIST reports are on
NTRS**, which resolves closure item 6 of roadmap §3 (`NTRS 19910008007`) and
removes the need to hunt nvlpubs.nist.gov: `19910008007` is NISTIR 3941 and it
is open. Page-reference convention: report page first; for NISTIR 3959,
`PDF page = report page + 9`.

---

## 2. What HX-2 publishes

**The exchanger** (pp. 5–6): 144 Inconel tubes of 0.185 in O.D. × 0.025 in wall
in an **inline** array, 12 tubes per bank, three banks deep, 0.667 in
centre-to-centre both transversely and longitudinally. Fins **continuous across
each bank**, furnace-brazed, 0.010 in total thickness of 0.005 in copper clad
with 0.0025 in of type 310 stainless on each face, **15.3 fins per inch**.
Overall 16 × 8 × 8 in, two-pass cross-flow. Published areas: fin
`F = 198 ft²`, total `S = 204 ft²`, minimum free-flow `A = 0.557 ft²`,
equivalent diameter `D = 0.00730 ft`, flow length `L = 8 in`.

**The campaign** (p. 1): liquid **sodium** at 1400 °R nominal (a few check runs
at 1700 and 1960 °R), air inlet 510→1260 °R by burning JP, airflow
0.4→10.5 lb/s, **Re ≈ 300 to 9000**, maximum `T_s/T_b = 1.45`. Heat balance
closes within 10 %, most of it within 5 %.

**The data**, both printed, no curve involved:

| | Contents | Rows | Where |
|---|---|---:|---|
| **Table I** | isothermal pressure drop: `T_b`, `p₁`, `w`, `Δp₁₋₂`, `f`, `Re` | **34** | p. 14 (PDF 16) |
| **Table II** | heat transfer: `T_s/T_b`, `T_b`, `ΔT_air`, `T_s`, `ΔT_Na`, `p₁`, `Δp₁₋₂`, `w`, `f`, `ρ_f V D/μ_f`, `Nu_f/Pr_f^0.4`, `η₀` | **45** (25 + 20) | pp. 15–16 (PDF 17–18), printed rotated 90° |

**79 experimental points**, not the "~85" that report 06 §2.2 quotes. The
printed Table I holds **34** rows, not 40. Corrected here against the page
image; report 06 should be amended.

### The statement that makes HX-2 a hard case

Three separate places, all captured verbatim in the JSON with page numbers:

- p. 2 (Introduction): *"The data of this report did not coincide with known
  heat-transfer and friction-factor correlations, nor with data of other
  extended-surface heat exchangers of similar design."*
- p. 12 (Discussion): *"The data of this investigation were lower than the
  results given in references 5 and 6."* — Jameson (Trans. ASME 67(8) 1945
  p. 633) and Gunther & Shaw (same volume, p. 643). **The sign is published**:
  the measurements sit *below* the accepted correlations.
- p. 12: *"Heat-transfer and pressure-drop data of many different compact heat
  exchangers may be found in reference 7. Because the geometry of the heat
  exchangers in reference 7 did not coincide with that used herein, the fact
  that the present data did not agree with the results of reference 7 is not
  entirely surprising."* — and **reference 7 is Kays & London, *Compact Heat
  Exchangers*, National Press, 1955**, i.e. the first edition of the very
  catalogue Phy-HX cannot redistribute.

A fourth statement matters for the model rather than the verdict, p. 12:
*"Although it is not very satisfying to have different correlations for
heat-transfer and friction-factor data (the density of Reynolds number was
based on different temperatures), a common correlation could not be achieved."*
The mixed convention of §4 is not an oversight; the author tried to remove it
and failed.

---

## 3. What HX-3 publishes

**The specimen**: **12** parallel rectangular channels machined into a flat
piece of commercially pure nickel with a brazed cover plate. `h_c = 0.559 mm`,
`w_c = 3.175 mm`, `D_h = 0.9503 mm`, `L = 15.24 cm`, `W = 7.86 cm`,
`A_n = 119.2 cm²`, `A_w = 136.6 cm²`, `A_f = 0.2129 cm²`. `L/D_h = 160` and
`4fL/D_h ≈ 3`. A radiograph (fig. 4) shows **partial blockage of the outer
channels by braze fillets**.

**The campaign**: nine experiments, helium at **3.5 and 7.0 MPa**, radiant
heating on one face at **0 to 77 W/cm²**, `ṁ = 2.37 to 40.98 kg/h`, Re from
1400 to 23 900 (abstract) or 28 000 (summary — see §6). Gas 291→710 K, peak
specimen 784 K.

**The data**:

| Table | Contents | Extent | Where |
|---|---|---|---|
| **1** | uncertainty of the measurements and the gas property functions, **95 % interval** | 11 rows | p. 21 (PDF 30) |
| **2** | geometry + the nine experiments (date, pressure, heater voltage, heat flux, flow range, Re range) | 9 rows | p. 22 (PDF 31) |
| **3** | **"data tables for all experiments"** — one page per run: a run header, a 7-row hot-side temperature block, and a 25-row insulated-side block with `x, y, T_w, T_f, T_aw, P, V, Re, Pr, h, Nu, Nu_m` plus five per-point uncertainties | **53 pages** | pp. 23–75 (PDF 32–84) |
| **4** | uncertainty of the analysis parameters and the derived quantities | 11 rows | p. 76 (PDF 85) |
| **5** | **predicted flow distribution**: `ṁ_c·n/ṁ` in each of five spanwise regions, for all 34 heated runs | 34 rows | pp. 77–78 (PDF 86–87) |

**What was transcribed in this pass**: Tables 1, 2, 4 and 5 in full; **all 53
run-level headers of Table 3** (`T_A`, `T_B`, `ṁ`, `P₀`, `P₀−P₁`, heater
voltage, and then `f` with its uncertainty for the 19 unheated runs of
experiments 1–2, or `Q_t` with its uncertainty for the 34 heated runs); and the
complete `y/W = −0.04` station profile of the **reference run** (experiment 8,
13.84 kg/h, printed p. 69) — the run the report itself plots in figures 7–10,
so it carries printed judges of its own.

**What was not**: the per-station blocks of the other 52 pages, roughly
22 000 further numbers. Declared `[?]` in §8, not hidden.

### The structural fact of Table 3 that changes the plan

**The heated runs do not publish `f`. They publish `Q_t`.** The friction dataset
of HX-3 is the **19 unheated runs of experiments 1 and 2** — nine at 3.5 MPa and
ten at 7.2 MPa — and the report states there is *no dependence of f on the
pressure level*. Everything the roadmap says about A1-f and A4 against HX-3
rests on those nineteen rows plus the correlation fitted to them.

---

## 4. The convention differences, spelled out

This is the block report 06 §9.4 item 2 warned about. **Both are correct in
their own source, and they are mutually incompatible.** They are stored in the
`conventions` object of each JSON so that the comparator carries them as *case
data*, never as a global constant.

| | **HX-2 (MEMO 4-30-59E)** | **HX-3 (NISTIR 3959)** |
|---|---|---|
| Properties in **Re** | **film**: `ρ_f V D/μ_f`, both `ρ` and `μ` at `T_f` | **bulk**: `ρ V D_h/μ` at the local `T_f` (bulk fluid) |
| Properties in the **heat-transfer group** | **film**: `c_p`, `μ`, `k` all at `T_f` | **bulk** |
| Density inside **f** | **bulk**: `ρ_av` at `T_b` and the mean pressure, *not* re-evaluated at `T_f` | bulk (single basis, no split) |
| `T_f` | `T_f = T_s − 0.5·ΔT_m` (a *film* temperature between wall and gas) | `T_f` **is** the local bulk fluid temperature — the same symbol means the opposite thing |
| `D_h` | **`4·A·L/S`** — flow length, minimum free-flow area, total surface. Not `4A_c/P` | `2·w_c·h_c/(w_c + h_c)` — the standard rectangular-duct form |
| `f` definition | `f = Δp_fr / [ (G²/(2 g ρ_av)) · (S/A) ]`; `L/D` replaced by `S/A = 366.25`; inlet and exit losses **included** in `Δp_fr`; momentum term subtracted | from `P₀−P₁` with the **tap-channel** flow rate (adjusted for maldistribution by the Appendix-B method) before `f` is formed |
| Wall-temperature correction | **none** | **`Nu_m = Nu·(T_w/T_f)^0.55`** |
| Fin efficiency | `η₀` **published point by point** (0.70–0.93) and declared not exactly known | not applicable (no fins) |
| Units | US customary (°R, lb/ft², lb/s, in. water, ft) | SI (K, kPa, kg/h, W, mm) |
| Valid window | *"the majority of the data … was obtained in what may be classified as the transition region"* | `0.2 < x/L < 0.8` and `y/W = −0.04`; outside it wall conduction to the manifolds invalidates `h` and `Nu` |

### The exponent is 0.55, not 0.5 — and its sign flips

Roadmap §1.8 and report 06 §9.4 both say HX-3 "corrects Nu with
`(T_w/T_f)^−0.5`". The published convention is:

- nomenclature and eq (17)/(21): **`Nu_m = Nu·(T_w/T_f)^0.55`** — positive
  exponent, `Nu_m` on the left;
- eq (22), the same statement rearranged: `Nu = 0.0298·Re^0.7685·Pr^0.6·(T_w/T_f)^−0.55`
  — negative exponent, the correlation on the right.

Verified numerically, not just read: recomputing `Nu·(T_w/T_f)^0.55` from the
printed `T_w`, `T_f` and `Nu` of the 13 stations of the reference run reproduces
the printed `Nu_m` with **mean +0.03 %, rms 0.53 %**. With 0.5 the residual
would be about −1 % at the hot end and −2.5 % at the cold end. NISTIR 3941 prints
the same definition in its nomenclature, and NISTIR 3965 says explicitly that
*"the power on the temperature ratio term was assumed to be the same as for the
tube and channel specimen data, −0.55."* **The exponent is a family constant of
the NIST triple; `CONVENCIONES.md` should carry 0.55, and it should carry the
sign together with the side of the identity it belongs to.**

### The `D_h = 4σ/β` identity does not hold in HX-2's units

Roadmap §4 F1.2 asserts `D_h = 4σ/β` as a test. HX-2's own definition is
`D = 4AL/S`, and recomputing it gives **0.007283 ft against the published
0.00730 ft (−0.23 %)**. The two forms agree here because `4AL/S = 4·(A/A_fr)/(S/V)`
when the free-flow area is uniform along `L`; the point for F1 is that
**the test must be written against the case's own declared `D_h`**, and HX-2
supplies both the definition and the value to assert it with.

---

## 5. Transcription QA

Every residual below is *two printed statements disagreeing*, never a graph
reading. Air properties for the HX-2 recomputations are Sutherland `μ`, the
standard `k(T)` form and a tabulated `c_p(T)` — **not** the NBS Circular 564
tables the author used in 1959, so a systematic residual of one or two percent
is expected and is a property of the check, not of the data.

### HX-2 — NASA MEMO 4-30-59E

| # | Check | Second printed place | Residual | Status |
|---|---|---|---|---|
| 1 | Row count | printed table extent | Table I 34 + Table II 45 = **79** | green |
| 2 | `D_h` identity `4AL/S` | published `D = 0.00730 ft` | `0.007283 ft`, **−0.23 %** | green |
| 3 | Table I `Re` from `w, A, D, μ(T_b)` | printed `Re` column | n=34, mean **−0.25 %**, rms **0.37 %**, −1.20…+0.45 % | green |
| 4 | Table I `f` from `Δp, w, p₁, T_b` with `f = 2gρ_av Δp_fr/(G²·S/A)` | printed `f` column | n=34, mean **−1.49 %**, rms **1.98 %**, −7.69…+1.09 % | green |
| 5 | Table II film `Re` from `G·D·(T_b/T_f)/μ(T_f)` | printed `ρ_f V D/μ_f` | n=40, mean **−0.56 %**, rms **0.91 %** | green |
| 6 | Table II `f` with **bulk** density and momentum subtracted | printed `f` | n=40, mean **−3.00 %**, rms **3.66 %** | green |
| 7 | Table II `Nu_f/Pr_f^0.4` from `w, ΔT_air, ΔT_m, η₀, S` and air properties at `T_f` | printed column | n=40, mean **+0.84 %**, rms **1.37 %**, −3.07…+3.01 % | green |
| 8 | `T_s/T_b` recomputed from the printed `T_s` and `T_b` | printed ratio column | 44 of 45 rows within **−0.44…+0.40 %** | amber (see 12) |
| 9 | `η₀` monotone with `Re` | — | 0.93 at `Re_f`=219 down to 0.70 at 5773, monotone to ±0.01 over 45 rows | green |
| 10 | Table II rows 14–15 (p. 15): printed `Re` has **five** digits | film-`Re` identity | printed 10379 and 11410 vs identity **1036** and **1138** — leading four digits agree to 0.3 % | **amber** |
| 11 | Table II last row of p. 15: printed `p₁ = 1040 lb/ft²` | solving the printed `f` for `p₁` | identity gives ≈ **1.05 × 10⁴**; every comparable run sits at 7.9 × 10³ … 1.4 × 10⁴ | **amber** |
| 12 | Table II last row of p. 16: `T_s/T_b` off by **−4.54 %** | ratio identity **and** the `Nu` identity | with `T_s = 1381` the ratio gives 1.0502 (printed 1.05) and the `Nu` identity closes to **+1.1 %** instead of **+2010 %** | **amber** |

Checks 3–7 are what *prove* the convention block of §4 rather than merely
quoting it. Check 4 closes only if the friction factor uses `S/A` and not
`S/(4A)`, and only if the density is at `T_b`. Check 5 closes only if the
Reynolds properties are at `T_f` **and** the velocity in `ρ_f V D` is the *bulk*
velocity `w/(A ρ_b)`. Running both on the same row is the numerical proof of
the mixed convention.

**Checks 10, 11 and 12 are printing errors in the source, not transcription
slips.** All three cells were re-rendered at 10× and the glyphs are exactly as
transcribed: `10379`, `11410`, `1040`, `1318`. Two independent identities point
the same way in each case. The values are stored **as printed** with mark `[?]`
and a `printed_anomaly` list; the reconstruction is recorded beside them
(`T_s_reconstructed = 1381`) but **not substituted**. A comparator that consumes
these four leaves without the correction will produce nonsense, which is
precisely why they carry `[?]`.

A fifth cell, row 12 of p. 16, is cut at half-height by the scan: `T_b = 1059`
and `T_s = 1215` are confirmed by their own printed ratio (1.147 → 1.15), but
`ΔT_air = 173` and `ΔT_Na = 193` are read from the upper half of the glyphs only
and carry `[?]` (175 / 195 cannot be excluded).

### HX-3 — NISTIR 3959

| # | Check | Second printed place | Residual | Status |
|---|---|---|---|---|
| 1 | Run count | printed extent pp. 23–75 | **53** headers, PDF pp. 32–84 | green |
| 2 | `ṁ` of every heated run | **Table 5**, `ṁ` column | **34 of 34 exact** after correcting two first-pass reads (p. 58 14.98→**14.90**; p. 61 40.06→**40.04**) | green |
| 3 | `Q_t` against `q″_normal · A_n` | heat flux of Table 2 | n=34, mean **+0.41 %**, rms **2.51 %**, −8.01…+3.44 % | green |
| 4 | heater voltage of every run | nominal of Table 2 | max deviation **0.16 pt** of full scale over all 34 heated runs | green |
| 5 | geometry closure of the printed `n` | printed `A_f`, `A_w`, `D_h` | with `n = 12`: `A_f = 0.2130 cm²` (printed 0.2129), `A_w = 136.6 cm²` (printed 136.6). With `n = 20` both miss by 67 % | **amber** |
| 6 | `Nu_m` against `Nu·(T_w/T_f)^0.55`, 13 stations of the reference run | printed `Nu_m` column | mean **+0.03 %**, rms **0.53 %** | green |
| 7 | reference-run inlet/outlet velocity | narrative p. 12: *"inlet velocity was 18 m/s and … outlet velocity was 38 m/s"* | printed table: **17.45** and **38.04 m/s** | green |
| 8 | reference-run `U_Re` column | Table 4: 11.3 % | **11.27 %** on every station | green |
| 9 | reference-run `U_h`, `U_Nu` inside `0.2 < x/L < 0.8` | Table 4: 5.9–12.9 % and 7.6–13.8 % | transcribed **5.90–12.46 %** and **7.68–13.40 %** | green |
| 10 | unheated `f` against eq (18) `f = 0.05058·Re^−0.2307` with `Re` rebuilt from `ṁ` | the report's own fit, σ = 1.26 % | n=13 (Re>5000), mean **−9.9 %**, **spread about the mean 4.2 pt** | green |
| 11 | Re envelope, abstract vs summary vs Table 2 | itself | abstract **1400–23 900**, §5 **1400–28 000**, Table 2 per-experiment to 28 000 — **17 % apart on the upper end** | **amber** |
| 12 | legibility of the microfiche reproduction | — | 2 leaves illegible, 5 partly smudged; 51 of 53 mass flows confirmed by a second printed place | **amber** |

Check 10 needs a word. The *mean* offset is not the check: the report forms `f`
and `Re` with the flow of the channel where the pressure taps sit, which its own
Appendix-B analysis puts about 7 % above the average, and a single helium
viscosity is used here in place of the McCarty function. The **spread** is the
check — a wrong digit in `f` or `ṁ` would throw one point out by tens of
percent, and none is.

Check 5 is a real correction to the source. **Table 2 of NISTIR 3959 prints
"Number of Channels n = 20". It is wrong.** The abstract says twelve, the
printed `A_f = 0.2129 cm²` equals `12·h_c·w_c` and the printed
`A_w = 136.6 cm²` equals `2·12·(w_c+h_c)·L`; with 20 both miss by 67 %. Stored
as `number_of_channels_printed = 20 [?]` and
`number_of_channels_corrected = 12 [M]`. NISTIR 3941's own `n = 20` *is*
self-consistent (`A_f = 20πD²/4 = 0.16214` against a printed 0.1621), which is
what made the 3959 value diagnosable rather than merely suspicious.

---

## 6. HX-3's phenomena, with the numbers the criteria need

Stored in the `phenomena` block of `hx3_nistir3959.json`.

### Maldistribution — the anchor of A8(b)

| Quantity | Value | Where |
|---|---|---|
| Span quoted by the report | **+12 % / −19 %** | pp. 12–13 |
| Middle-channel excess, **low** flow (expt 3) | **+3.2 %** | p. 13 |
| Middle-channel excess, **high** flow (expt 6) | **+11.8 %** | p. 13; Table 5 region 3 = 1.1178 at 40.98 kg/h |
| Outer-channel deficit, maximum | **−19.0 %** (expt 6, high flow) | p. 13 |
| Region-level minimum in Table 5 | 0.8752 (expt 8 at 40.88 kg/h) | Table 5 |
| Example, expt 8 at 13.8 kg/h | middle **+7.3 %**, outer **−8.2 %** | p. 13 |
| Residual uncertainty **after** the Appendix-B correction | **±5 %** | p. 11 |
| Trend | **grows with mass flow**, consistent with the non-linearity of Δp vs flow | p. 13 |
| Cause | partial blockage of the outer channels by braze fillets (fig. 4); manifold anomalies possible | p. 13 |
| Consequence if ignored | in the centre channel `T_f` and `Nu` too high, `Re` too low | p. 13 |
| Ranking | *"The largest contributor to the uncertainties in T_f, h, and Nu was the flow distribution uncertainty"* | p. 11 |

Table 5 is transcribed in full — 34 runs × 5 regions — with the region
boundaries in `y/W` and the temperature-probe locations. **A8(b) can now be
scored against a distribution, not against a single ± number.**

The sibling comparison sharpens it further: the **same rig** measured **< 2 %**
non-uniformity on the pin-fin specimen (NISTIR 3965 p. 17), and the report names
the mechanism — *"the high pressure drop in the pin-fin specimen will cause the
inlet and outlet distribution manifolds to produce more uniform flow"*. On the
tubular specimen (NISTIR 3941 p. 10) it could not be measured at all. So
maldistribution across the triple is **a system property set by the core-to-
manifold resistance ratio**, not a fixed penalty — and Phy-HX's
`manifold_quality` parameter has to reproduce that, not a constant.

### The friction-factor discrepancy — the anchor of A4's tolerance band

| Quantity | Value |
|---|---|
| Fitted correlation | **`f = 0.05058·Re^−0.2307`**, Re > 5000 |
| σ of the fit | **1.26 %** |
| Discrepancy vs Kármán-Nikuradse | **27–30 % LOWER** |
| Estimated uncertainty in the measured `f` | **17–18 % for Re > 4000** |
| Mechanism | **`f ∝ h_e³`**, so `U(f) = 3·U(h_e)` |
| `U(h_e)` assumed | **0.025 mm** |
| Why unmeasurable | the channel height cannot be measured after brazing without sectioning the specimen |
| Closure | *if `h_e` were larger by twice the uncertainty, `f` would be 27–30 % greater* — **the whole discrepancy fits inside the post-braze tolerance** |
| Competing cause 1 (the author's favourite) | the "shortness" of the specimen: `L/D_h = 160`, `4fL/D_h ≈ 3`, dynamic head **23–36 % of the total Δp**; a burr on a pressure tap shifts the reading by one or more dynamic heads. **Not included in the uncertainty analysis.** |
| Competing cause 2 | a neglected entrance length of ~20 `D_h` |
| Ceiling for A4 | predicting Δp **with** heating from the unheated `f`: **error < 10 % for most points, evenly scattered about 0 %** |

Note carefully: the report gives **three** candidate causes and puts its own
money on the second. Report 06 §2.5 records only the first. The JSON carries all
three, because A4's band and A4's *explanation* are different obligations.

### Heat transfer

`Nu_m = 0.0298·Re^0.7685·Pr^0.6` (Re > 10 000, σ **2.6 %**, Pr 0.662–0.666),
equivalently `Nu = 0.0298·Re^0.7685·Pr^0.6·(T_w/T_f)^−0.55`. Wall-to-fluid
property variation up to **26 %**. Temperature ratio 1.06–1.41, making `Nu_m`
**3–21 %** higher than `Nu`; *without* the correction the data fall **20 %**
below the accepted correlations at the highest ratio. `U(Nu) = 7.6–13.8 %`.
Heated-side minus insulated-side temperature **38–44 K**. Wall temperatures in
the **first 20 % and last 20 %** of the heated zone are dominated by conduction
to the manifolds and `Nu` cannot be formed there.

### The three-geometry Δp comparison — the sharpest A9 test in the dataset

NISTIR 3965 p. 14, one paragraph, one rig, essentially one flow rate and one
pressure:

| Specimen | Δp | at |
|---|---:|---|
| **pin-fin** (18°) | **1296 kPa** (188 psi) | 31.1 kg/h, 3.4 MPa |
| **tubular** | **75 kPa** | 31.0 kg/h, 3.4 MPa |
| **rectangular channel** | **51 kPa** | 30.6 kg/h, 3.5 MPa |

A factor of **25** in pressure drop across three surfaces measured by the same
operator on the same day-scale with the same helium. And the fitted leading
coefficients tell the same story: `0.8561` (pin-fin) vs `0.07532` (tube) vs
`0.05058` (channel) — a factor of 11 to 17 in `f` at fixed `Re`. **A9 forbids a
per-family coefficient; this triple is where that prohibition either holds or
visibly fails.**

---

## 7. What this pass changes in the plan

1. **HX-2 has 79 points, not ~85.** Report 06 §2.2 and §9.1 quote 40 + 45;
   Table I holds 34. The Re span is unchanged (300→9000 isothermal, 300→6000
   with heat transfer), so A1 and A3 keep their coverage.
2. **The Nu correction exponent of HX-3 is 0.55, not 0.5**, and it appears with
   both signs depending on which side of the identity carries it. Roadmap §1.8,
   report 06 §9.4 item 2 and `docs/CONVENCIONES.md` all need the correction.
3. **NISTIR 3941 and 3965 are on NTRS** (19910008007 and 19910020213) and are
   open. Closure item 6 of roadmap §3 and search item 4 of report 06 §10.2 are
   both resolved: the three specimens do have the same table structure, the same
   uncertainty method and the same temperature-ratio convention, so **A9 gains
   its clean witness**.
4. **The friction dataset of HX-3 is 19 rows, not 53.** The heated runs publish
   `Q_t`, not `f`. Any plan that assumed 53 friction points has to be rescoped.
5. **Maldistribution is not a constant.** +12 %/−19 % on the channel specimen,
   < 2 % on the pin-fin specimen, unmeasurable on the tubular one — same rig.
   A8(b)'s listón should be written against the *mechanism* (core vs manifold
   resistance) and not against the single channel-specimen number.
6. **HX-2 constrains the surface, not the machine.** The report gives no
   sodium-side data and assumes the sodium film and the wall are negligible. It
   is a `j`/`f` case for A1 and A3; it is **not** a UA case and must not be
   counted toward A2.
7. **Four printed cells of HX-2 and one of HX-3 are wrong in the source.** They
   are marked, not silently repaired. `build_dataset.py` and the comparator must
   both refuse `[?]` leaves rather than consume them.

---

## 8. Remaining `[?]`

| # | Open item | Why it is open | Cost to close | Blocks |
|---|---|---|---|---|
| 1 | **The 52 remaining per-station blocks of NISTIR 3959 Table 3** (~22 000 numbers: `x, y, T_w, T_f, T_aw, P, V, Re, Pr, h, Nu, Nu_m` + 5 uncertainties per point) | this pass transcribed the 53 run headers, Tables 1/2/4/5 and the reference-run profile; the rest is a bulk vision-transcription job on a degraded microfiche scan | large but mechanical; ~110 page-image reads | the **point-level** side of A1-`j` for HX-3. Until then the heat-transfer side of HX-3 must be scored against the published correlations eq (21)/(22) with their σ = 2.6 %, which is an `oracle_agreement`, **not** a point-by-point validation |
| 2 | **NISTIR 3941 Table 3** (printed pp. 19–44) and **NISTIR 3965 Table 3** (pp. 23–53) | same reason; the siblings were transcribed at the level of geometry, conditions, correlations, uncertainties and phenomena | medium | the per-point form of A9. The *correlation-level* form of A9 (three fitted `f` and three fitted `Nu_m`, plus the 25× Δp spread of §6) is already available and is arguably the sharper test |
| 3 | **Two illegible leaves of NISTIR 3959**: `ṁ` of the run on p. 31 (PDF 40) and `P₀` of the run on p. 75 (PDF 84) | genuinely destroyed in the NTIS microfiche reproduction | needs a cleaner scan (nvlpubs.nist.gov or the NIST TRC) | nothing structural — `ṁ` is bracketed by the `f`-correlation identity at ≈ 16.2 kg/h and `P₀` by Table 2 at 7010 kPa nominal, but neither is substituted |
| 4 | **Five partly smudged leaves of NISTIR 3959** (`T_B`/`P₀`/`Δp` of PDF pp. 70, 71, 77, 83, 84) | ink bleed in the source scan | same | nothing structural |
| 5 | **HX-2 rows 14–15, 25 (p. 15) and 45 (p. 16)** | printing errors **in the source** — the glyphs are unambiguous at 10× and are internally contradicted by the report's own identities | nothing to fetch; the reconstructions are recorded | four leaves of 776. The comparator must skip `[?]` leaves |
| 6 | **HX-2 p. 16 row 12** (`ΔT_air`, `ΔT_Na`) | the printed line is cut at half-height in the scan | a cleaner scan of MEMO 4-30-59E | two leaves; `T_b` and `T_s` on that row are confirmed by their own ratio |
| 7 | **HX-3 Re envelope** — abstract 23 900 vs summary 28 000 | the source contradicts itself | nothing to fetch | nothing, provided the comparator takes `Re` **per run** and never from the quoted envelope. Both values are stored |
| 8 | **NISTIR 3941 Table 2 heat-flux column head** printed as `(W/m²)` while the values are `W/cm²` | printing error in the source, contradicted by its own abstract ("up to 54 W/cm²") | nothing to fetch | nothing; recorded with the correct unit and the printed header flagged |

None of these blocks A1, A3, A4, A8(b) or A9 at the level the roadmap actually
demands. Item 1 does bound how strong the HX-3 heat-transfer verdict may be
called, and that limit is written into the JSON's `notes` so it cannot be quietly
forgotten in F1.

---

## 9. Provenance of the numbers in this document

Every value in §§2–6 is either a printed leaf of the four JSON files or a
residual computed by `validation/work/f0_2_transcribe_hx2_hx3.py`, which is the
script that writes them. It is deterministic and re-runnable: it holds the transcribed
tables inline, recomputes every QA identity, and emits the JSON with
`json.dump(obj, f, indent=2, ensure_ascii=True)` and `newline="\n"`. It does not
touch `validation/data/MANIFEST.json` or `validation/build_dataset.py`; the
manifest must be regenerated separately so that its hashes cover these four new
files.

*Written for phase F0.2 of Phy-HX (QUASAR family), following the VV&UQ protocol
of the family: markers [V]/[S]/[M]/[?], every derived number cross-checked
against a second printed place, and source errors declared rather than
repaired.*
