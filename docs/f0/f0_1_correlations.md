# F0.1 — Closing the three correlation gaps (radiator / evaporator / recuperator)

**Project:** Phy-HX (QUASAR family) · **Phase:** F0.1 · **Date:** 2026-08-27
**Scope:** roadmap §3, F0.1 items 2 (Kroeger), 3 (Chang & Wang louvered + Wang plain/wavy), 5 (Kc/Ke).
**Upstream:** report `01_metodos_termicos_correlaciones.md` §2.4, §3.3, §3.9, §4.2.

## 0. Provenance marks

| Mark | Meaning as used in this document |
|---|---|
| `[V]` | Read in the primary source, **or** in an equation-complete open reproduction whose provenance is stated **and** confirmed by ≥2 mutually independent reproductions, at least one of which is *executable* source code. |
| `[S]` | Secondary. Seen in one or more open reproductions, but not in the primary and not independently confirmed to the `[V]` bar. |
| `[M]` | Model decision made by Phy-HX. Not from any source. Must be reported separately and never hidden inside a total. |
| `[?]` | Not closed. Value or form unknown, or sources disagree irreconcilably. |

> **Rule applied throughout, inherited from Phy-CT:** a constant seen once is `[S]`; seen twice consistently it is still `[S]` unless a primary or an executable open implementation backs it. Disagreements between reproductions are reported, never silently averaged.

## 0.1 Headline

- **Gap 1 (j side): closed.** The eight Chang & Wang exponents are confirmed by **four** independent reproductions, one of them executable open-source code. They move `[?]` → `[V]`.
- **Gap 1 (f side): NOT closed, and it must not be shipped.** The reproductions disagree on three symbols, and *no* reading of them survives a physical consistency test. Stays `[?]`. **A fully-sourced substitute exists** (§1.4) and is recommended.
- **Gap 2: closed to `[S]` with both limits verified numerically.** The `[M]` placeholder is **wrong in the λ→∞ limit by 50 effectiveness points**.
- **Gap 3: the negative finding is confirmed by direct source inspection.** Exact limiting forms are *derived* here and are `[V]`; the chart interior stays `[?]`.

---

# GAP 1 — Louvered-fin and plain-fin air-side correlations

## 1.1 What was actually opened

| # | Source | Access | What it gave |
|---|---|---|---|
| S1 | Zhang & Lang et al., *CFD Analysis on the Air-Side Thermal-Hydraulic Performance of Multi-Louvered Fin Heat Exchangers at Low Reynolds Numbers*, **Energies 2017, 10(6), 823**, doi [10.3390/en10060823](https://doi.org/10.3390/en10060823) | Open access CC-BY (PDF via `mdpi-res.com`) | Table 2, entries 4 & 5: full j and f |
| S2 | *Comprehensive Study of Heat Exchangers with Louvered Fins*, **IntechOpen chapter 53343** | Open access CC-BY | Eqs. 34–38: full j and f |
| S3 | *Plate fin heat exchanger design optimization and mass…*, MSc thesis, **Politecnico di Torino, webthesis 28843** | Open institutional repository | Eqs. 2.42–2.43: full j and f (symbols **adapted** by the author) |
| S4 | **Modelica Standard Library 4.0.0**, `Modelica/Fluid/Dissipation.mo`, functions `kc_flatTube_KC`, `kc_roundTube_KC` | Open source, 3-clause BSD | **Executable** j for flat-tube louver, round-tube louver/plain/slit/wavy; authoritative symbol definitions |
| S5 | *Measurement of Finned-Tube Heat Exchanger Performance*, MSc thesis, **Georgia Tech, repository.gatech.edu** | Open institutional repository | Wang plain-fin j & f (all constants); Wang round-tube louvered j & f (all constants); parametric ranges; accuracy statistics |
| S6 | `ht` **1.2.0** and `fluids` **1.3.1** (Caleb Bell, MIT) | Installed and inspected directly | **Negative:** no louvered-fin module exists (§1.6) |

**Primaries NOT read** (all Elsevier paywall): Chang & Wang 1997 IJHMT 40(3):533–544 (doi `10.1016/0017-9310(96)00116-0`); Chang, Hsu, Lin & Wang 2000 IJHMT 43:2237–2243 (doi `10.1016/S0017-9310(99)00289-6`); Chang et al. 2006 IJHMT 49:4250–4253 (doi `10.1016/j.ijheatmasstransfer.2006.04.012`); Wang, Chi & Chang 2000 IJHMT 43:2693–2700; Wang, Lee, Chang & Lin 1999 IJHMT 42:1945–1956.

## 1.2 Chang & Wang (1997) — flat-tube louvered fin, Colburn **j**  → `[V]`

Four reproductions, one executable. All eight exponents agree.

```python
# Chang & Wang (1997), IJHMT 40(3):533-544.  Flat-tube (corrugated) louver fin, AIR side.
# Confirmed by S1, S2, S3 and the executable S4 (Modelica kc_flatTube_KC).
#
# Symbols — authoritative definitions taken from the Modelica record kc_flatTube_IN_con (S4):
#   L_p     louver pitch                    [m]
#   L_l     louver length                   [m]
#   F_p     fin pitch  (= fin spacing + fin thickness) [m]
#   F_l     fin length                      [m]
#   T_d     tube depth (air-flow depth)     [m]
#   T_p     tube pitch                      [m]   (T_p = F_l + D_m)
#   D_m     MAJOR TUBE DIAMETER of the flat tube (tube height) [m]
#   delta_f fin thickness                   [m]
#   theta   louver angle                    [DEGREES]

C_J_RE   = -0.49    # [V]  Re_Lp
C_J_ANG  =  0.27    # [V]  (theta/90)
C_J_FP   = -0.14    # [V]  (F_p/L_p)
C_J_FL   = -0.29    # [V]  (F_l/L_p)
C_J_TD   = -0.23    # [V]  (T_d/L_p)      <-- see DISAGREEMENT note below
C_J_LL   =  0.68    # [V]  (L_l/L_p)
C_J_TP   = -0.28    # [V]  (T_p/L_p)
C_J_DF   = -0.05    # [V]  (delta_f/L_p)

def A_c(A_fr, F_l, F_p, delta_f, D_m):
    """Minimum free-flow area.  VERBATIM from Modelica kc_flatTube_KC (S4).  [V]"""
    return A_fr * (F_l - delta_f) * (F_p - delta_f) / ((F_l + D_m) * F_p)

def Re_Lp(m_dot, L_p, eta, A_c):
    return abs(m_dot) * L_p / (eta * A_c)          # [V] length scale is L_p, NOT D_h

def j_chang_wang_1997(Re_Lp, theta_deg, F_p, F_l, T_d, L_l, T_p, delta_f, L_p):
    return ( Re_Lp**C_J_RE
           * (theta_deg / 90.0)**C_J_ANG
           * (F_p     / L_p)**C_J_FP
           * (F_l     / L_p)**C_J_FL
           * (T_d     / L_p)**C_J_TD
           * (L_l     / L_p)**C_J_LL
           * (T_p     / L_p)**C_J_TP
           * (delta_f / L_p)**C_J_DF )

def h_air(j, Re_Lp, Pr, lambda_f, L_p):
    """Closure convention, VERBATIM from S4.  h = j * Re_Lp * Pr^(1/3) * lambda / L_p."""
    return j * Re_Lp * Pr**(1.0/3.0) * lambda_f / L_p
```

**Validity box**

| Item | Value | Mark |
|---|---|---|
| `Re_Lp` | **100 – 3000** (S1 "ReLp = 100−3000"; S4 raises `failureStatus` outside 100–3000) | `[V]` |
| operational sub-range of the underlying rigs | 100 – 700 (S1) | `[S]` |
| Fluid | air | `[V]` |
| Louver angle θ | ≈ 8° – 35° across the database | `[S]` |
| Sample size | **91 samples**, flat-tube louver fin | `[V]` |
| Accuracy | **89.3 % of the corrugated-louver-fin data within ±15 %, mean deviation 7.55 %** | `[S]` (publisher abstract, not the paper body) |

> ### ⚠ CORRECTION TO REPORT 01 §3.3 — a misattributed accuracy claim
> Report 01 records as `[V]`: *"base de datos de 91 muestras; la correlación describe el 95.5 % de los j y el 90.8 % de los f dentro de ±15 %."*
> **These two facts belong to two different papers.** The 91-sample database is Chang & Wang 1997 / Chang et al. 2000. The **95.5 % / 90.8 %** figures belong to **Wang, Lee, Chang & Lin (1999), IJHMT 42:1945–1956**, a *different* correlation for **round-tube** louvered fin-and-tube, developed on **49 samples** — confirmed independently by S5 (Georgia Tech thesis, verbatim: 49 coil configurations, j 95.5 %, f 90.8 % within ±15 %) and by the publisher abstract. Chang & Wang 1997's own figure is **89.3 % within ±15 %**.
> **Consequence:** the accuracy that made the louvered family attractive in report 01 is attached to the correlation in **§1.4 below**, not to Chang & Wang. §1.4 is also the one that is fully sourced. This changes which correlation Phy-HX should make its default.

**Disagreement found and resolved.** S1 (MDPI) prints the `T_d/L_p` exponent as **+0.23**; S2, S3 and the executable S4 all give **−0.23**. Resolved to **−0.23** — S4 is running code, and the analogous term in Kim & Bullard's correlation (`(F_d/L_p)^-0.235`, also in S1's Table 2) is negative. Treat S1's sign as a typesetting error.

**Residual symbol ambiguity (small, must be declared).** S2 and S3 write the fourth ratio as `F_h/L_p` ("fin height"), S1 and S4 as `F_l/L_p` ("fin length"). For a corrugated/sinusoidal louver fin these differ by `F_h = sqrt(F_l² − F_p²)` (S3, Eq. before 2.40), i.e. by <2 % for the tall thin fins of a radiator. **Phy-HX uses `F_l` (fin length)**, following the executable S4. Flag `G-HX-1`: emit both and assert the difference is <3 % for any accepted θ.

## 1.3 Chang et al. (2000) friction + the 2006 amendment → **stays `[?]`. Do not ship.**

### What is firmly established `[V]`

The 2006 amendment exists, and *why*: the 2000 correlation is defined piecewise about `Re_Lp = 150` and is **discontinuous** there. The amendment's structure is published in the abstract and is consistent across every source consulted:

- Region 1: `Re_Lp ≤ 130` → original region-1 expression, unchanged.
- Region 3: `Re_Lp ≥ 230` → original region-3 expression, unchanged.
- Region 2: `130 < Re_Lp < 230` → **weighted blend of regions 1 and 3**, to make the transition smooth.
- Amended accuracy: **mean deviation 9.11 %**, **83.91 % of friction data within ±15 %**, **91 samples**. `[S]` (abstract)

**The blending weight function itself is `[?]`** — it is not quoted in any open source found, and the amendment paper is paywalled.

### What was transcribed, and why it cannot be trusted

The three text reproductions (S1, S2, S3) give `f = f1·f2·f3` with the following constants, on which they **agree**:

```
Region 1 (Re_Lp < 150):
  f1 = 14.39 * Re_Lp**(-0.805*F_p/F_l) * (ln(1.0 + F_p/L_p))**3.04
  f2 = (ln((delta_f/F_p)**0.48 + 0.9))**(-1.435) * (D_h/L_p)**(-3.01) * (ln(0.5*Re_Lp))**(-3.01)
  f3 = (F_p/L_l)**(-0.308) * (F_d/L_l)**(-0.308) * exp(-0.1167*T_p/D_m) * theta**0.35

Region 3 (150 <= Re_Lp <= 5000):
  f1 = 4.97 * Re_Lp**(0.6049 - 1.064/theta**0.2) * (ln((delta_f/F_p)**0.5 + 0.9))**(-0.527)
  f2 = ((D_h/L_p) * ln(0.3*Re_Lp))**(-2.966) * (F_p/L_l)**(-0.7931*(T_p/T_h))
  f3 = (T_p/D_m)**(-0.0446) * (ln(1.2 + (L_p/F_p)**1.4))**(-3.553) * theta**(-0.477)
```

**Three symbol-level disagreements**, each of which changes `f` by a large factor:

| Term | S1 (MDPI) | S2 (IntechOpen) | S3 (Polito) | Status |
|---|---|---|---|---|
| region-1 `f2`, the `-3.01` | on **both** `(D_h/L_p)` and `ln(0.5Re)` | on `ln(0.5Re)` **only** | on **both** | resolved 2-vs-1 → **both** |
| region-3 `f1`, log argument | `(F_p/L_p)^0.5` | `(delta_f/F_p)^0.5` | `(t_f/F_p)^0.5` | resolved 2-vs-1 → `(delta_f/F_p)^0.5` |
| region-3 `f2`, exponent modifier | `T_p/T_h` | `T_p/T_h` | `F_p/F_h` | **UNRESOLVED** |
| region-3 `f2`, base of that power | `F_p/L_l` | `F_p/L_h` | `F_p/L_l` | **UNRESOLVED** |
| `D_m` in `f3` | `D_m` | `D_m` | `H_t` (author's own redefinition) | **UNRESOLVED** |

### The decisive test: the two branches must nearly meet at Re_Lp = 150

The 2006 amendment repairs the discontinuity by blending over a window only 100 Reynolds units wide. That is only sensible if the jump at `Re_Lp = 150` is modest — tens of percent, not orders of magnitude. **This is a falsification test that the transcription must pass.** It was run over two representative flat-tube louver cores from inside the Chang database range, for every combination of the unresolved symbols, and for θ in degrees and in radians:

| f2 base | f2 exponent modifier | `D_m` | `f_reg1(150)` | `f_reg3(150)` | ratio |
|---|---|---|---|---|---|
| `L_l` | `F_p/F_l` | `T_h` | 0.265 | 0.132 | **0.50** ← best |
| `L_l` | `F_p/F_l` | `D_h` | 0.356 | 0.136 | 0.38 |
| `L_h` | `F_p/F_l` | `T_h` | 0.265 | 0.066 | 0.25 |
| `L_l` | **`T_p/T_h`** (S1+S2 reading) | `T_h` | 0.276 | 4.94 | **17.9** |
| `L_l` | `T_p/T_h` | `T_p−T_h` | 0.411 | 2.56 | 6.2 |

*(θ in radians instead of degrees does not help: ratios 14.1 and 0.23.)*

**No reading comes within a factor of 2 of continuity.** The reading that two of three sources agree on (`T_p/T_h`) is the worst, giving an 18× jump — and, at the first geometry tried, a 64× jump with `f ≈ 19`, which is not a physical Fanning friction factor. Meanwhile `f_reg1` alone returns **0.27 – 0.43**, which *is* a plausible louvered-fin friction factor.

**Conclusion `[V]`:** the region-1 branch is probably transcribed correctly; **the region-3 branch is not recoverable from open secondary sources.** Shipping it would put an unknown multiplicative error of between 2× and 60× into every radiator and evaporator pressure drop.

**Decision `[M]`:** Phy-HX **does not implement Chang et al. (2000/2006)** in v0.1. The air-side louvered friction closure is §1.4. The Chang friction correlation is deferred to F0.D with a single acceptance criterion: *obtain the 2000 and 2006 papers, and do not implement until `|f_reg1(150)/f_reg3(150) − 1| < 0.5` is reproduced.*

## 1.4 **RECOMMENDED SUBSTITUTE** — Wang, Lee, Chang & Lin (1999), round-tube louvered fin → `[V]` (j) / `[S]` (f)

This is the correlation whose 95.5 % / 90.8 % accuracy report 01 wanted. It is **fully available**, `j` is confirmed by two independent sources one of which is executable, and it is already C¹-blended across its Reynolds regimes in S4.

```python
# Wang, Lee, Chang & Lin (1999), IJHMT 42:1945-1956.  ROUND-tube louvered fin-and-tube, AIR side.
# j  : S4 (Modelica kc_roundTube_KC, executable) AND S5 (Georgia Tech thesis Eqs. 6.21-6.25) -> [V]
# f  : S5 only (Eqs. 6.26-6.31) -> [S]
#
# Symbols:  D_c fin collar diameter; F_p fin pitch; P_t transverse tube pitch; P_l longitudinal
#           tube pitch; L_h louver height; L_p MAJOR louver pitch; N number of tube rows;
#           delta_f fin thickness; A_o total air-side area; A_t bare-tube area; D_h hydraulic diameter.

def A_c_round(A_fr, F_p, P_t, D_c, delta_f):          # [V] from S4
    return A_fr * (F_p*P_t - F_p*D_c - (P_t - D_c)*delta_f) / (F_p*P_t)

# ---- j, low branch: Re_Dc < 900 ----------------------------------------  [V] (S4)
J1 = -0.991 - 0.1055*(P_l/P_t)**3.1 * log(L_h/L_p)
J2 = -0.7344 + 2.1059*N**0.55 / (log(Re_Dc) - 3.2)
J3 =  0.08485*(P_l/P_t)**(-4.4) * N**(-0.68)
J4 = -0.1741*log(N)
j_low = 14.3117 * Re_Dc**J1 * (F_p/D_c)**J2 * (L_h/L_p)**J3 * (F_p/P_l)**J4 * (P_l/P_t)**(-1.724)

# ---- j, high branch: Re_Dc > 1100 --------------------------------------  [V] (S4 and S5 agree)
J5 = -0.6027 + 0.02593*(P_l/D_h)**0.52 * N**(-0.5) * log(L_h/L_p)
J6 = -0.4776 + 0.40774*N**0.7 / (log(Re_Dc) - 4.4)
J7 = -0.58655*(F_p/D_h)**2.3 * (P_l/P_t)**(-1.6) * N**(-0.65)
J8 =  0.0814*(log(Re_Dc) - 3.0)
j_high = 1.1373 * Re_Dc**J5 * (F_p/P_l)**J6 * (L_h/L_p)**J7 * (P_l/P_t)**J8 * N**0.3545

# ---- C1 blend over 900 <= Re_Dc <= 1100 --------------------------------  [S] (S4's own patch)
#   Modelica uses its SMOOTH(900,1100,Re) weight.  Phy-HX uses the explicit smoothstep below,
#   which is C1 and reproduces the two branches exactly at the endpoints.
def j_wang_1999(Re_Dc, ...):
    if Re_Dc <= 900:  return j_low
    if Re_Dc >= 1100: return j_high
    x = (Re_Dc - 900.0)/200.0
    w = x*x*(3.0 - 2.0*x)                 # w(0)=0, w(1)=1, w'(0)=w'(1)=0
    return (1.0 - w)*j_low + w*j_high

# ---- f (all Re) --------------------------------------------------------  [S] (S5 only)
F5 = 0.1395 - 0.0101*(F_p/P_l)**0.58 * (L_h/L_p)**(-2.0) * log(A_o/A_t) * (P_l/P_t)**1.9
F6 = -6.4367 / log(Re_Dc)
F7 =  0.07191 * log(Re_Dc)
F8 = -2.0585 * (F_p/P_t)**1.67 * log(Re_Dc)
F9 =  0.1036 * log(P_l/P_t)
f_wang_1999 = ( 0.06393 * Re_Dc**F5 * (F_p/D_c)**F6 * (D_h/D_c)**F7
              * (L_h/L_p)**F8 * N**F9 * (log(Re_Dc) - 4.0)**(-1.093) )

def h_air(j, Re_Dc, Pr, lambda_f, D_c):    # [V] from S4
    return j * Re_Dc * Pr**(1.0/3.0) * lambda_f / D_c
```

**Validity box** (S5, Table 2.7; ranges given in mm)

| Item | Range | Mark |
|---|---|---|
| Number of tube rows `N` | 1 – 6 | `[V]` |
| Tube OD | 6.93 – 10.42 mm | `[V]` |
| Fin pitch `F_p` | 1.21 – 2.49 mm | `[V]` |
| `P_t` | 17.7 – 25.4 mm | `[V]` |
| `P_l` | 12.7 – 22 mm | `[V]` |
| Louver height `L_h` | 0.9 – 1.4 mm | `[V]` |
| Major louver pitch `L_p` | 1.7 – 3.75 mm | `[V]` |
| `Re_Dc` | ≳ 300 (S4 damps `kc` to zero below 100) | `[S]` |
| Fluid | air | `[V]` |
| Samples / accuracy | **49 samples**; **j 95.5 %**, **f 90.8 %** within ±15 % | `[V]` (two sources) |

> **Caveat to declare:** this is a **round-tube** louvered fin-and-tube surface. It is the right closure for the A/C evaporator/condenser (HX-7) and for a round-tube radiator. It is **not** the flat-tube microchannel geometry, for which the j of §1.2 applies and no trustworthy f exists. Phy-HX must not present a flat-tube core's Δp using this f.
>
> **Known bias `[V]` (S5):** measured against an independent 49-coil-external dataset, this j **over-predicts** and this f **under-predicts**. S5's refit needed `1.1373 → 0.978078` (j, −14 %), `0.06393 → 0.09081` (f, +42 %) and `0.1036 → 0.8088` (F9). **These refits are S5's own data, not Wang's — do NOT adopt them.** They are recorded here as the expected sign and size of the learned-correction hook in F1.3.

## 1.5 Wang, Chi & Chang (2000) — plain fin-and-tube → `[S]`

Complete, from **one** source (S5, Georgia Tech thesis, Eqs. 6.11–6.19). Modelica (S4) does **not** implement this one — its `PlainFin` branch is Gray & Webb (1986), a different correlation — so there is no executable cross-check.

```python
# Wang, Chi & Chang (2000), IJHMT 43:2693-2700.  Plain fin-and-tube, AIR side.   [S] - ONE source
# Re_Dc based on fin collar diameter D_c.  N = number of tube rows.
# D_h = 4*A_min*L/A_o  (hydraulic diameter).  P_t, P_l transverse / longitudinal tube pitch.

P3 = -0.361 - 0.042*N/log(Re_Dc) + 0.158*log(N * (F_p/D_c)**0.41)
P4 = -1.224 - 0.076*(P_l/D_h)**1.42 / log(Re_Dc)
P5 = -0.083 + 0.058*N/log(Re_Dc)
P6 = -5.735 + 1.21*log(Re_Dc/N)
j_wang_plain = ( 0.086 * Re_Dc**P3 * N**P4
               * (F_p/D_c)**P5 * (F_p/D_h)**P6 * (F_p/P_t)**(-0.93) )

F1 = -0.764 + 0.739*(P_t/P_l) + 0.177*(F_p/D_c) - 0.00758/N
F2 = -15.689 + 64.021/log(Re_Dc)
F3 =   1.696 - 15.695/log(Re_Dc)
f_wang_plain = 0.0267 * Re_Dc**F1 * (P_t/P_l)**F2 * (F_p/D_c)**F3
```

**Validity box** (S5, Table 2.5)

| Item | Range | Mark |
|---|---|---|
| Number of rows `N` | 1 – 6 | `[S]` |
| Tube OD | 6.35 – 12.7 mm | `[S]` |
| Fin pitch `F_p` | 1.19 – 8.7 mm | `[S]` |
| `P_t` | 17.7 – 31.75 mm | `[S]` |
| `P_l` | 12.4 – 27.5 mm | `[S]` |
| Fluid | air | `[S]` |
| Samples / accuracy | **74 samples**; **j 88.6 %**, **f 85.1 %** within ±15 % | `[V]` (S5 verbatim, matches report 01's metadata) |

> **Transcription risk to test in F1.** Two structural readings of `P3` are possible from S5's stacked-fraction layout: `0.158*log(N*(F_p/D_c)**0.41)` (used above) versus `0.158*log(N)*(F_p/D_c)**0.41`. The exponent 0.41 sits inside the log argument in the rendered equation, which is why the first was chosen, but this is **one source, one layout**. **Mandatory F1 acceptance test `A-HX-W1`:** evaluate both forms over the validity box; if they differ by more than 5 % in `j` anywhere, the constant is downgraded to `[?]` until a second source is found.
>
> **Bias `[V]` (S5):** all investigated plain-fin correlations under-predict this thesis's friction data; S5's refit of `0.0267 → 0.0335` (+25 %) was needed. Again, do **not** adopt — record as the expected sign of the F1.3 correction hook.

## 1.6 Wavy / herringbone → stays `[?]`

- The OSTI reference report 01 flagged is **OSTI 419626** = Kim, Youn & Webb, *Heat Transfer and Friction Correlations for Wavy Plate Fin-and-Tube Heat Exchangers*, ASME J. Heat Transfer 119(3):560, 1996/97. **OSTI holds no full text** (bibliographic record only). The ASME version is paywalled. Correlated 41 wavy fin geometries (Beecher & Fagan 1987, Wang et al. 1995, Beecher 1968); staggered layout: **92 % of j within ±10 %, 91 % of f within ±15 %** `[S]` (abstract). **Constants `[?]`.**
- Modelica (S4) *does* carry a wavy-fin j, but it is a bare single-parameter fit `j = 1.201 / (ln(Re_Dc^(A_c/A_fr)))^2.921` with a linearisation below a turning point. It has no geometric ratios at all and is unattributed in the source. **Not usable as a design correlation.** Marked `[?]`.
- **Recommendation `[M]`:** the wavy family does not enter the v0.1 competition. Report 04's pessimistic front must show it as "no declared band".

## 1.7 Confirmed negative — `ht` / `fluids`

Verified by installing and inspecting the packages, not by reading docs:

- `ht` **1.2.0**: `grep -i 'louver|Chang|Kroeger'` over the whole package → **zero matches**. `dir(ht)` contains no louvered-fin or compact-fin-and-tube j/f function. Report 01's finding **confirmed `[V]`**.
- Bonus cross-check obtained: **S4 confirms report 01 §3.4's Manglik & Bergles OSF constants and, importantly, resolves its declared "notation trap"**. Modelica's executable code uses `alpha = s/h` (*lateral fin spacing / free-flow height*), `gamma = t/s`, `delta = t/l`, with `j = 0.6522*Re^-0.5403*(s/h)^-0.1541*(t/l)^0.1499*(t/s)^-0.0678*(1 + 5.269e-5*Re^1.340*(s/h)^0.504*(t/l)^0.456*(t/s)^-1.055)^0.1`. This is **identical** to report 01 §3.4 and settles the α orientation in favour of report 01's reading. Report 01 §3.4 may be upgraded to `[V]` with S4 as the executable witness.

---

# GAP 2 — Kroeger's longitudinal (axial) heat conduction

## 2.1 What was opened

| # | Source | Access | Gave |
|---|---|---|---|
| K1 | *Optimal Sizing and Material Choice for Additively Manufactured Compact Plate Heat Exchangers*, **arXiv:2504.03372**, Eqs. 6–7 | Open (arXiv) | **The full closed form**, with the `tanh` factor |
| K2 | *Development of a High-Effectiveness Cryogenic Stacked-Plate Heat Exchanger*, MSc thesis, **UW–Madison** (`asset.library.wisc.edu/1711.dl/W4U3XBC37EJ5X9C`), Eq. 8 | Open institutional repository | Same form, **large-NTU simplification** (no `tanh`); plus Venkatarathnam's discrete-plate extension |

**Primary NOT read:** P. Kroeger, *Performance deterioration in high effectiveness heat exchangers due to axial heat conduction effects*, **Advances in Cryogenic Engineering vol. 12** (K.D. Timmerhaus, ed.), Plenum/Springer, 1967, **pp. 363–372**, chapter doi `10.1007/978-1-4757-0489-1_38`. Paywalled.

## 2.2 The closed form — balanced flow, `C* = 1` → `[S]`, both limits `[V]`

```python
# Kroeger (1967), balanced counterflow (C*=1), constant properties, adiabatic ends.
# Form as reproduced in K1 (arXiv:2504.03372, Eqs. 6-7); this is also the form carried by
# Kays & London and by Shah & Sekulic for the C*=1 case.
#
#   lambda = k_wall * A_k / (L * C_min)        <- IDENTICAL to report 01 §2.4's definition.
#   A_k    = cross-sectional area of METAL in the flow direction.
#   K1 writes it as M = UA_ax/(m_dot*cp) with UA_ax = k_w*A_k/L.  Same group.
import math

def epsilon_kroeger_balanced(NTU, lam):
    """Effectiveness of a balanced (C*=1) counterflow exchanger with axial wall conduction."""
    if lam <= 0.0:
        return NTU / (1.0 + NTU)                       # exact C*=1 limit
    r   = lam * NTU / (1.0 + lam * NTU)                # auxiliary group, 0 <= r < 1
    sr  = math.sqrt(r)
    phi = sr * math.tanh(NTU / sr)                     # auxiliary function
    return 1.0 - 1.0 / (1.0 + NTU * (1.0 + lam * phi) / (1.0 + lam * NTU))

def NTU_eff_kroeger_balanced(NTU, lam):
    """Equivalent effective-NTU form (K2 Eq. 8 is this with tanh -> 1, the large-NTU asymptote)."""
    eps = epsilon_kroeger_balanced(NTU, lam)
    return eps / (1.0 - eps)
```

**Auxiliary functions, fully defined**

| Symbol | Definition | Mark |
|---|---|---|
| `lambda` (λ, `M` in K1) | `k_wall * A_k / (L * C_min)` | `[V]` (agrees with report 01 §2.4 and K1/K2) |
| `r` | `lambda*NTU / (1 + lambda*NTU)` — dimensionless, in `[0,1)` | `[S]` |
| `phi` (φ) | `sqrt(r) * tanh(NTU / sqrt(r))` | `[S]` |
| `NTU` | `UA / C_min` | `[V]` |

**Validity box**

| Item | Value | Mark |
|---|---|---|
| Flow arrangement | counterflow | `[V]` |
| Capacity ratio | **`C* = 1` only** (balanced) | `[V]` |
| Properties | constant (Kroeger's own assumption; he notes average properties usually suffice — K2) | `[S]` |
| Ends | adiabatic | `[V]` |
| Parasitic heat loads | **not included** (use Chowdhury & Sarangi 1984 for those) | `[V]` |
| λ range | no upper bound; the form is well-behaved for all λ ≥ 0 (verified below) | `[V]` |

## 2.3 Verified limiting behaviours — these are the unit tests

Computed directly from the implementation above.

| Test | Expected | Computed | Verdict |
|---|---|---|---|
| `lam -> 0` at any NTU | `eps -> NTU/(1+NTU)` exactly | NTU=10: 0.909091 vs 0.909091 | **exact** `[V]` |
| `lam -> inf`, `NTU -> inf` | `eps -> 0.5` (isothermal wall, balanced flow ⇒ both streams reach the mean of the two inlets) | `eps(NTU=1e4, lam=1e12) = 0.50000000000025` | **exact** `[V]` |
| `lam -> inf` at finite NTU | `eps -> 1 - 1/(1 + 1/tanh(NTU))` | NTU=10 → 0.500212; NTU=2 → 0.490842 | consistent `[V]` |
| Monotone decreasing in λ | strictly | NTU=10, λ∈{0,1e-4,…,100}: 0.90909, 0.90901, 0.90827, 0.90117, 0.84261, 0.63975, 0.52020, 0.50211 | **monotone** `[V]` |
| C¹ in λ and NTU | yes (composition of smooth functions on λ>0) | — | `[M]`, by inspection |

## 2.4 ⚠ The `[M]` placeholder in report 01 §2.4 is wrong, and the report says so incorrectly

Report 01 states of `NTU_eff = NTU/(1 + λ·NTU)`: *"Es exacta en los dos límites (`λ→0` y `λ→∞`)"*. **It is not.**

| NTU | λ | `eps` Kroeger | `eps` `[M]` placeholder | error (points) |
|---:|---:|---:|---:|---:|
| 10 | 0.001 | 0.908274 | 0.908265 | +0.001 |
| 10 | 0.01 | 0.901169 | 0.900901 | +0.027 |
| 10 | **0.05** | **0.872759** | **0.869565** | **+0.319** |
| 10 | 0.1 | 0.842608 | 0.833333 | +0.927 |
| 10 | 1 | 0.639753 | 0.476190 | +16.36 |
| 10 | 10 | 0.520198 | 0.090090 | +43.01 |
| 10 | **1e6** | **0.500000** | **0.000001** | **+50.00** |

**Reading of this table — the operative result for the roadmap:**

1. **The recuperator (ε 0.85–0.92, NTU 5–10, λ 1e-2 – 5e-2) is safe under the placeholder.** Worst error anywhere in that declared box is **0.35 effectiveness points** (at NTU=5, λ=0.05). Report 01's `[M]` estimate of "1–4 points of degradation" is confirmed: Kroeger gives **3.6 points** at λ=0.05, NTU=10. The recuperator's predicted feasibility does **not** change.
2. **The cryogenic precooler (ε > 0.95, NTU > 10, λ = `[?]`) is not safe.** As λ rises the placeholder diverges without bound from the truth, and in the limit it predicts **ε → 0** where the physics gives **ε → 0.5**. Any optimiser pushed into high λ by the placeholder would see a cliff that does not exist and would over-buy metal-thinning.
3. **Action:** replace the `[M]` placeholder with `epsilon_kroeger_balanced` in F1.5. Keep the placeholder only as a regression comparator, and **delete the claim that it is exact in both limits from report 01 §2.4.**

## 2.5 The unbalanced case (`C* < 1`) — precisely stated negative finding → `[?]`

**Kroeger published no closed form for `C* ≠ 1`.** This is not a sourcing failure on our part; it is a property of the paper. Two independent open sources state it explicitly:

- K2 (UW–Madison thesis): Kroeger derived expressions for "both balanced and imbalanced flow", but only the balanced case is quoted as an equation.
- Multiple citing abstracts, consistently: *"Kroeger presented the relationship between the design NTU, effectiveness and the axial heat conduction parameter **graphically** for unbalanced flows since closed form solutions are not easily obtainable"*, whereas *"Kroeger (1967) obtained an analytical expression for balanced flow, as the characteristic equation simplified to a quadratic form."* `[S]`

Also established `[S]`: **effectiveness degradation is *worst* at `C* = 1`** and is milder for unbalanced flow, especially at low wall conductivity.

**Decision `[M]` for v0.1:**

```python
def epsilon_axial_conduction(NTU, Cstar, lam):
    """C*=1 -> Kroeger closed form.  C*<1 -> conservative bound, declared [M]."""
    if lam <= 0.0:
        return epsilon_counterflow(NTU, Cstar)          # the F1.1 exact eps-NTU form
    eps_bal = epsilon_kroeger_balanced(NTU, lam)        # [S], worst case
    eps_0   = epsilon_counterflow(NTU, Cstar)           # [V], no-conduction case
    # Degradation RATIO at C*=1, applied to the C*<1 no-conduction effectiveness.
    # Conservative: the true C*<1 degradation is SMALLER than the C*=1 one. [M]
    ratio = eps_bal / (NTU/(1.0 + NTU))
    return eps_0 * ratio
```

This is **`[M]` and pessimistic by construction**: it charges the unbalanced exchanger the balanced-flow penalty, which the literature says is the maximum. It must be reported as a separate line in the ε breakdown, never folded into a total. Best-sourced alternatives, both `[?]` until read: the Kays & London / Shah & Sekulić tabulated `λ` correction charts, and Venkatarathnam (1996), *Cryogenics* 36:235–241, whose discrete-plate `NTU_eff` (K2 Eqs. 9–12, transcribed and available) is a better fit for a stacked-plate precooler than Kroeger's homogeneous-core assumption.

---

# GAP 3 — `K_c` and `K_e` entrance/exit loss coefficients

## 3.1 The negative finding, confirmed by direct inspection → `[V]`

Report 01 §4.2 calls this "a real gap and we must say so". **It is, and the finding is now verified rather than inferred:**

- `fluids` **1.3.1** installed and inspected. `dir(fluids)` yields exactly: `contraction_beveled`, `contraction_conical`, `contraction_conical_Crane`, `contraction_round`, `contraction_round_Miller`, `contraction_sharp`, `entrance_angled`, `entrance_beveled`, `entrance_beveled_orifice`, `entrance_distance`, `entrance_distance_45_Miller`, `entrance_rounded`, `entrance_sharp`, `exit_normal`. **There is no Kays & London compact-core `Kc`/`Ke` family.** Report 01's claim **confirmed `[V]`**.
- A full-repository grep for `Kays|London` across `ht` and `fluids` returns exactly **one** substantive hit — `fluids.geometry`, line 4482, `self.Dh_Kays_London = 4*A_channel/(2*(h-t) + 2*(s-t))`, a *hydraulic-diameter* convention, unrelated to `Kc`/`Ke`.
- **No open digitisation of the charts was found** — not on GitHub, not in institutional repositories, not in any open review. Searches for tabulated `Kc`/`Ke` versus σ for the standard core geometries returned only citations of the book.

**Primary sources, for F0.D:**
- W.M. Kays & A.L. London, *Compact Heat Exchangers*, 3rd ed., McGraw-Hill, 1984 — **Chapter 5**, "Abrupt Contraction and Expansion Pressure-Loss Coefficients". Charts for **multiple circular tube, multiple square tube, multiple flat/rectangular tube, multiple triangular tube**, each with curves for `Re = 2000, 3000, 5000, 10000, ∞` plus a curve labelled "laminar".
- W.M. Kays, *Loss coefficients for abrupt changes in flow cross section with low Reynolds number flow in single and multiple tube systems*, **Trans. ASME 72 (1950) 1067–1074** — the **experimental origin** of those charts. This is the better F0.D target: a 1950 ASME transaction is far more likely to be obtainable than the book's figures, and it carries the underlying data.
- **Known defect to record now `[S]`:** an independent user of the charts notes that Kays & London label the low-Reynolds curve simply "Laminar" and **never state the Reynolds range over which it applies**. Any digitisation inherits this ambiguity; F0.D must declare a Re assignment as `[M]`.

## 3.2 What IS defensible today — the exact limiting forms, derived → `[V]`

These are not transcribed; they are **derived here** from the momentum and mechanical-energy balances that Kays & London themselves use, so their provenance is the derivation, which is reproducible and checkable. They are consistent with the functional form report 01 §4.2 already records.

```python
# ---------------------------------------------------------------------------
# Context: the four-term core Delta-p of report 01 Sec 4.1 (Kays & London):
#   dp/p1 = (G^2/(2*rho1*p1)) * [ (Kc + 1 - sigma^2)          <- entrance contraction
#                               + 2*(rho1/rho2 - 1)           <- acceleration
#                               + f*(A/A_c)*(rho1/rho_m)      <- core friction
#                               - (1 - sigma^2 - Ke)*(rho1/rho2) ]  <- exit expansion
#   sigma = A_c/A_fr
# ---------------------------------------------------------------------------

# --- EXIT (abrupt expansion), EXACT algebraic identity ---------------------  [V] derived
#
# Momentum balance across the step, Borda assumption (core static pressure acts on the
# full frontal area A_fr).  Station 1 = core exit (profile factor beta1), station 2 =
# downstream plenum (profile factor beta2, = 1 when the plenum profile is uniform):
#
#     p2 - p1 = rho*u1^2 * (beta1*sigma - beta2*sigma^2)
# Kays & London write that static-pressure RISE as (G^2/2rho)*(1 - sigma^2 - Ke), hence
#
#     Ke = 1 - 2*beta1*sigma + (2*beta2 - 1)*sigma^2
#
# This is EXACTLY the functional form report 01 Sec 4.2 records, now derived. [V]
def Ke_exact(sigma, beta1, beta2=1.0):
    return 1.0 - 2.0*beta1*sigma + (2.0*beta2 - 1.0)*sigma**2

# --- ENTRANCE (abrupt contraction), EXACT algebraic identity ---------------  [V] derived
#
# Mechanical-energy balance from a uniform plenum (station 0) into the core (station 1,
# kinetic-energy profile factor alpha1), with an irreversible loss coefficient C_loss
# referred to the core velocity:
#
#     Kc = (alpha1 - 1) + C_loss
#
# The (alpha1 - 1) piece is the PROFILE-DEVELOPMENT cost and is present even with zero
# irreversibility.  It is why the laminar Kc curve sits far above the turbulent one.
def Kc_exact(alpha1, C_loss):
    return (alpha1 - 1.0) + C_loss
```

**Profile factors, computed by direct integration of the velocity profiles (verified numerically here):**

| Profile | `beta` (momentum) | `alpha` (kinetic energy) | Mark |
|---|---|---|---|
| Uniform (plug) | 1 | 1 | `[V]` |
| Fully developed laminar, circular tube | **4/3 = 1.3333** | **2.0000** | `[V]` computed |
| Fully developed laminar, parallel plates | **6/5 = 1.2000** | **54/35 = 1.5429** | `[V]` computed |
| Turbulent, 1/7-power law | **1.0204** | **1.0584** | `[V]` computed |

**Classical closed-form limits `[V]` (textbook, and consistent with the identities above):**

```python
Ke_borda_carnot = (1.0 - sigma)**2        # sudden expansion, UNIFORM profile.
                                          # == Ke_exact(sigma, beta1=1, beta2=1).  Check: sigma=0 -> 1; sigma=1 -> 0.
Kc_sharp_turb   = 0.5*(1.0 - sigma)       # sharp-edged contraction, turbulent.  sigma=0 -> 0.5; sigma=1 -> 0.
```

**Limiting values Phy-HX ships in v0.1**

| Limit | `Kc` | `Ke` | Mark |
|---|---|---|---|
| `sigma -> 0`, turbulent | 0.5 | 1.0 | `[V]` |
| `sigma -> 1` (any) | 0 | 0 | `[V]` |
| Any σ, turbulent (uniform profile) | `0.5*(1-sigma)` | `(1-sigma)^2` | `[V]` |
| Any σ, developed laminar, circular tube | `1.0 + C_loss` | `1 - 2.6667*sigma + sigma^2` | `[V]` for the profile part; `C_loss` is `[?]` |
| Any σ, developed laminar, parallel plates | `0.5429 + C_loss` | `1 - 2.4000*sigma + sigma^2` | `[V]` for the profile part; `C_loss` is `[?]` |

Sanity check that the identity behaves as the published charts do: for developed laminar circular-tube flow, `Ke_exact(sigma=1, 4/3, 1) = 1 - 2.667 + 1 = -0.667`. **`Ke` goes negative at large σ** — which is exactly the qualitative shape of the Kays & London laminar exit curve. The derivation reproduces a non-obvious published feature.

**What is still `[?]`:** the *irreversible* part `C_loss` of `Kc` in the laminar and transitional regimes, and every numeric value in the interior of the charts (i.e. `Kc`/`Ke` at `Re = 2000…10000` for the four core geometries).

**Decision `[M]`, unchanged from report 01 §4.2 but now with a stated error:**

```python
def Kc_Ke_v01(sigma, regime="turbulent", geometry="circular"):
    """v0.1 limiting forms.  ALWAYS reported as a separate line of the dp breakdown."""
    if regime == "turbulent":
        return 0.5*(1.0 - sigma), (1.0 - sigma)**2                     # [V]
    beta1, alpha1 = {"circular": (4/3, 2.0), "plates": (1.2, 54/35)}[geometry]
    Kc = (alpha1 - 1.0) + 0.5*(1.0 - sigma)      # C_loss borrowed from the turbulent value  [M]
    Ke = 1.0 - 2.0*beta1*sigma + sigma**2                              # [V]
    return Kc, Ke
```

**Stated error of the v0.1 `[M]` closure.** The entrance/exit terms are, per report 01 §4.4, **~10 % of a car radiator's total Δp**. The turbulent branch is exact for uniform profiles, so its error is the profile error only (`beta` 1 → 1.02, `alpha` 1 → 1.06), i.e. **≤6 % of the mouth terms ≈ ≤0.6 % of total Δp**. The laminar branch carries an unknown `C_loss`; bounding it between 0 and the turbulent `0.5(1−σ)` gives a `Kc` uncertainty of **±0.25**, i.e. up to **±25 % of the entrance term ≈ ±2.5 % of total Δp**. **Declare ±3 % of total Δp as the v0.1 mouth-term uncertainty, and never let a Δp validation pass by compensation across blocks (report 01's A5 exists for exactly this).**

> **Important caveat to carry into F1 `[S]`:** the Kays & London charts assume **fully developed flow at the core exit**. In short cores — OSF fins, microchannels, the precooler — they **over-predict** the mouth losses. The derived identities above make this explicit and controllable: the over-prediction lives entirely in the `beta`/`alpha` factors, so a short core should be run with factors between the uniform and fully-developed values rather than with the chart value.

---

# MASTER CONSTANT TABLE (this is what F1 implements against)

## Gap 1a — Chang & Wang (1997) flat-tube louvered `j`

| Constant | Acts on | Value | Mark |
|---|---|---|---|
| `C_J_RE` | `Re_Lp` | −0.49 | `[V]` |
| `C_J_ANG` | `(theta_deg/90)` | 0.27 | `[V]` |
| `C_J_FP` | `(F_p/L_p)` | −0.14 | `[V]` |
| `C_J_FL` | `(F_l/L_p)` | −0.29 | `[V]` |
| `C_J_TD` | `(T_d/L_p)` | −0.23 | `[V]` (S1 typo `+0.23` rejected) |
| `C_J_LL` | `(L_l/L_p)` | 0.68 | `[V]` |
| `C_J_TP` | `(T_p/L_p)` | −0.28 | `[V]` |
| `C_J_DF` | `(delta_f/L_p)` | −0.05 | `[V]` |
| `Re_Lp` valid | — | 100 – 3000 | `[V]` |
| accuracy / N | — | 89.3 % within ±15 %, mean dev 7.55 % / 91 | `[S]` |

## Gap 1b — Chang et al. (2000/2006) flat-tube louvered `f`

| Constant | Value | Mark |
|---|---|---|
| every constant of both regions | transcribed in §1.3 | **`[?]` — DO NOT IMPLEMENT** |
| amendment region-1 upper breakpoint | `Re_Lp = 130` | `[V]` |
| amendment region-3 lower breakpoint | `Re_Lp = 230` | `[V]` |
| amendment blend weight function | — | `[?]` |
| amended accuracy / N | mean dev 9.11 %, 83.91 % within ±15 % / 91 | `[S]` |

## Gap 1c — Wang, Lee, Chang & Lin (1999) round-tube louvered — **the v0.1 default**

| Constant | Value | Mark | | Constant | Value | Mark |
|---|---|---|---|---|---|---|
| `j` lead (Re<900) | 14.3117 | `[V]` | | `f` lead | 0.06393 | `[S]` |
| `J1` terms | −0.991, −0.1055, 3.1 | `[V]` | | `F5` terms | 0.1395, −0.0101, 0.58, −2.0, 1.9 | `[S]` |
| `J2` terms | −0.7344, 2.1059, 0.55, −3.2 | `[V]` | | `F6` | −6.4367 | `[S]` |
| `J3` terms | 0.08485, −4.4, −0.68 | `[V]` | | `F7` | 0.07191 | `[S]` |
| `J4` | −0.1741 | `[V]` | | `F8` terms | −2.0585, 1.67 | `[S]` |
| `(P_l/P_t)` exp (Re<900) | −1.724 | `[V]` | | `F9` | 0.1036 | `[S]` |
| `j` lead (Re>1100) | 1.1373 | `[V]` | | `(ln Re − 4.0)` exp | −1.093 | `[S]` |
| `J5` terms | −0.6027, 0.02593, 0.52, −0.5 | `[V]` | | blend window | 900 – 1100 | `[S]` |
| `J6` terms | −0.4776, 0.40774, 0.7, −4.4 | `[V]` | | accuracy / N | j 95.5 %, f 90.8 % / 49 | `[V]` |
| `J7` terms | −0.58655, 2.3, −1.6, −0.65 | `[V]` | | | | |
| `J8` terms | 0.0814, −3.0 | `[V]` | | | | |
| `N` exp (Re>1100) | 0.3545 | `[V]` | | | | |

## Gap 1d — Wang, Chi & Chang (2000) plain fin

| Constant | Value | Mark | | Constant | Value | Mark |
|---|---|---|---|---|---|---|
| `j` lead | 0.086 | `[S]` | | `f` lead | 0.0267 | `[S]` |
| `P3` terms | −0.361, −0.042, 0.158, 0.41 | `[S]` | | `F1` terms | −0.764, 0.739, 0.177, −0.00758 | `[S]` |
| `P4` terms | −1.224, −0.076, 1.42 | `[S]` | | `F2` terms | −15.689, 64.021 | `[S]` |
| `P5` terms | −0.083, 0.058 | `[S]` | | `F3` terms | 1.696, −15.695 | `[S]` |
| `P6` terms | −5.735, 1.21 | `[S]` | | accuracy / N | j 88.6 %, f 85.1 % / 74 | `[V]` |
| `(F_p/P_t)` exp | −0.93 | `[S]` | | `P3` grouping | two readings possible | `[?]` → test `A-HX-W1` |

## Gap 2 — Kroeger (1967)

| Item | Value / form | Mark |
|---|---|---|
| `lambda` | `k_wall*A_k/(L*C_min)` | `[V]` |
| `r` | `lambda*NTU/(1+lambda*NTU)` | `[S]` |
| `phi` | `sqrt(r)*tanh(NTU/sqrt(r))` | `[S]` |
| `eps` (C*=1) | `1 − 1/(1 + NTU*(1+lambda*phi)/(1+lambda*NTU))` | `[S]` |
| limit `lambda→0` | `NTU/(1+NTU)` | `[V]` verified |
| limit `lambda,NTU→∞` | `0.5` | `[V]` verified |
| `C* < 1` | no closed form exists in Kroeger | `[V]` (negative) |
| `C* < 1` v0.1 rule | balanced degradation ratio, pessimistic | `[M]` |

## Gap 3 — `Kc` / `Ke`

| Item | Value / form | Mark |
|---|---|---|
| `Ke` identity | `1 − 2*beta1*sigma + (2*beta2 − 1)*sigma^2` | `[V]` derived |
| `Kc` identity | `(alpha1 − 1) + C_loss` | `[V]` derived |
| `beta`,`alpha` laminar circular | 4/3, 2 | `[V]` computed |
| `beta`,`alpha` laminar plates | 6/5, 54/35 | `[V]` computed |
| `beta`,`alpha` turbulent 1/7 | 1.0204, 1.0584 | `[V]` computed |
| `Ke` Borda-Carnot | `(1 − sigma)^2` | `[V]` |
| `Kc` sharp turbulent | `0.5*(1 − sigma)` | `[V]` |
| `C_loss` laminar | — | `[?]` |
| chart interior (4 geometries × 5 Re) | — | `[?]` → F0.D |
| v0.1 declared mouth-term error | ±3 % of total Δp | `[M]` |

---

# WHAT REMAINS OPEN

1. **`[?]` Chang et al. (2000) + 2006 amendment friction — the one hard blocker of the flat-tube family.** Needs the two primary papers. **Acceptance criterion before implementation: reproduce `|f_reg1(150)/f_reg3(150) − 1| < 0.5`.** Until then the flat-tube microchannel core has a `j` but no `Δp`, and must not be offered as a competing topology in report 04's front.
2. **`[?]` The 2006 amendment's blend weight.** Even with the correct branches, the weighting over `130 < Re_Lp < 230` is unknown. Phy-HX's smoothstep-in-`ln Re` is `[M]` and must be labelled as such; it reproduces the published breakpoints exactly but not necessarily the published values inside the window.
3. **`[?]` Wang plain-fin `P3` grouping.** One source, one layout. Test `A-HX-W1` decides whether it stays `[S]` or falls to `[?]`.
4. **`[?]` Wang plain-fin second reproduction.** No executable open implementation exists (Modelica uses Gray & Webb instead). A second source would lift the whole plain-fin block to `[V]`.
5. **`[?]` Wavy / herringbone entirely.** Kim, Youn & Webb (OSTI 419626) has no open full text. The family has no declared band and cannot compete in v0.1.
6. **`[?]` Kroeger for `C* < 1`.** No closed form exists. The best sourced alternatives to chase in F0.D are the Kays & London / Shah & Sekulić `lambda` correction charts and **Venkatarathnam (1996), Cryogenics 36:235–241** — the latter is the better fit for the stacked-plate precooler and its discrete-plate `NTU_eff` is already transcribed in K2.
7. **`[?]` Kroeger primary.** The balanced closed form rests on two secondary reproductions that **disagree**: K1 carries the `tanh` factor, K2 omits it (large-NTU asymptote). Both satisfy both limits, so the limits cannot discriminate them; they differ at intermediate `lambda`. Phy-HX ships K1's fuller form. Reading Adv. Cryo. Eng. 12:363–372 settles it and lifts the block to `[V]`.
8. **`[?]` Kc/Ke chart interiors** — 4 core geometries × 5 Reynolds curves × 2 coefficients. **F0.D target should be Kays (1950) Trans. ASME 72:1067–1074, not the book**: it is the experimental origin, it is far more likely to be obtainable, and it carries the underlying data rather than a redrawn figure. Note the inherited defect: the "Laminar" curve has no stated Reynolds range.
9. **`[?]` `C_loss` for laminar contractions.** Needed to finish the `Kc` identity; same source as item 8.
10. **Report 01 edits required by this document:** (a) §3.3 — reassign the 95.5 %/90.8 % accuracy to Wang, Lee, Chang & Lin (1999), 49 samples, round-tube, and give Chang & Wang 1997 its own 89.3 %; (b) §2.4 — delete the claim that `NTU/(1+λ·NTU)` is exact in both limits, it is wrong by 50 points at `λ→∞`; (c) §3.4 — the Manglik & Bergles block and its α orientation may be upgraded to `[V]` with Modelica `kc_flatTube_KC` as the executable witness; (d) §4.2 — the `Ke` functional form it records is now derived and `[V]`.
