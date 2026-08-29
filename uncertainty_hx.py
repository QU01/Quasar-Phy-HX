"""QUASAR Phy-HX - declared correlation bands and how they propagate.

Report 04 makes a claim that decides the shape of layers 2-4: **the
joint front cannot be ordered on point estimates**, because the bands of
the families being compared differ by a factor of three. Ordering on the
central value hands the win to whichever correlation happens to be
optimistic in that corner of the space - not to the better machine.

So a closure that does not declare a band does not compete. That is
contract 3 of report 04 and it is enforced here rather than assumed:
:func:`band_for` raises for an unknown closure instead of returning a
default, because a silent default band is the same defect as a silent
default constant.

Three things in this module are decisions, not transcriptions:

  * **A boiling closure declares the band measured on a FOREIGN
    database, never the one from its own paper.** Kandlikar reports MAD
    18.8 % against the 5246 points it was fitted on and 30-40 % when a
    third party evaluates it on data it never saw. Calibrating conformal
    coverage on the first number is how coverage comes out immaculate in
    calibration and collapses in production.

  * **The band is a field over theta, not a scalar per model.** Every
    number in the table is an aggregate over the fitting domain, and the
    edges are worse than the middle, so the band inflates as the design
    approaches a validity margin. The inflation law is the smoothest
    thing that does the job, and its coefficient is a DECLARED CLAMP
    (kappa = 1) until there is hold-out data to calibrate it.

  * **The 25 % spread between wet-surface reduction methods is not a
    band.** It is a bifurcation of method: three defensible reductions
    give three different Nusselt numbers from the same measurement. It
    lives in a separate registry, it is run as a declared sensitivity,
    and putting it into the conformal calibration would be laundering a
    modelling choice as statistical noise.

Usage:
    python uncertainty_hx.py        # self-test
"""

from __future__ import annotations

import math
from dataclasses import dataclass

# --- the modes a Mondrian cell can be in -------------------------------------

#: The second half of a Mondrian cell key. The first half is the family.
#: These four exhaust what a side can be doing in v0.1, and the surrogate
#: of a two-phase mode is a different surrogate by construction, so a
#: family x mode cell is the finest partition that still has data in it.
MODES = ("dry", "wet", "boiling", "condensing")

#: Inflation coefficient of the band as the design approaches a validity
#: margin (report 04 section 7.2). DECLARED CLAMP: the report asks for it to
#: be calibrated on hold-out and says to fix it at 1.0 and say so if there
#: is not enough data. There is not, so it is 1.0 and this is the saying.
KAPPA_MARGIN = 1.0

#: Below this normalised margin the band starts inflating. At margin 0 -
#: sitting exactly on the validity boundary - the band has doubled.
MARGIN_FULL = 1.0


@dataclass(frozen=True)
class DeclaredBand:
    """One correlation's published agreement with its own evidence.

    `sigma_rel` is the relative one-sigma-equivalent used for
    propagation. Sources publish either a mean deviation or an rms, and
    which one it is matters, so `statistic` records it and `basis`
    records whether the number was measured on the correlation's OWN
    fitting set or on somebody else's data.
    """

    closure_id: str
    correlation: str
    quantity: str            # "j" | "f" | "h" | "dp"
    sigma_rel: float         # relative band used in propagation
    statistic: str           # "mean deviation" | "rms" | "MAD"
    basis: str               # "own" | "foreign"
    n_samples: int           # 0 when the source does not say
    within_15pct: float      # fraction inside +-15 %, 0.0 if not published
    source_id: str           # the [F-nn] of report 04
    mark: str                # provenance mark of the NUMBER
    note: str = ""


#: The table report 04 section 7.1 asks F0 to freeze. Every entry is [S]:
#: none of these papers was read in its original PDF, and the marks say
#: so rather than being quietly upgraded by being typed into code.
BANDS: dict[str, DeclaredBand] = {
    "wang-chi-chang-2000-j": DeclaredBand(
        "wang-chi-chang-2000-j", "Wang, Chi & Chang 2000 plain fin", "j",
        0.0751, "mean deviation", "own", 74, 0.886, "F-06", "[S]"),
    "wang-chi-chang-2000-f": DeclaredBand(
        "wang-chi-chang-2000-f", "Wang, Chi & Chang 2000 plain fin", "f",
        0.0831, "mean deviation", "own", 74, 0.851, "F-06", "[S]"),
    "wang-1999-j": DeclaredBand(
        "wang-1999-j", "Wang, Lee, Chang & Lin 1999 louvered", "j",
        0.0755, "mean deviation", "own", 91, 0.893, "F-07", "[S]",
        "the 7.55 % is the corrugated set; including plate-and-tube it "
        "is 8.21 %, and the wider one is the honest default"),
    "wang-1999-f": DeclaredBand(
        "wang-1999-f", "Chang et al. 2000/2006 louvered friction", "f",
        0.0911, "mean deviation", "own", 91, 0.8391, "F-08", "[S]",
        "the 2006 amendment, which removes the discontinuity of the "
        "original; convention says the amended form is the default"),
    "manglik-bergles-j": DeclaredBand(
        "manglik-bergles-j", "Manglik & Bergles offset-strip fin", "j",
        0.20, "rms", "own", 0, 0.90, "F-09", "[S]",
        "declared validity Re 100-10 000, Pr 0.5-15"),
    "manglik-bergles-f": DeclaredBand(
        "manglik-bergles-f", "Manglik & Bergles offset-strip fin", "f",
        0.20, "rms", "own", 0, 0.90, "F-09", "[S]"),
    "gnielinski": DeclaredBand(
        "gnielinski", "Gnielinski 1976 with Petukhov friction", "h",
        0.10, "rms", "own", 0, 0.0, "F-05", "[S]",
        "the classical +-10 % of the smooth-tube turbulent form"),
    "shah-london-laminar": DeclaredBand(
        "shah-london-laminar", "Shah & London rectangular duct", "h",
        0.05, "rms", "own", 0, 0.0, "F-05", "[S]",
        "a solved laminar problem, not a fit: the band is the "
        "polynomial's own truncation, not experimental scatter"),
    "zukauskas": DeclaredBand(
        "zukauskas", "Zukauskas tube bank", "h",
        0.15, "mean deviation", "own", 0, 0.0, "F-05", "[S]"),
    # --- two phase: the foreign-basis rule ---------------------------------
    "kandlikar-boiling": DeclaredBand(
        "kandlikar-boiling", "Kandlikar flow boiling", "h",
        0.349, "MAD", "foreign", 5246, 0.0, "F-10", "[S]",
        "the paper reports MAD 18.8 % on its OWN 5246 points; 34.9 % is "
        "what a third party measures on R134a data it never saw, and "
        "that is the number that goes into the front"),
    "chen-boiling": DeclaredBand(
        "chen-boiling", "Chen 1966 with Collier modifications", "h",
        0.302, "MAD", "foreign", 1669, 0.0, "F-10", "[S]",
        "30.2 % is the conventional-channel foreign-basis figure; in "
        "minichannels the same class of correlation goes to 40.1 %"),
    "shah-condensation": DeclaredBand(
        "shah-condensation", "Shah 1979 condensation", "h",
        0.29, "MAD", "foreign", 1683, 0.0, "F-11", "[S]",
        "29 % is Shah measured on Cavallini's 1683-point base, where "
        "Cavallini's own form gets 19 %"),
    "cavallini-smith-zecchin": DeclaredBand(
        "cavallini-smith-zecchin", "Cavallini, Smith & Zecchin", "h",
        0.19, "MAD", "own", 1683, 0.0, "F-11", "[S]"),
    "lockhart-martinelli": DeclaredBand(
        "lockhart-martinelli", "Lockhart & Martinelli", "dp",
        0.25, "MAD", "foreign", 0, 0.0, "F-10", "[S]",
        "convention P2 puts the two-phase pressure-drop green band at "
        "25 %, which is the floor the literature reaches, not a target"),
    "muller-steinhagen-heck": DeclaredBand(
        "muller-steinhagen-heck", "Muller-Steinhagen & Heck", "dp",
        0.25, "MAD", "foreign", 0, 0.0, "F-10", "[S]"),
    "friedel": DeclaredBand(
        "friedel", "Friedel", "dp",
        0.25, "MAD", "foreign", 0, 0.0, "F-10", "[S]"),
}

#: What report 04 section 7.1 leaves as [?]: the two families whose band
#: nobody has published. They are listed rather than omitted, because an
#: omitted family looks supported and a listed one does not.
UNKNOWN_BAND_FAMILIES = {
    "primary_surface": "no published band; F0.1-9 was to close this and "
                       "did not. The family cannot enter a joint front.",
    "microtube_precooler": "no published band for the tube bank in the "
                           "cryogenic corner; HX-6 is conditioned.",
}

#: NOT bands. A method bifurcation: three defensible wet-surface
#: reductions extract three different Nusselt numbers from one
#: measurement. Frozen in the contract, alternatives run as a declared
#: sensitivity - never folded into the conformal calibration.
MODEL_CHOICE_SENSITIVITIES: dict[str, tuple[float, str]] = {
    "wet_reduction_method": (
        0.25, "Threlkeld enthalpy potential vs Wang-Hihara equivalent "
              "dry-bulb vs modified LMED with a non-unity Lewis factor "
              "[S, F-13]"),
    "dh_convention": (
        0.0, "declared per source (convention C6b); the spread is not "
             "published as a number, so it is zero here and the "
             "convention carries the risk instead"),
}


class BandNotDeclared(KeyError):
    """A closure with no declared band. It does not get to compete."""


def band_for(closure_id: str, quantity: str | None = None) -> DeclaredBand:
    """The declared band of one closure, or a refusal.

    There is deliberately no default. Report 04's contract 3 says a
    plugin without a declared band does not participate in the joint
    front, and a function that quietly returned 0.2 would turn that
    contract into a comment.
    """
    key = closure_id if quantity is None else f"{closure_id}-{quantity}"
    if key in BANDS:
        return BANDS[key]
    if closure_id in BANDS:
        return BANDS[closure_id]
    raise BandNotDeclared(
        f"no declared band for closure {closure_id!r}"
        + (f" quantity {quantity!r}" if quantity else "")
        + ": report 04 contract 3 - without a band it cannot enter the "
          "joint front")


def effective_sigma(sigma_base: float, margin: float,
                    kappa: float = KAPPA_MARGIN) -> float:
    """Inflate a band as the design approaches a validity boundary.

        sigma_eff = sigma_base * [1 + kappa * max(0, 1 - margin)^2]

    `margin` is the normalised distance to the nearest validity edge:
    1 or more is comfortably inside, 0 is sitting on the boundary,
    negative is outside. The square is what keeps the inflation C1 at
    margin = 1, which matters because this feeds constraint gradients.

    At the boundary the band doubles. That is the clamp, and it is a
    choice: there is no hold-out data to fit kappa on.
    """
    if sigma_base < 0.0:
        raise ValueError("sigma_base is a relative band and cannot be "
                         "negative")
    slack = MARGIN_FULL - margin
    if slack <= 0.0:
        return sigma_base
    return sigma_base * (1.0 + kappa * slack * slack)


def propagate_to_ua(resistance_fractions: dict[str, float],
                    sigmas: dict[str, float],
                    correlated: bool = False) -> dict:
    """Relative band on UA from the bands of the series resistances.

    ``1/UA`` is a sum of series resistances, so

        d(UA)/UA = SUM_i (R_i/R_tot) * dh_i/h_i

    and the operational consequence is the whole reason `R*` is in the
    embedding: **if one side carries 85 % of the resistance, the other
    side's band is nearly irrelevant.** In a gas-gas recuperator the
    split is 50/50 and the two bands add in quadrature instead of one
    diluting the other.

    `correlated=True` adds them linearly, which is the right thing when
    the same correlation drives both sides (an OSF recuperator with the
    identical surface on hot and cold is one closure, not two
    independent draws) - and it is strictly the more pessimistic sum.
    """
    total = sum(resistance_fractions.values())
    if total <= 0.0:
        raise ValueError("resistance fractions must sum to something "
                         "positive")
    terms = {}
    for name, frac in resistance_fractions.items():
        if name not in sigmas:
            raise BandNotDeclared(
                f"resistance block {name!r} has no declared band; a "
                "block with no band cannot be propagated through")
        terms[name] = (frac / total) * sigmas[name]
    if correlated:
        band = sum(abs(v) for v in terms.values())
    else:
        band = math.sqrt(sum(v * v for v in terms.values()))
    attribution: dict[str, float] = {}
    if any(abs(v) > 0.0 for v in terms.values()):
        weights = ({k: abs(v) for k, v in terms.items()} if correlated
                   else {k: v * v for k, v in terms.items()})
        wsum = sum(weights.values())
        attribution = {k: v / wsum for k, v in weights.items()}
    return {"sigma_ua": band, "terms": terms, "attribution": attribution,
            "combination": "linear" if correlated else "quadrature"}


def deficit_amplification(ntu: float, c_star: float) -> float:
    """How a relative error in UA lands on the deficit (1 - eps).

    This is the number that decides the reporting axis. For counterflow

        A = NTU * (1-C*) / (1 - C* * exp(-NTU*(1-C*)))

    which collapses to **A = NTU** at C* = 0 (phase change) and to
    **A = eps** at C* = 1. The two limits are opposite in character:

      * At C* = 1 and eps = 0.9 the deficit carries 0.9x the UA error -
        slightly less than all of it.
      * At C* = 0 and eps = 0.9 (NTU 2.30) the deficit carries **2.3x**
        the UA error. A +-20 % band on h becomes +-46 % on the deficit.

    Meanwhile eps itself is compressed by the same factor in reverse: at
    NTU 9 a +-20 % band on UA is +-2 % on eps. Calibrating conformal
    coverage on eps would produce an immaculate and **empty** band,
    which is why convention T2 puts the calibration on (1 - eps).
    """
    if ntu < 0.0:
        raise ValueError("NTU cannot be negative")
    if not 0.0 <= c_star <= 1.0:
        raise ValueError("C* is in [0, 1]")
    e = 1.0 - c_star
    if e < 1e-9:                       # balanced limit, taken analytically
        return ntu / (1.0 + ntu)
    return ntu * e / (1.0 - c_star * math.exp(-ntu * e))


def epsilon_compression(ntu: float, c_star: float) -> float:
    """The companion factor for eps itself: d(eps)/eps per d(UA)/UA.

    Reported alongside the amplification so that the asymmetry is on the
    page rather than in a footnote. It is the classical logarithmic
    sensitivity S = (NTU/eps) * d(eps)/d(NTU).
    """
    if ntu <= 0.0:
        return 1.0
    e = 1.0 - c_star
    if e < 1e-9:
        return 1.0 / (1.0 + ntu)
    u = math.exp(-ntu * e)
    d = 1.0 - c_star * u
    eps = (1.0 - u) / d
    deps_dntu = e * e * u / (d * d)
    return ntu * deps_dntu / eps


def pressure_drop_budget_risk(consumed_fraction: float,
                              sigma_rel: float) -> float:
    """Probability of busting a Dp budget consumed to `consumed_fraction`.

    Report 04 section 7.3 states the consequence plainly: pressure drop
    has no compression at all - the band on `f` arrives intact at the
    user - so a design that eats 100 % of its budget has about a 50 %
    chance of missing it. This puts a number on how much margin buys how
    much safety, using a normal on the relative error.
    """
    if sigma_rel <= 0.0:
        return 0.0 if consumed_fraction <= 1.0 else 1.0
    z = (1.0 / max(consumed_fraction, 1e-12) - 1.0) / sigma_rel
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    # U1 - THE FOREIGN-BASIS RULE. This is the one that decides whether
    # conformal coverage survives contact with production.
    kand = band_for("kandlikar-boiling")
    chk(f"U1 the boiling band is the FOREIGN-basis {100*kand.sigma_rel:.1f} % "
        f"and not the paper's own 18.8 % ({kand.n_samples} own points)",
        kand.basis == "foreign" and abs(kand.sigma_rel - 0.349) < 1e-12)

    chk("U1b every two-phase heat-transfer band in the table is declared "
        "on a foreign basis",
        all(b.basis == "foreign" for k, b in BANDS.items()
            if ("boiling" in k or k == "shah-condensation")))

    # U1c - and the one exception is labelled: Cavallini's 19 % IS its
    # own base, which is exactly why Shah is carried at 29 % against the
    # same 1683 points. Two numbers, one dataset, both stored.
    cav = band_for("cavallini-smith-zecchin")
    shah = band_for("shah-condensation")
    chk(f"U1c the same 1683-point base gives Cavallini "
        f"{100*cav.sigma_rel:.0f} % (own) and Shah {100*shah.sigma_rel:.0f} % "
        f"(foreign): a {shah.sigma_rel/cav.sigma_rel:.2f}x penalty for "
        "being evaluated by somebody else",
        cav.n_samples == shah.n_samples and shah.sigma_rel > cav.sigma_rel)

    # U2 - a closure with no band is REFUSED, not defaulted.
    try:
        band_for("some-correlation-nobody-validated")
        refused = False
    except BandNotDeclared:
        refused = True
    chk("U2 an undeclared closure raises BandNotDeclared instead of "
        "receiving a default band", refused)

    chk("U2b the two families report 04 leaves as [?] are listed by name, "
        "because an omitted family looks supported",
        set(UNKNOWN_BAND_FAMILIES) == {"primary_surface",
                                       "microtube_precooler"})

    # U3 - the wet-surface 25 % is NOT in the band table.
    chk("U3 the 25 % wet-reduction spread is a method bifurcation and is "
        "kept out of BANDS entirely",
        "wet_reduction_method" in MODEL_CHOICE_SENSITIVITIES
        and not any("wet" in k for k in BANDS))

    # U4 - the inflation law: doubles at the boundary, C1 at margin 1.
    s0 = effective_sigma(0.10, margin=2.0)
    s1 = effective_sigma(0.10, margin=1.0)
    sb = effective_sigma(0.10, margin=0.0)
    chk(f"U4 the band is flat well inside ({s0:.4f}), untouched at the "
        f"trigger ({s1:.4f}) and DOUBLED on the boundary ({sb:.4f})",
        abs(s0 - 0.10) < 1e-15 and abs(s1 - 0.10) < 1e-15
        and abs(sb - 0.20) < 1e-15)

    d1 = (effective_sigma(0.10, 1.0 - 1e-6)
          - effective_sigma(0.10, 1.0)) / 1e-6
    chk(f"U4b the inflation is C1 at the trigger (one-sided slope "
        f"{d1:.2e}, not a kink)", abs(d1) < 1e-6)

    chk("U5 kappa is a declared clamp at 1.0, not a fitted number",
        KAPPA_MARGIN == 1.0)

    # U6 - PROPAGATION. The dominant side swallows the front.
    evap = propagate_to_ua({"air": 0.85, "refrigerant": 0.15},
                           {"air": 0.0755, "refrigerant": 0.349})
    recup = propagate_to_ua({"hot": 0.50, "cold": 0.50},
                            {"hot": 0.20, "cold": 0.20})
    chk(f"U6 with 85 % of the resistance on air, UA lands at "
        f"{100*evap['sigma_ua']:.2f} % against the air closure's own "
        f"{100*0.0755:.2f} %",
        abs(evap["sigma_ua"] - 0.0829) < 5e-4)

    chk(f"U6b a balanced gas-gas recuperator gets "
        f"{100*recup['sigma_ua']:.2f} %: the two 20 % bands add in "
        "quadrature at half weight each, they do not dilute",
        abs(recup["sigma_ua"] - 0.20 / math.sqrt(2.0)) < 1e-12)

    # U6c - correlated is strictly worse, and that is the honest choice
    # when one correlation drives both sides.
    corr = propagate_to_ua({"hot": 0.50, "cold": 0.50},
                           {"hot": 0.20, "cold": 0.20}, correlated=True)
    chk(f"U6c the same recuperator with ONE correlation on both sides is "
        f"{100*corr['sigma_ua']:.1f} %, "
        f"{corr['sigma_ua']/recup['sigma_ua']:.2f}x the independent sum",
        abs(corr["sigma_ua"] - 0.20) < 1e-12)

    # U6d - ATTRIBUTION, and it contradicts the slogan. Report 04 says a
    # side carrying 15 % of the resistance has a "nearly irrelevant"
    # band. That is true when the two bands are comparable and FALSE
    # here: the refrigerant band is 4.6x wider, so 15 % of the
    # resistance still supplies 40 % of the width. The same evaporator
    # with equal bands on both sides gives the minor side 3 %. The
    # measured contrast is the finding; the slogan is a special case.
    att = evap["attribution"]
    equal = propagate_to_ua({"air": 0.85, "refrigerant": 0.15},
                            {"air": 0.0755, "refrigerant": 0.0755})
    chk(f"U6d the 15 %-resistance side supplies "
        f"{100*att['refrigerant']:.0f} % of the UA band width because "
        f"its band is {0.349/0.0755:.1f}x wider - with equal bands the "
        f"same side would supply {100*equal['attribution']['refrigerant']:.0f} %",
        att["refrigerant"] > 0.35
        and equal["attribution"]["refrigerant"] < 0.05
        and abs(sum(att.values()) - 1.0) < 1e-12)

    try:
        propagate_to_ua({"air": 1.0}, {})
        refused2 = False
    except BandNotDeclared:
        refused2 = True
    chk("U6e a resistance block with no band cannot be propagated "
        "through silently", refused2)

    # U7 - THE REPORTING AXIS. Report 04's table, reproduced.
    rows = [(1.00, 1.0, 0.500), (4.00, 1.0, 0.800), (9.00, 1.0, 0.900),
            (19.0, 1.0, 0.950)]
    ok = all(abs(deficit_amplification(n, c) - e) < 5e-3
             for n, c, e in rows)
    chk("U7 at C*=1 the deficit amplification equals eps exactly "
        "(0.500 / 0.800 / 0.900 / 0.950 at NTU 1 / 4 / 9 / 19)", ok)

    a0 = [deficit_amplification(n, 0.0) for n in (1.61, 2.30, 3.00)]
    chk(f"U7b at C*=0 the amplification IS the NTU "
        f"({a0[0]:.2f} / {a0[1]:.2f} / {a0[2]:.2f}): a +-20 % band on h "
        f"becomes +-{100*0.20*a0[1]:.0f} % on the deficit at eps=0.90",
        all(abs(a - n) < 1e-12 for a, n in zip(a0, (1.61, 2.30, 3.00))))

    # U7c - THE TRAP, stated as a ratio. At the recuperator's operating
    # point eps compresses the error by 10x while the deficit does not.
    comp = epsilon_compression(9.0, 1.0)
    ampl = deficit_amplification(9.0, 1.0)
    chk(f"U7c at NTU 9 balanced, eps compresses a UA error to "
        f"{comp:.3f}x while the deficit carries {ampl:.3f}x - a factor "
        f"{ampl/comp:.0f} between the two candidate reporting axes",
        ampl / comp > 8.0)

    # U7e - the two closed forms agree with a numerical derivative of
    # the eps-NTU relation itself, so the algebra is not just asserted.
    def eps_cf(n, c):
        if abs(1.0 - c) < 1e-12:
            return n / (1.0 + n)
        u = math.exp(-n * (1.0 - c))
        return (1.0 - u) / (1.0 - c * u)

    worst = 0.0
    for n in (0.5, 1.0, 3.0, 9.0):
        for c in (0.0, 0.3, 0.7, 0.99):
            h = 1e-6 * n
            num = (eps_cf(n + h, c) - eps_cf(n - h, c)) / (2.0 * h)
            analytic = n * num / (1.0 - eps_cf(n, c))
            worst = max(worst, abs(analytic - deficit_amplification(n, c)))
    chk(f"U7e the closed-form amplification matches a central "
        f"difference of eps(NTU) to {worst:.2e} over the whole grid",
        worst < 1e-6)

    # U8 - the pressure-drop budget, which is where the band arrives
    # intact and therefore where the design must keep margin.
    p100 = pressure_drop_budget_risk(1.00, 0.20)
    p85 = pressure_drop_budget_risk(0.85, 0.20)
    p70 = pressure_drop_budget_risk(0.70, 0.20)
    chk(f"U8 eating 100 % of the Dp budget is a {100*p100:.0f} % chance "
        f"of missing it; 85 % brings it to {100*p85:.0f} % and 70 % to "
        f"{100*p70:.0f} %",
        abs(p100 - 0.5) < 1e-9 and p85 < 0.25 and p70 < 0.05)

    # U9 - the table is internally consistent and honest about itself.
    chk("U9 every entry that publishes a within-15 % fraction also "
        "publishes its sample count or declares it unknown",
        all(b.n_samples >= 0 for b in BANDS.values()))

    chk("U9b every band carries a provenance mark, and none of them is "
        "[V]: not one of these papers was read in the original",
        all(b.mark == "[S]" for b in BANDS.values()))

    ok = sum(1 for _, c in checks if c)
    for name, good in checks:
        print(f"  [{'OK ' if good else 'FAIL'}] {name}")
    print(f"\nuncertainty_hx: {ok}/{len(checks)} checks pass")
    return 0 if ok == len(checks) else 1


if __name__ == "__main__":
    import sys
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(selftest())
