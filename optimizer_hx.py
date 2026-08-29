"""QUASAR Phy-HX - layers 2-4: surrogate, Mondrian conformal, NSGA-II.

The core is ported from the family and almost all of it is verbatim in
spirit: an ensemble of small MLPs, split conformal on normalised
residuals, isotonic recalibration on top, and NSGA-II with Deb's
constrained dominance. What is NEW here is a single idea, and report 04
argues it is the difference between a front that means something and a
front that ranks correlations:

    **The dominance is evaluated on the PESSIMISTIC merit.**

The reason is arithmetic, not philosophical. A louvered single-phase
correlation carries a mean deviation of 7.6 %; a boiling correlation
evaluated on somebody else's data carries 30-40 %. Order the joint front
on point estimates and the wide-banded family wins or loses on where its
correlation happens to be optimistic, not on its physics. So each
objective is compared at the unfavourable edge of its conformal
interval, the recommended front is the pessimistic one, and the distance
to the optimistic front is reported as **the value of reducing the
uncertainty** - a product of the system, not an internal diagnostic.

Two supporting decisions:

  * **The conformal quantile is per Mondrian cell (family x mode), not
    global.** A global quantile is dominated by the worst cell and hands
    every family the boiling correlation's band.

  * **The quality gate is per cell too, and it BLOCKS on an
    under-populated cell rather than averaging it away.** A global R2 of
    0.95 with the boiling cell sitting at 0.6 is a passing gate on a
    model that is wrong exactly where the front is decided. This is the
    same failure Phy-CT found when criterion A1 turned out to rest on 2
    of the 25 points of its band, because the band builder truncated in
    silence.

Usage:
    python optimizer_hx.py          # self-test
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import design_space_hx as ds                 # noqa: E402
from interfaces_hx import ContractError, InfeasibleDesign   # noqa: E402

SEED = 20260827
ALPHA = 0.10
K_ENSEMBLE = 5
CAL_FRAC = 0.25

#: Minimum calibration points in a Mondrian cell before its quantile is
#: allowed to mean anything. Report 04: "if the boiling cell ends up
#: with 12 points, its quantile is worth nothing".
CELL_N_MIN = 25


# =============================================================================
# 1. The network - ported
# =============================================================================


class _Adam:
    def __init__(self, params, lr=2e-3):
        self.params = list(params)
        self.lr = lr
        self.m = [np.zeros_like(p) for p in self.params]
        self.v = [np.zeros_like(p) for p in self.params]
        self.t = 0

    def step(self, grads):
        self.t += 1
        b1 = 1.0 - 0.9 ** self.t
        b2 = 1.0 - 0.999 ** self.t
        for p, g, m, v in zip(self.params, grads, self.m, self.v):
            m[:] = 0.9 * m + 0.1 * g
            v[:] = 0.999 * v + 0.001 * g ** 2
            p -= self.lr * (m / b1) / (np.sqrt(v / b2) + 1e-8)


class _MLP:
    def __init__(self, d_in, d_out, hidden=(64, 64), seed=0):
        r = np.random.default_rng(seed)
        sizes = [d_in, *hidden, d_out]
        self.W, self.b = [], []
        for i in range(len(sizes) - 1):
            sc = math.sqrt(2.0 / (sizes[i] + sizes[i + 1]))
            self.W.append(r.normal(0, sc, (sizes[i], sizes[i + 1])))
            self.b.append(np.zeros(sizes[i + 1]))

    @staticmethod
    def _act(z):                       # SiLU
        s = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
        return z * s

    @staticmethod
    def _act_grad(z):
        s = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
        return s * (1 + z * (1 - s))

    def forward(self, X, cache=False):
        a, acts, zs = X, [X], []
        for i in range(len(self.W)):
            z = a @ self.W[i] + self.b[i]
            zs.append(z)
            a = self._act(z) if i < len(self.W) - 1 else z
            acts.append(a)
        return (a, acts, zs) if cache else a

    def _backward(self, acts, zs, out, yb, wd):
        delta = 2.0 * (out - yb) / out.shape[0]
        gW = [None] * len(self.W)
        gb = [None] * len(self.b)
        for i in reversed(range(len(self.W))):
            gW[i] = acts[i].T @ delta + wd * self.W[i]
            gb[i] = delta.sum(axis=0)
            if i > 0:
                delta = (delta @ self.W[i].T) * self._act_grad(zs[i - 1])
        return gW, gb

    def train(self, X, Y, Xv, Yv, epochs=400, lr=3e-3, batch=32,
              weight_decay=1e-5, patience=40, seed=0):
        r = np.random.default_rng(seed)
        opt = _Adam(self.W + self.b, lr=lr)
        best_val, best_state, since = np.inf, None, 0
        n = X.shape[0]
        for _ep in range(epochs):
            idx = r.permutation(n)
            for s in range(0, n, batch):
                bi = idx[s:s + batch]
                out, acts, zs = self.forward(X[bi], cache=True)
                gW, gb = self._backward(acts, zs, out, Y[bi], weight_decay)
                opt.step(gW + gb)
            val = float(np.mean((self.forward(Xv) - Yv) ** 2))
            if val < best_val - 1e-7:
                best_val, since = val, 0
                best_state = ([w.copy() for w in self.W],
                              [b.copy() for b in self.b])
            else:
                since += 1
                if since >= patience:
                    break
        if best_state:
            self.W, self.b = best_state
        return best_val


# =============================================================================
# 2. Conformal and isotonic - ported
# =============================================================================


def conformal_quantile(residuals, sigmas, alpha: float = ALPHA) -> float:
    """Split-conformal quantile of the NORMALISED scores.

        s_i = |y_i - mu(x_i)| / sigma(x_i)
        q = the ceil((n+1)(1-alpha))/n quantile of {s_i}

    Below eight points it returns 2.0 - the +-2 sigma heuristic - because
    the quantile is not defined, and returning a number computed from six
    points would be worse than admitting that.
    """
    s = np.abs(np.asarray(residuals, dtype=float).ravel()) / np.maximum(
        np.asarray(sigmas, dtype=float).ravel(), 1e-9)
    s = s[np.isfinite(s)]
    n = len(s)
    if n < 8:
        return 2.0
    k = math.ceil((n + 1) * (1.0 - alpha))
    return float(np.max(s)) if k > n else float(np.sort(s)[k - 1])


def isotonic_fit(x, y) -> tuple:
    """Pool-adjacent-violators. Kuleshov, Fenner & Ermon (2018)."""
    order = np.argsort(x)
    xs, ys = np.asarray(x)[order], np.asarray(y)[order].astype(float)
    w = np.ones_like(ys)
    i = 0
    while i < len(ys) - 1:
        if ys[i] > ys[i + 1] + 1e-15:
            tw = w[i] + w[i + 1]
            av = (ys[i] * w[i] + ys[i + 1] * w[i + 1]) / tw
            ys[i] = ys[i + 1] = av
            w[i] = w[i + 1] = tw
            j = i
            while j > 0 and ys[j - 1] > ys[j] + 1e-15:
                t2 = w[j - 1] + w[j]
                a2 = (ys[j - 1] * w[j - 1] + ys[j] * w[j]) / t2
                ys[j - 1] = ys[j] = a2
                w[j - 1] = w[j] = t2
                j -= 1
            i = max(j - 1, 0)
        else:
            i += 1
    return xs, ys


# Acklam's inverse normal CDF. |rel err| < 1.15e-9, and it keeps the
# "pure NumPy in the core" invariant: SciPy is not a dependency and
# math.erfinv does not exist.
_A = (-3.969683028665376e+01, 2.209460984245205e+02,
      -2.759285104469687e+02, 1.383577518672690e+02,
      -3.066479806614716e+01, 2.506628277459239e+00)
_B = (-5.447609879822406e+01, 1.615858368580409e+02,
      -1.556989798598866e+02, 6.680131188771972e+01,
      -1.328068155288572e+01)
_C = (-7.784894002430293e-03, -3.223964580411365e-01,
      -2.400758277161838e+00, -2.549732539343734e+00,
      4.374664141464968e+00, 2.938163982698783e+00)
_D = (7.784695709041462e-03, 3.224671290700398e-01,
      2.445134137142996e+00, 3.754408661907416e+00)
_PLOW, _PHIGH = 0.02425, 1.0 - 0.02425


def probit(p: float) -> float:
    if p <= 0.0:
        return -float("inf")
    if p >= 1.0:
        return float("inf")
    if p < _PLOW:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((_C[0] * q + _C[1]) * q + _C[2]) * q + _C[3]) * q
                 + _C[4]) * q + _C[5]) / ((((_D[0] * q + _D[1]) * q
                                            + _D[2]) * q + _D[3]) * q + 1.0)
    if p > _PHIGH:
        return -probit(1.0 - p)
    q = p - 0.5
    r = q * q
    return (((((_A[0] * r + _A[1]) * r + _A[2]) * r + _A[3]) * r
             + _A[4]) * r + _A[5]) * q / (((((_B[0] * r + _B[1]) * r
                                             + _B[2]) * r + _B[3]) * r
                                           + _B[4]) * r + 1.0)


class IsotonicCalibrator:
    """Recalibrates every level, not only 1 - alpha.

    The conformal quantile guarantees marginal coverage at ONE level. A
    report that draws bars at 50 %, 68 % and 95 % has no guarantee at any
    of them: an ensemble sigma can be honest at 90 % and lying at 50 %.
    Below twenty calibration points it declares `fitted = False` and
    returns the identity - announced degradation rather than a
    calibration invented from four numbers.
    """

    LEVELS = (0.30, 0.50, 0.68, 0.80, 0.90, 0.95, 0.99)

    def __init__(self):
        self.fitted = False
        self.nominal = np.array(self.LEVELS, dtype=float)
        self.observed = np.array(self.LEVELS, dtype=float)
        self.n_cal = 0

    def fit(self, residuals, sigmas) -> "IsotonicCalibrator":
        s = np.abs(np.asarray(residuals).ravel()) / np.maximum(
            np.asarray(sigmas).ravel(), 1e-9)
        s = s[np.isfinite(s)]
        self.n_cal = int(len(s))
        if self.n_cal < 20:
            self.fitted = False
            return self
        obs = np.array([float(np.mean(s <= probit(0.5 * (1.0 + lv))))
                        for lv in self.LEVELS])
        _, obs_iso = isotonic_fit(self.nominal, obs)
        self.observed = np.asarray(obs_iso, dtype=float)
        self.fitted = True
        return self

    def level_for(self, target: float) -> float:
        if not self.fitted:
            return float(target)
        return float(np.interp(target, self.observed, self.nominal,
                               left=self.nominal[0], right=self.nominal[-1]))

    def z_for(self, target: float) -> float:
        return probit(0.5 * (1.0 + self.level_for(target)))

    def report(self) -> dict:
        return {"fitted": self.fitted, "n_cal": self.n_cal,
                "levels_nominal": [float(x) for x in self.nominal],
                "coverage_observed": [float(x) for x in self.observed],
                "max_gap": (float(np.max(np.abs(self.observed
                                                - self.nominal)))
                            if self.fitted else None)}


def reliability_curve(residuals, sigmas,
                      levels=(0.5, 0.68, 0.8, 0.9, 0.95, 0.99)) -> dict:
    s = np.abs(np.asarray(residuals).ravel()) / np.maximum(
        np.asarray(sigmas).ravel(), 1e-9)
    s = s[np.isfinite(s)]
    return {float(lv): (float(np.mean(s <= probit(0.5 * (1.0 + lv))))
                        if len(s) else float("nan")) for lv in levels}


# =============================================================================
# 3. The ensemble, and the Mondrian partition over it
# =============================================================================


class EnsembleSurrogate:
    """K small MLPs on bootstrap resamples. Mean is mu, spread is sigma."""

    def __init__(self, k: int = K_ENSEMBLE, seed: int = SEED,
                 alpha: float = ALPHA):
        self.k = int(k)
        self.seed = int(seed)
        self.alpha = float(alpha)
        self.members: list[_MLP] = []
        self.x_mean = self.x_std = None
        self.y_mean = self.y_std = None
        self.q_conformal = 2.0
        self.iso = IsotonicCalibrator()
        self.metrics: dict = {}

    def fit(self, X, Y, rng=None) -> dict:
        r = rng if rng is not None else np.random.default_rng(self.seed)
        X = np.asarray(X, dtype=float)
        Y = np.atleast_2d(np.asarray(Y, dtype=float))
        if Y.shape[0] != X.shape[0]:
            Y = Y.T
        # Standardise the input. Without it one feature in large units
        # saturates the first layer and the ensemble learns nothing -
        # the embedding being well scaled is desirable, the surrogate not
        # depending on it is mandatory.
        self.x_mean, self.x_std = X.mean(axis=0), X.std(axis=0) + 1e-9
        Xn = (X - self.x_mean) / self.x_std
        self.y_mean, self.y_std = Y.mean(axis=0), Y.std(axis=0) + 1e-9
        Yn = (Y - self.y_mean) / self.y_std

        n = Xn.shape[0]
        n_cal = max(int(CAL_FRAC * n), 8)
        n_val = max(int(0.15 * n), 6)
        perm = r.permutation(n)
        ci, vi, ti = (perm[:n_cal], perm[n_cal:n_cal + n_val],
                      perm[n_cal + n_val:])
        if len(ti) < 10:
            raise ContractError(
                f"{n} points cannot be split into calibration, validation "
                "and training sets; the surrogate refuses rather than "
                "training on the set it will be judged on")

        self.members = []
        for kk in range(self.k):
            boot = r.integers(0, len(ti), len(ti))
            m = _MLP(Xn.shape[1], Yn.shape[1], seed=self.seed + kk)
            m.train(Xn[ti][boot], Yn[ti][boot], Xn[vi], Yn[vi],
                    seed=self.seed + kk)
            self.members.append(m)

        mu_c, sd_c = self._predict_norm_raw(Xn[ci])
        res_c = Yn[ci] - mu_c
        self.q_conformal = conformal_quantile(res_c, sd_c, self.alpha)
        self.iso.fit(res_c, sd_c)
        gap_cal, gap_raw, _ok = split_reliability_gap(res_c, sd_c)

        mu_v, sd_v = self._predict_norm_raw(Xn[vi])
        ss_res = np.sum((Yn[vi] - mu_v) ** 2, axis=0)
        ss_tot = np.sum((Yn[vi] - Yn[vi].mean(axis=0)) ** 2, axis=0) + 1e-30
        cov = float(np.mean(np.abs(res_c) <= self.q_conformal * sd_c))
        self.metrics = {
            "n": n, "n_cal": len(ci), "n_val": len(vi), "n_train": len(ti),
            "r2": [float(v) for v in (1.0 - ss_res / ss_tot)],
            "q_conformal": float(self.q_conformal),
            "coverage_conformal": cov,
            "reliability_gap_raw": float(gap_raw),
            "reliability_gap_calibrated": float(gap_cal),
        }
        return self.metrics

    def _predict_norm_raw(self, Xn):
        preds = np.stack([m.forward(np.asarray(Xn, dtype=float))
                          for m in self.members])
        return preds.mean(axis=0), preds.std(axis=0) + 1e-12

    def predict(self, X, conformal: bool = False, level=None):
        Xn = (np.atleast_2d(np.asarray(X, dtype=float)) - self.x_mean) \
            / self.x_std
        mu_n, sd_n = self._predict_norm_raw(Xn)
        if level is not None:
            sd_n = sd_n * self.iso.z_for(float(level))
        elif conformal:
            sd_n = sd_n * self.q_conformal
        return mu_n * self.y_std + self.y_mean, sd_n * self.y_std


def combined_sigma(sigma_model, mu, declared_band: float):
    """Model disagreement and declared correlation band, in quadrature.

    **The ensemble spread is not the uncertainty of this project**, and
    the self-test measures the difference rather than asserting it. Five
    bootstrapped networks agreeing tells you the surrogate is
    self-consistent; it says nothing about whether Manglik-Bergles
    agrees with a brazed core. The second is the dominant term, it comes
    from the frozen band table, and it is **heteroscedastic in the way
    the residual actually is** - proportional to the predicted value,
    because a correlation band is a percentage.

    Score the conformal on the ensemble spread alone and the calibration
    is left with a reliability gap that isotonic recalibration cannot
    close, because the shape is wrong and not just the scale. That gap
    is measured in the self-test, before and after.
    """
    sm = np.asarray(sigma_model, dtype=float)
    return np.sqrt(sm * sm + (float(declared_band)
                              * np.abs(np.asarray(mu, dtype=float))) ** 2)


@dataclass
class CellReport:
    cell: tuple
    n: int
    q_conformal: float
    r2: list
    coverage: float
    reliability_gap: float          # AFTER recalibration, out of sample
    reliability_gap_raw: float      # the ensemble sigma on its own
    status: str          # "green" | "thin" | "blocked" | "out_of_scope"
    note: str = ""


def split_reliability_gap(residuals, sigmas) -> tuple:
    """Reliability of the RECALIBRATED interval, measured out of sample.

    The ported version measures the isotonic map's own fit, which is the
    raw miscalibration with the noise ironed out - it says how badly the
    ensemble sigma is scaled, not how well the correction works. That
    number is always large here, because an ensemble of five members
    understates its own spread by a factor of three to seven, which is
    precisely why the correction exists.

    So the calibration residuals are split: the isotonic map is fitted on
    one half and the coverage it delivers is measured on the other. Below
    forty points there are not two halves worth having, and the function
    says so by returning the raw gap and `False`.
    """
    res = np.asarray(residuals, dtype=float).ravel()
    sig = np.asarray(sigmas, dtype=float).ravel()
    raw = max(abs(v - lv) for lv, v in reliability_curve(res, sig).items())
    n = len(res)
    if n < 40:
        return raw, raw, False
    half = n // 2
    iso = IsotonicCalibrator().fit(res[:half], sig[:half])
    if not iso.fitted:
        return raw, raw, False
    s_test = np.abs(res[half:]) / np.maximum(sig[half:], 1e-9)
    gap = max(abs(float(np.mean(s_test <= iso.z_for(lv))) - lv)
              for lv in IsotonicCalibrator.LEVELS)
    return gap, raw, True


class MondrianConformal:
    """One conformal quantile per (family, mode) cell, and a gate per cell.

    The partition is the point. A single global quantile is set by the
    worst-behaved cell, which in this project means every family in the
    front inherits the boiling correlation's band and the comparison
    stops meaning anything. Splitting costs a mask and a group-by.

    The gate is also per cell, and it BLOCKS rather than averages: a cell
    with fewer than `n_min` calibration points is reported as such and
    stops the gate unless it has been declared out of scope by name.
    """

    R2_MIN = 0.85
    Q_MAX = 6.0
    GAP_MAX = 0.15

    def __init__(self, alpha: float = ALPHA, n_min: int = CELL_N_MIN,
                 out_of_scope: tuple = ()):
        self.alpha = float(alpha)
        self.n_min = int(n_min)
        self.out_of_scope = tuple(out_of_scope)
        self.cells: dict = {}
        self.reports: dict = {}
        self.global_quantile = 2.0

    def fit(self, per_cell: dict) -> "MondrianConformal":
        """`per_cell` maps a cell key to a fitted EnsembleSurrogate plus
        its calibration residuals and sigmas."""
        all_res, all_sig = [], []
        for cell, blob in per_cell.items():
            res = np.asarray(blob["residuals"], dtype=float).ravel()
            sig = np.asarray(blob["sigmas"], dtype=float).ravel()
            all_res.append(res)
            all_sig.append(sig)
            q = conformal_quantile(res, sig, self.alpha)
            cov = float(np.mean(np.abs(res) <= q * np.maximum(sig, 1e-9)))
            gap, gap_raw, _split_ok = split_reliability_gap(res, sig)
            r2 = list(blob.get("r2", []))
            n = int(len(res))
            if cell in self.out_of_scope:
                status = "out_of_scope"
            elif n < self.n_min:
                status = "blocked"
            elif (r2 and min(r2) < self.R2_MIN) or q > self.Q_MAX \
                    or gap > self.GAP_MAX:
                status = "thin"
            else:
                status = "green"
            self.cells[cell] = q
            self.reports[cell] = CellReport(
                cell=cell, n=n, q_conformal=q, r2=r2, coverage=cov,
                reliability_gap=gap, reliability_gap_raw=gap_raw,
                status=status,
                note=("declared out of scope" if status == "out_of_scope"
                      else f"n < n_min={self.n_min}" if status == "blocked"
                      else ""))
        self.global_quantile = conformal_quantile(
            np.concatenate(all_res), np.concatenate(all_sig), self.alpha)
        return self

    def quantile(self, cell) -> float:
        if cell not in self.cells:
            raise KeyError(
                f"no conformal quantile for cell {cell!r}: a design in an "
                "uncalibrated cell cannot be given a band, and giving it "
                "the global one would hand it the worst cell's width")
        return self.cells[cell]

    def gate(self) -> dict:
        blocking = [c for c, r in self.reports.items()
                    if r.status in ("blocked", "thin")]
        return {
            "passed": not blocking,
            "blocking_cells": blocking,
            "cells": {str(c): {"n": r.n, "q": r.q_conformal, "r2": r.r2,
                               "coverage": r.coverage,
                               "reliability_gap": r.reliability_gap,
                               "reliability_gap_raw": r.reliability_gap_raw,
                               "status": r.status, "note": r.note}
                      for c, r in self.reports.items()},
            "global_quantile": self.global_quantile,
            "note": ("an aggregate can hide an empty cell: the gate "
                     "reports every cell with its n and its R2 and "
                     "blocks on any under-populated one that has not "
                     "been declared out of scope"),
        }

    def dilution(self) -> dict:
        """How much a family would be over-charged by a global quantile.

        This is the number that justifies the partition existing. If it
        is small the partition is bookkeeping; if it is large, a global
        quantile is charging the narrow-banded family for the wide one's
        correlation.
        """
        return {str(c): self.global_quantile / q if q > 0 else float("inf")
                for c, q in self.cells.items()}


# =============================================================================
# 4. Deb dominance and NSGA-II - ported
# =============================================================================


def dominates(f1, v1, f2, v2) -> bool:
    """Constrained dominance (Deb 2002), family-agnostic by construction.

    Feasible beats infeasible; between infeasibles the smaller violation
    wins; between feasibles it is ordinary Pareto. Nothing about it needs
    to know which family a point came from - which is exactly why the
    categorical can be a label that travels with the point rather than a
    dimension anything is measured along.
    """
    ok1, ok2 = v1 <= 1e-9, v2 <= 1e-9
    if ok1 and not ok2:
        return True
    if ok2 and not ok1:
        return False
    if not ok1 and not ok2:
        return v1 < v2
    return bool(np.all(f1 <= f2) and np.any(f1 < f2))


def fast_nondominated_sort(F, V):
    n = len(F)
    S = [[] for _ in range(n)]
    nd = np.zeros(n, dtype=int)
    fronts = [[]]
    for p in range(n):
        for q in range(n):
            if p == q:
                continue
            if dominates(F[p], V[p], F[q], V[q]):
                S[p].append(q)
            elif dominates(F[q], V[q], F[p], V[p]):
                nd[p] += 1
        if nd[p] == 0:
            fronts[0].append(p)
    i = 0
    while fronts[i]:
        nxt = []
        for p in fronts[i]:
            for q in S[p]:
                nd[q] -= 1
                if nd[q] == 0:
                    nxt.append(q)
        i += 1
        fronts.append(nxt)
    return fronts[:-1]


def crowding(F, idxs):
    d = np.zeros(len(idxs))
    idxs = np.asarray(idxs)
    for j in range(F.shape[1]):
        order = np.argsort(F[idxs, j])
        d[order[0]] = d[order[-1]] = np.inf
        span = F[idxs[order[-1]], j] - F[idxs[order[0]], j] + 1e-12
        for k in range(1, len(idxs) - 1):
            d[order[k]] += (F[idxs[order[k + 1]], j]
                            - F[idxs[order[k - 1]], j]) / span
    return d


# --- the pessimistic and optimistic merits -----------------------------------


def pessimistic(F, B):
    """Every objective at the unfavourable edge. All three are minimised
    here, so the unfavourable edge is the upper one for all of them."""
    return np.asarray(F, dtype=float) + np.asarray(B, dtype=float)


def optimistic(F, B):
    return np.asarray(F, dtype=float) - np.asarray(B, dtype=float)


# =============================================================================
# 5. Per-family optimisation and the joint front
# =============================================================================


@dataclass
class Individual:
    theta: np.ndarray
    rec: dict
    f: np.ndarray
    b: np.ndarray
    g: np.ndarray
    v: float
    family: str
    mode: str
    feasible: bool = field(init=False)

    def __post_init__(self):
        self.feasible = self.v <= 1e-9


class NSGA2:
    """One population per family. Report 04 section 3.3, stage 2.

    Optimising inside each family and joining afterwards preserves the
    per-niche budget and, more importantly, makes the result auditable:
    "why did plate-fin win?" is answered by showing the losing family's
    whole front next to it, with its band. Under a single population
    with the categorical inside, that question has no reproducible
    answer, because the losing family may simply have been under-sampled.
    """

    def __init__(self, family, spec, pop: int = 40, generations: int = 20,
                 seed: int = SEED, use_pessimistic: bool = True,
                 on_generation=None, surrogate=None, fidelity: int = 0):
        self.family = family
        self.spec = spec
        self.pop = int(pop)
        self.generations = int(generations)
        self.rng = np.random.default_rng(seed)
        self.use_pessimistic = bool(use_pessimistic)
        self.evaluations = 0
        #: Called as `on_generation(dict)` after the LHS sample and after
        #: every generation. It is a callback and not a print because the
        #: optimizer is also imported by the gate, the campaign and the
        #: test suite, and a module that writes to stdout on its own is a
        #: module that cannot be used twice.
        self.on_generation = on_generation
        self.history: list = []
        #: The inner loop is ALWAYS cheap. With a trained surrogate it
        #: runs on the L0 physics plus the learned L1 residual; without
        #: one it runs on the L0 physics itself. What it never does is
        #: call the L1: thousands of points per generation at 43 ms each
        #: is not an optimisation, it is a weekend.
        self.surrogate = surrogate
        self.fidelity = int(fidelity)
        self.corrections = 0

    def _evaluate(self, theta) -> Individual | None:
        try:
            rec = ds.evaluate(self.family, theta, self.spec)
        except (InfeasibleDesign, ContractError, ValueError):
            return None
        self.evaluations += 1
        sigma_extra = None
        if self.surrogate is not None:
            try:
                x = ds.embedding(rec)
                mu, sd = self.surrogate.predict([x], conformal=True)
                rec = ds.apply_residual(rec, self.spec, mu[0])
                sigma_extra = np.asarray(sd[0], dtype=float)
                self.corrections += 1
            except Exception:                            # noqa: BLE001
                # A surrogate that cannot speak about a point does not get
                # to guess about it: the L0 physics stands, unlabelled as
                # corrected, and the point still competes.
                sigma_extra = None
        f = ds.objectives(rec, self.spec)
        b = ds.objective_bands(rec, self.spec)
        if sigma_extra is not None:
            # The surrogate's own disagreement widens the band on the
            # objective it corrected, and on that one only. A design the
            # surrogate is unsure about therefore has to be better to win
            # under the pessimistic merit - which is the entire reason
            # the merit is pessimistic.
            b = b.copy()
            b[0] = float(np.hypot(b[0], abs(f[0]) * sigma_extra[0]))
        g = ds.constraints(self.family, rec, self.spec)
        return Individual(theta=rec["theta"], rec=rec, f=f, b=b, g=g,
                          v=ds.violation(g), family=self.family.family_id,
                          mode=getattr(self.family, "mode_hot", "dry"))

    def _merit(self, ind: Individual) -> np.ndarray:
        return pessimistic(ind.f, ind.b) if self.use_pessimistic else ind.f

    def _initial(self) -> list:
        lo, hi = self.family.bounds[:, 0], self.family.bounds[:, 1]
        d = len(lo)
        # Latin hypercube, the same initialisation the family uses.
        cut = (np.arange(self.pop)[:, None] + self.rng.random((self.pop, d))) \
            / self.pop
        for j in range(d):
            self.rng.shuffle(cut[:, j])
        out = []
        for row in cut:
            ind = self._evaluate(lo + row * (hi - lo))
            if ind is not None:
                out.append(ind)
        return out

    def _vary(self, parents: list) -> list:
        lo, hi = self.family.bounds[:, 0], self.family.bounds[:, 1]
        kids = []
        for _ in range(self.pop):
            a, b = self.rng.integers(0, len(parents), 2)
            pa, pb = parents[a].theta, parents[b].theta
            # SBX-flavoured blend plus a polynomial-ish mutation. Kept
            # deliberately simple: the expensive part is the physics, and
            # a fancier operator would not change which family wins.
            w = self.rng.random(len(lo))
            child = np.where(self.rng.random(len(lo)) < 0.5,
                             w * pa + (1.0 - w) * pb, pa)
            mask = self.rng.random(len(lo)) < 0.25
            child = np.where(mask,
                             child + 0.12 * (hi - lo)
                             * self.rng.normal(size=len(lo)), child)
            ind = self._evaluate(np.clip(child, lo, hi))
            if ind is not None:
                kids.append(ind)
        return kids

    def _report(self, stage: str, gen: int, popn: list) -> None:
        feas = [i for i in popn if i.feasible]
        best = min(feas, key=lambda i: i.f[0]) if feas else None
        row = {"stage": stage, "gen": gen, "generations": self.generations,
               "population": len(popn), "feasible": len(feas),
               "evaluations": self.evaluations,
               "family": self.family.family_id,
               "best_deficit": float(best.f[0]) if best else None,
               "best_ua": float(best.rec["ua"]) if best else None,
               "best_mass": float(best.f[2]) if best else None,
               "min_violation": float(min(i.v for i in popn)) if popn
               else None}
        self.history.append(row)
        if self.on_generation is not None:
            self.on_generation(row)

    def run(self) -> dict:
        popn = self._initial()
        if len(popn) < 4:
            raise InfeasibleDesign(
                f"family {self.family.family_id} could not produce four "
                "buildable cores anywhere in its box", where="bounds")
        self._report("sample", 0, popn)
        for _gen in range(self.generations):
            popn = popn + self._vary(popn)
            F = np.array([self._merit(i) for i in popn])
            V = np.array([i.v for i in popn])
            fronts = fast_nondominated_sort(F, V)
            chosen = []
            for fr in fronts:
                if len(chosen) + len(fr) <= self.pop:
                    chosen += list(fr)
                else:
                    d = crowding(F, fr)
                    order = np.argsort(-d)
                    chosen += [fr[k] for k in order[:self.pop - len(chosen)]]
                    break
            popn = [popn[k] for k in chosen]
            self._report("generation", _gen + 1, popn)
        F = np.array([self._merit(i) for i in popn])
        V = np.array([i.v for i in popn])
        front = fast_nondominated_sort(F, V)[0]
        return {"population": popn, "front": [popn[k] for k in front],
                "evaluations": self.evaluations, "history": self.history,
                "merit": "pessimistic" if self.use_pessimistic else "point"}


# =============================================================================
# The design loop: LHS at the expensive fidelity, a surrogate on the
# RESIDUAL, a cheap inner search, acquisition, and a VERIFIED front
# =============================================================================

#: Below this many converged expensive evaluations there is no residual
#: to learn, and the honest move is to say so and keep searching on the
#: exact cheap physics rather than to fit five points and call it a
#: model.
RESIDUAL_MIN_SAMPLES = 24

#: Acquisition mix. A quarter of every batch is sent DELIBERATELY to the
#: feasibility frontier (g ~ 0), which is cheap here because g is exact.
#: The standing criticism of constrained expected improvement is that it
#: "restricts exploration to the feasible region"; this does not.
EXPLORE_FRAC = 0.30
BOUNDARY_FRAC = 0.25


def residual_matrix(recs: list, spec) -> tuple:
    """The training set: only records whose expensive truth EXISTS.

    A design whose L1 refused to converge keeps its L0 answer and still
    counts for the constraints and for the verified front - it is valid
    physics. It does not count here, because feeding it in as a zero
    residual would teach the surrogate that the L1 agrees with the L0
    exactly where the L1 could not be computed.
    """
    X, Y = [], []
    for rec in recs:
        r = ds.residual(rec, spec)
        if r is None:
            continue
        X.append(ds.embedding(rec))
        Y.append(r)
    return (np.array(X, dtype=float) if X else np.zeros((0, 1)),
            np.array(Y, dtype=float) if Y else np.zeros((0, 2)))


def select_acquisition_batch(population: list, batch_size: int,
                             seed: int = SEED,
                             explore_frac: float = EXPLORE_FRAC,
                             boundary_frac: float = BOUNDARY_FRAC) -> list:
    """Which designs to spend the expensive fidelity on next.

    Three pools, then a greedy k-means de-duplication so the batch does
    not spend ten evaluations on ten neighbours:

      * EXPLOIT - the predicted front, best violation first;
      * EXPLORE - where the band is widest among the near-feasible;
      * FRONTIER - where g is nearest zero. This one is cheap because g
        is EXACT: the constraints are algebra on the L0 record, not
        predictions, so aiming at the boundary costs nothing and is where
        the answer almost always lives.
    """
    if len(population) <= batch_size:
        return list(population)
    rng = np.random.default_rng(seed)
    n_exp = max(1, int(batch_size * explore_frac))
    n_bnd = max(1, int(batch_size * boundary_frac))

    merit = np.array([pessimistic(i.f, i.b) for i in population])
    viol = np.array([i.v for i in population])
    front = np.asarray(fast_nondominated_sort(merit, viol)[0], dtype=int)
    exploit = [int(k) for k in front[np.argsort(viol[front])]]

    band = np.array([float(np.sum(np.abs(i.b))) for i in population])
    near = np.where(viol <= np.quantile(viol, 0.5))[0]
    explore = [int(k) for k in near[np.argsort(-band[near])][:4 * n_exp]]

    frontier = [int(k) for k in np.argsort(np.abs(viol))[:4 * n_bnd]]

    pool = list(dict.fromkeys(exploit + explore + frontier))
    if len(pool) <= batch_size:
        return [population[k] for k in pool]

    # Greedy k-means over theta, normalised on the box, as a cheap
    # approximation to a determinantal point process.
    thetas = np.array([population[k].theta for k in pool], dtype=float)
    span = thetas.max(axis=0) - thetas.min(axis=0) + 1e-12
    Z = (thetas - thetas.min(axis=0)) / span
    centres = Z[rng.choice(len(Z), size=batch_size, replace=False)]
    labels = np.zeros(len(Z), dtype=int)
    for _ in range(12):
        d = np.linalg.norm(Z[:, None, :] - centres[None], axis=2)
        labels = d.argmin(axis=1)
        for j in range(batch_size):
            pts = Z[labels == j]
            if len(pts):
                centres[j] = pts.mean(axis=0)
    chosen: list[int] = []
    for j in range(batch_size):
        members = np.where(labels == j)[0]
        if len(members):
            chosen.append(pool[int(members[0])])
    for k in pool:
        if len(chosen) >= batch_size:
            break
        if k not in chosen:
            chosen.append(k)
    return [population[k] for k in chosen[:batch_size]]


def scalar_fitness(ind: Individual) -> tuple:
    """The incumbent rule, and it is DEB's, not a linear penalty.

    Any feasible design beats any infeasible one; among infeasible ones
    the smaller violation wins; among feasible ones the smaller deficit.
    A penalty of the form `deficit + k * violation` lets a design that
    misses a constraint by a hair be reported as "the best" because it
    performs better - while the Pareto front, which does use Deb, says
    something else. Two answers to one question is one answer too many.
    """
    return (0 if ind.feasible else 1,
            ind.v if not ind.feasible else 0.0,
            float(ind.f[0]))


class Designer:
    """The family's design loop, for one geometric family.

    Sampling at the EXPENSIVE fidelity, a surrogate trained on the
    L1-minus-L0 residual, a cheap inner NSGA-II that runs on L0 plus that
    residual, an acquisition batch spent on the expensive fidelity again,
    and a front that only ever contains evaluations that really happened.

    With `fidelity = 0` the surrogate is not built, and that is not the
    flag being ignored: with L0 as the truth the residual is zero by
    construction, so there is nothing to learn and NSGA-II runs on the
    exact physics, which is better than on a model of it.
    """

    def __init__(self, family, spec, fidelity: int = 0, seed: int = SEED,
                 log=None, k: int = K_ENSEMBLE):
        self.family = family
        self.spec = spec
        self.fidelity = int(fidelity)
        self.seed = int(seed)
        self.rng = np.random.default_rng(self.seed)
        self.log = log if log is not None else (lambda *_a, **_k: None)
        self.surrogate = EnsembleSurrogate(k=k, seed=self.seed)
        self.trained = False
        self.records: list = []
        self.individuals: list = []
        self.history: list = []
        self.gate: dict = {}

    # --- sampling ---------------------------------------------------------
    def _lhs(self, n: int) -> np.ndarray:
        lo, hi = self.family.bounds[:, 0], self.family.bounds[:, 1]
        d = len(lo)
        cut = (np.arange(n)[:, None] + self.rng.random((n, d))) / n
        for j in range(d):
            self.rng.shuffle(cut[:, j])
        return lo + cut * (hi - lo)

    def _evaluate(self, theta) -> Individual | None:
        try:
            rec = ds.evaluate(self.family, theta, self.spec,
                              fidelity=self.fidelity)
        except (InfeasibleDesign, ContractError, ValueError):
            return None
        f = ds.objectives(rec, self.spec)
        b = ds.objective_bands(rec, self.spec)
        g = ds.constraints(self.family, rec, self.spec)
        ind = Individual(theta=rec["theta"], rec=rec, f=f, b=b, g=g,
                         v=ds.violation(g), family=self.family.family_id,
                         mode=getattr(self.family, "mode_hot", "dry"))
        self.records.append(rec)
        self.individuals.append(ind)
        return ind

    def _spend(self, thetas) -> list:
        out = []
        for t in thetas:
            ind = self._evaluate(t)
            if ind is not None:
                out.append(ind)
        return out

    # --- the surrogate ----------------------------------------------------
    def train(self) -> bool:
        if self.fidelity < 1:
            self.log("surrogate", "not built: with L0 as the truth the "
                     "residual is zero by construction, so the search "
                     "runs on the exact physics instead of on a model "
                     "of it")
            return True
        X, Y = residual_matrix(self.records, self.spec)
        n_l1 = len(X)
        n_all = len(self.records)
        if n_l1 < RESIDUAL_MIN_SAMPLES:
            self.log("surrogate", f"only {n_l1}/{n_all} evaluations "
                     f"reached L1: too few to learn a residual, the "
                     f"search stays on the exact L0 this round")
            self.trained = False
            return False
        try:
            metrics = self.surrogate.fit(X, Y, rng=self.rng)
        except ContractError as exc:
            self.log("surrogate", f"refused to train: {exc}")
            self.trained = False
            return False
        self.trained = True
        cover = metrics["coverage_conformal"]
        self.gate = {
            "n": n_l1, "n_all": n_all, "r2": metrics["r2"],
            "coverage": cover, "q_conformal": metrics["q_conformal"],
            "reliability_gap": metrics["reliability_gap_calibrated"],
            "passed": bool(cover >= 1.0 - ALPHA - 0.05),
        }
        self.log("surrogate",
                 f"trained on {n_l1}/{n_all} L1 samples "
                 f"({100 * n_l1 / max(n_all, 1):.0f} % reached L1): "
                 f"R2 {np.round(metrics['r2'], 3).tolist()}, conformal "
                 f"coverage {100 * cover:.1f} % at {100 * (1 - ALPHA):.0f} "
                 f"% nominal, reliability gap "
                 f"{metrics['reliability_gap_calibrated']:.3f}")
        if not self.gate["passed"]:
            self.log("surrogate", "QUALITY GATE FAILED: one more sampling "
                     "round before the search trusts it")
        return self.gate["passed"]

    # --- the loop ---------------------------------------------------------
    def run(self, n_init: int = 60, rounds: int = 3, batch_size: int = 12,
            pop: int = 40, generations: int = 20,
            on_generation=None) -> dict:
        import time as _time
        t0 = _time.perf_counter()
        label = "L1" if self.fidelity >= 1 else "L0"
        self.log("sample", f"initial Latin hypercube: {n_init} physical "
                 f"evaluations at {label}")
        first = self._spend(self._lhs(n_init))
        n_feas = sum(1 for i in first if i.feasible)
        self.log("sample", f"{len(first)}/{n_init} buildable, "
                 f"{n_feas} feasible")
        if self.fidelity >= 1:
            n_l1 = sum(1 for r in self.records
                       if r.get("fidelity_used") == "L1")
            self.log("sample", f"L1 converged on {n_l1}/{len(self.records)} "
                     f"({100 * n_l1 / max(len(self.records), 1):.0f} %); "
                     "the rest kept their L0 value, labelled")
        gate = self.train()

        for rd in range(rounds):
            self.log("round", f"{rd + 1}/{rounds}")
            if not gate and self.fidelity >= 1:
                self.log("round", "the surrogate is not trusted yet: "
                         f"{2 * batch_size} more samples instead of a "
                         "search on a model that has not earned it")
                self._spend(self._lhs(2 * batch_size))
                gate = self.train()
                continue
            ga = NSGA2(self.family, self.spec, pop=pop,
                       generations=generations, seed=self.seed + rd,
                       use_pessimistic=True, on_generation=on_generation,
                       surrogate=self.surrogate if self.trained else None,
                       fidelity=self.fidelity)
            res = ga.run()
            self.log("search", f"{res['evaluations']} cheap evaluations, "
                     f"{len(res['front'])} on the predicted front"
                     + (" (L0 + learned residual)" if self.trained
                        else " (exact L0)"))
            if self.fidelity < 1:
                # Nothing more expensive to spend: at L0 the cheap
                # physics IS the truth, so every point the search
                # touched is already a real evaluation and goes straight
                # onto the verified set. The rounds are still spent -
                # each one is a fresh multi-start with its own seed -
                # because the budget the user asked for is the budget,
                # and skipping it because there is no surrogate to train
                # would quietly hand back a shorter search.
                self.individuals.extend(res["population"])
                self.records.extend(i.rec for i in res["population"])
                self.history.append({"round": rd + 1,
                                     "evaluations": res["evaluations"],
                                     "verified": len(self.individuals)})
                continue
            batch = select_acquisition_batch(res["population"], batch_size,
                                             seed=self.seed + 100 * rd)
            self.log("acquire", f"{len(batch)} designs to the expensive "
                     "fidelity: predicted front, widest band, and the "
                     "feasibility frontier")
            spent = self._spend([i.theta for i in batch])
            best = min(spent, key=scalar_fitness) if spent else None
            self.history.append({
                "round": rd + 1, "evaluations": res["evaluations"],
                "verified": len(self.individuals),
                "surrogate": dict(self.gate),
                "best_deficit": float(best.f[0]) if best else None,
                "best_feasible": bool(best.feasible) if best else False})
            if best is not None:
                self.log("round", f"best of the round: deficit "
                         f"{best.f[0]:+.4f}, "
                         + ("feasible" if best.feasible
                            else f"violation {best.v:.4g}"))
            gate = self.train()

        verified = self.verified_front()
        self.log("done", f"{len(self.individuals)} physical evaluations in "
                 f"{_time.perf_counter() - t0:.1f} s, "
                 f"{len(verified)} on the VERIFIED front")
        return {"population": list(self.individuals),
                "front": verified, "history": self.history,
                "evaluations": len(self.individuals),
                "fidelity": label, "surrogate": dict(self.gate),
                "trained": self.trained,
                "merit": "pessimistic"}

    def verified_front(self) -> list:
        """Only evaluations that really happened. A predicted point has
        never been built and never will be: it does not go on the front
        the user is handed."""
        if not self.individuals:
            return []
        real = [i for i in self.individuals
                if not i.rec.get("corrected_by_surrogate")]
        F = np.array([pessimistic(i.f, i.b) for i in real])
        V = np.array([i.v for i in real])
        return [real[k] for k in fast_nondominated_sort(F, V)[0]]


def design(family, spec, fidelity: int = 0, n_init: int = 60,
           rounds: int = 3, batch_size: int = 12, pop: int = 40,
           generations: int = 20, seed: int = SEED, log=None,
           on_generation=None) -> dict:
    """One family, designed. The entry point the product calls."""
    d = Designer(family, spec, fidelity=fidelity, seed=seed, log=log)
    return d.run(n_init=n_init, rounds=rounds, batch_size=batch_size,
                 pop=pop, generations=generations,
                 on_generation=on_generation)


def joint_front(individuals: list, use_pessimistic: bool = True) -> list:
    """One non-dominated sort over the union. The family is a LABEL.

    It travels with each point and colours the front. It does not enter
    the comparison, because the objectives are absolute magnitudes of the
    same frozen sizing problem and therefore already commensurable.
    """
    if not individuals:
        return []
    F = np.array([pessimistic(i.f, i.b) if use_pessimistic else i.f
                  for i in individuals])
    V = np.array([i.v for i in individuals])
    return [individuals[k] for k in fast_nondominated_sort(F, V)[0]]


def front_comparison(individuals: list) -> dict:
    """Does the pessimistic front REORDER the families or only shift it?

    This is report 04's open question [?]-4, and it is the one that
    decides whether pessimistic dominance is the default or a secondary
    panel. The answer is a measurement, so this returns the measurement:
    the family composition of both fronts, how much of the point front
    survives into the pessimistic one, and whether the family holding the
    best scalarised design changes.
    """
    point = joint_front(individuals, use_pessimistic=False)
    pess = joint_front(individuals, use_pessimistic=True)

    def composition(front):
        out: dict = {}
        for i in front:
            out[i.family] = out.get(i.family, 0) + 1
        total = max(len(front), 1)
        return {k: v / total for k, v in out.items()}

    def best_family(front, use_pess):
        if not front:
            return None
        F = np.array([pessimistic(i.f, i.b) if use_pess else i.f
                      for i in front])
        # Scalarise on the normalised sum, purely to name a winner.
        span = F.max(axis=0) - F.min(axis=0) + 1e-30
        score = ((F - F.min(axis=0)) / span).sum(axis=1)
        return front[int(np.argmin(score))].family

    ids_point = {id(i) for i in point}
    ids_pess = {id(i) for i in pess}
    overlap = len(ids_point & ids_pess) / max(len(ids_point | ids_pess), 1)
    return {
        "n_point": len(point), "n_pessimistic": len(pess),
        "composition_point": composition(point),
        "composition_pessimistic": composition(pess),
        "jaccard": overlap,
        "winner_point": best_family(point, False),
        "winner_pessimistic": best_family(pess, True),
        "reordered": best_family(point, False) != best_family(pess, True),
    }


def value_of_reducing_uncertainty(individuals: list) -> dict:
    """The distance between the optimistic and pessimistic fronts.

    Report 04 is explicit that this is a PRODUCT, not a diagnostic: it
    says how much merit is currently being surrendered to not knowing,
    and therefore which correlation deserves the next validation
    campaign. It is reported per objective and attributed per closure.
    """
    if not individuals:
        return {}
    pess = joint_front(individuals, use_pessimistic=True)
    F_p = np.array([pessimistic(i.f, i.b) for i in pess])
    F_o = np.array([optimistic(i.f, i.b) for i in pess])
    gap = F_p - F_o
    scale = np.maximum(np.abs(F_p).mean(axis=0), 1e-30)
    attribution: dict = {}
    for i in pess:
        for k, v in i.rec["bands"]["attribution"].items():
            attribution[k] = attribution.get(k, 0.0) + v
    tot = sum(attribution.values()) or 1.0
    return {
        "objectives": list(ds.OBJECTIVE_NAMES),
        "absolute_gap": [float(x) for x in gap.mean(axis=0)],
        "relative_gap": [float(x) for x in (gap.mean(axis=0) / scale)],
        "band_attribution": {k: v / tot for k, v in attribution.items()},
    }


# =============================================================================
# self-test
# =============================================================================


def _synthetic_cells(rng, n_per_cell=300):
    """Two cells whose bands differ by the factor report 04 warns about.

    Cell A is a single-phase correlation at 7.6 % and cell B a two-phase
    one at 34.9 %, which are the two real numbers from the frozen table.
    The truth is a smooth function of four features so that the surrogate
    has something to learn and the residual is not pure noise.
    """
    out = {}
    for cell, band in ((("famA", "dry"), 0.0755),
                       (("famB", "boiling"), 0.349)):
        X = rng.uniform(-1.0, 1.0, (n_per_cell, 4))
        truth = (np.sin(1.7 * X[:, 0]) + 0.5 * X[:, 1] ** 2
                 - 0.3 * X[:, 2] * X[:, 3])
        y = truth * (1.0 + band * rng.normal(size=n_per_cell))
        out[cell] = {"X": X, "y": y[:, None], "band": band}
    return out


def selftest() -> int:
    checks: list[tuple[str, bool]] = []

    def chk(name, ok):
        checks.append((name, bool(ok)))

    rng = np.random.default_rng(SEED)

    def _fit_cells(cells, use_band: bool):
        """Fit one surrogate per cell and score it, with or without the
        declared band folded into sigma."""
        out = {}
        for cell, blob in cells.items():
            sur = EnsembleSurrogate(seed=SEED)
            met = sur.fit(blob["X"], blob["y"],
                          rng=np.random.default_rng(SEED))
            mu, sd = sur.predict(blob["X"])
            res = blob["y"] - mu
            sig = (combined_sigma(sd, mu, blob["band"]) if use_band else sd)
            out[cell] = {"residuals": res, "sigmas": sig, "r2": met["r2"]}
        return out

    # O1 - the ported pieces still do what they did.
    s = np.abs(rng.normal(size=4000))
    q = conformal_quantile(s * 1.0, np.ones(4000), alpha=0.10)
    chk(f"O1 the conformal quantile of standard normal scores at "
        f"alpha=0.10 is {q:.3f}, within a whisker of the 1.645 the "
        "normal says it should be", abs(q - 1.645) < 0.06)

    chk("O1b under eight points it returns the +-2 sigma heuristic "
        "instead of a quantile computed from six numbers",
        conformal_quantile([0.1, 0.2, 0.3], [1, 1, 1]) == 2.0)

    xs, ys = isotonic_fit([1, 2, 3, 4], [0.1, 0.5, 0.4, 0.9])
    chk(f"O1c PAVA restores monotonicity ({np.round(ys, 3).tolist()}) "
        "and preserves the mean of the pooled block",
        all(ys[i] <= ys[i + 1] + 1e-12 for i in range(3))
        and abs(ys[1] - 0.45) < 1e-12)

    chk(f"O1d Acklam's probit is accurate: probit(0.975) = "
        f"{probit(0.975):.9f}", abs(probit(0.975) - 1.959963985) < 1e-8)

    # O2 - THE MONDRIAN PARTITION, and the number that justifies it.
    cells = _synthetic_cells(rng)
    per_cell = _fit_cells(cells, use_band=True)
    model_only = _fit_cells(cells, use_band=False)
    mc = MondrianConformal().fit(per_cell)
    mc_model_only = MondrianConformal().fit(model_only)

    # O2a - THE MEASUREMENT that decides what sigma the conformal is
    # scored on. Both fits use the same networks and the same data; only
    # the uncertainty being calibrated changes.
    key = ("famB", "boiling")
    g_band = mc.reports[key].reliability_gap
    g_model = mc_model_only.reports[key].reliability_gap
    chk(f"O2a scoring the conformal on the ENSEMBLE SPREAD alone leaves "
        f"a reliability gap of {g_model:.3f} on a held-out half that "
        f"isotonic recalibration cannot close; folding in the declared "
        f"correlation band brings it to {g_band:.3f}, because the band "
        "is heteroscedastic in the way the residual actually is",
        g_band < 0.5 * g_model and g_band <= MondrianConformal.GAP_MAX)

    chk(f"O2a2 and the quantile stops being a fudge factor: "
        f"{mc_model_only.reports[key].q_conformal:.2f} on model spread "
        f"against {mc.reports[key].q_conformal:.2f} with the band, "
        "which is where a normal would put it",
        abs(mc.reports[key].q_conformal - 1.645) < 0.35
        and mc_model_only.reports[key].q_conformal > 3.0)
    q_a = mc.quantile(("famA", "dry"))
    q_b = mc.quantile(("famB", "boiling"))
    dil = mc.dilution()
    chk(f"O2 the narrow cell gets q = {q_a:.2f} and the wide one "
        f"q = {q_b:.2f}; a single global quantile "
        f"({mc.global_quantile:.2f}) would charge the narrow family "
        f"{dil[str(('famA', 'dry'))]:.2f}x its own band",
        q_b > q_a and dil[str(("famA", "dry"))] > 1.05)

    # O2b - the gate BLOCKS on a thin cell instead of averaging it.
    thin = dict(per_cell)
    thin[("famC", "condensing")] = {
        "residuals": rng.normal(size=11)[:, None],
        "sigmas": np.ones((11, 1)), "r2": [0.99]}
    mc_thin = MondrianConformal().fit(thin)
    g = mc_thin.gate()
    chk(f"O2b both real cells pass the per-cell gate on their own "
        f"(statuses {[mc.reports[c].status for c in per_cell]}), so the "
        "blocking below is caused by the thin cell and nothing else",
        mc.gate()["passed"])

    chk(f"O2c an eleven-point cell blocks the gate BY NAME "
        f"({[str(c) for c in g['blocking_cells']]}) rather than being "
        "averaged into a healthy aggregate",
        not g["passed"] and g["blocking_cells"] == [("famC", "condensing")])

    mc_scope = MondrianConformal(
        out_of_scope=(("famC", "condensing"),)).fit(thin)
    chk("O2d the same thin cell stops blocking once it is DECLARED out "
        "of scope - the escape hatch is a declaration, not a threshold",
        mc_scope.gate()["passed"])

    # O2f - and the corollary, which is not the one the ported code
    # assumes: isotonic recalibration only helps when there is something
    # to correct. Measured out of sample on the same cell, it closes a
    # large gap on the badly-scaled sigma and slightly WIDENS an already
    # honest one, because fitting a monotone map on half the points and
    # testing on the other half costs sampling noise.
    r_band = mc.reports[("famB", "boiling")]
    r_model = mc_model_only.reports[("famB", "boiling")]
    chk(f"O2f isotonic recalibration earns its place only where the "
        f"sigma is wrong: on ensemble spread it closes "
        f"{r_model.reliability_gap_raw:.3f} -> "
        f"{r_model.reliability_gap:.3f}, while on the band sigma it "
        f"moves {r_band.reliability_gap_raw:.3f} -> "
        f"{r_band.reliability_gap:.3f} - noise, not correction",
        r_model.reliability_gap < r_model.reliability_gap_raw
        and r_band.reliability_gap_raw < 0.10
        and r_band.reliability_gap < MondrianConformal.GAP_MAX)

    # O2e - asking for a band in an uncalibrated cell is refused.
    try:
        mc.quantile(("famZ", "wet"))
        refused = False
    except KeyError:
        refused = True
    chk("O2e a design in an uncalibrated cell is refused a band rather "
        "than handed the global one", refused)

    # O3 - coverage actually comes out at the nominal level.
    cov = []
    for cell, blob in per_cell.items():
        qq = mc.quantile(cell)
        c = float(np.mean(np.abs(blob["residuals"])
                          <= qq * np.maximum(blob["sigmas"], 1e-9)))
        cov.append(c)
    chk(f"O3 conformal coverage lands at {cov[0]:.2f} and {cov[1]:.2f} "
        f"against the nominal {1.0-ALPHA:.2f} in both cells",
        all(c >= 1.0 - ALPHA - 0.06 for c in cov))

    # O4 - DEB DOMINANCE, all three of its rules.
    f_ok, f_bad = np.array([1.0, 1.0, 1.0]), np.array([0.1, 0.1, 0.1])
    chk("O4 a feasible point dominates an infeasible one even when the "
        "infeasible one has better objectives",
        dominates(f_ok, 0.0, f_bad, 0.5)
        and not dominates(f_bad, 0.5, f_ok, 0.0))
    chk("O4b between two infeasible points the smaller violation wins, "
        "objectives ignored",
        dominates(f_ok, 0.2, f_bad, 0.9))
    chk("O4c between two feasible points it is ordinary Pareto",
        dominates(f_bad, 0.0, f_ok, 0.0)
        and not dominates(f_ok, 0.0, f_bad, 0.0))

    # O5 - the pessimistic merit is worse on every axis, by construction.
    F = np.array([[0.1, 100.0, 5.0]])
    B = np.array([[0.03, 20.0, 0.0]])
    chk("O5 the pessimistic merit is the unfavourable edge on every "
        "axis, and the inventory axis carries no band because geometry "
        "is not a correlation",
        np.all(pessimistic(F, B) >= F) and pessimistic(F, B)[0, 2] == 5.0)

    # O6 - a real run, end to end on L0, on the physics rather than on
    # a synthetic function.
    fam_r, spec_r = ds.PlateFinOSF(), ds.recuperator_spec()
    res = NSGA2(fam_r, spec_r, pop=32, generations=12, seed=SEED).run()
    chk(f"O6 NSGA-II on the recuperator family closes with "
        f"{len(res['front'])} points on its front out of "
        f"{res['evaluations']} L0 evaluations",
        len(res["front"]) >= 2 and res["evaluations"] > 100)

    feas = [i for i in res["population"] if i.feasible]
    chk(f"O6b {len(feas)} of {len(res['population'])} survivors are "
        "feasible, so the constrained dominance is actually driving the "
        "population and not just decorating it",
        len(feas) >= len(res["population"]) // 2)

    # O6c - and the budget is not free. Giving the two sides of the
    # plate-fin independent surfaces took theta from seven dimensions to
    # nine, and at the smaller budget that used to be enough the search
    # finds the feasible region ONCE in thirty-two rather than
    # thirty-two times. The generality was necessary - the family could
    # not otherwise express its own anchor - and this is its price,
    # measured rather than assumed.
    small = NSGA2(fam_r, spec_r, pop=24, generations=6, seed=SEED).run()
    n_small = sum(1 for i in small["population"] if i.feasible)
    chk(f"O6c at {small['evaluations']} evaluations only {n_small} of "
        f"{len(small['population'])} survivors are feasible against "
        f"{len(feas)} of {len(res['population'])} at "
        f"{res['evaluations']}: nine dimensions cost budget, and the "
        "self-test says so instead of quietly raising it",
        n_small < len(feas))

    ok = sum(1 for _, c in checks if c)
    for name, good in checks:
        print(f"  [{'OK ' if good else 'FAIL'}] {name}")
    print(f"\noptimizer_hx: {ok}/{len(checks)} checks pass")
    return 0 if ok == len(checks) else 1


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(selftest())
