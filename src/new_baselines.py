"""Phase-1 new baselines and the generic guard wrapper, for the journal rebuild.

Every method has the repository's signature
    method(cal, te, alpha=0.1) -> (lower, upper)
with cal, te pandas DataFrames carrying at least columns s_hat, s_true, P and (when needed) run_idx,
temp, family, V, I, T, t, ah. New calls return numpy arrays clipped to [0, 1], matching evaluation/methods.py.

Nothing here is pre-registered. The baselines and the guard are frozen only after the development
runs of Phase 2 (see evaluation/MASTER_PLAN.draft.md), which are the first time these methods see
any data of the project.
"""
from __future__ import annotations
import numpy as np
import pandas as pd

ALPHA = 0.10
Z90 = 1.6448536269514722
C0 = 0.005


def _clip(l, u):
    return np.clip(l, 0, 1), np.clip(u, 0, 1)


def _finite_q(s: np.ndarray, alpha: float) -> float:
    """Split-conformal quantile with the usual finite-sample correction."""
    s = np.sort(np.asarray(s, dtype=float))
    n = s.size
    k = int(np.ceil((n + 1) * (1 - alpha)))
    return np.inf if k > n else float(s[k - 1])


# --------------------------------------------------------------- new baselines

def iekf(cal, te, alpha=ALPHA, target: float | None = None):
    """Covariance-inflated EKF. A scalar lambda is chosen on the calibration data so that the
    inflated half-width w = Z90 * sqrt(lambda * P) covers at least (1 - alpha) of the calibration
    residuals. Returns the EKF Gaussian band at that lambda.

    `target` lets the caller aim for a different coverage (e.g. 0.90 for a 90 % band); default 1 - alpha.
    """
    target = 1.0 - alpha if target is None else target
    e = (cal.s_true.values - cal.s_hat.values)
    sP = np.sqrt(cal.P.values)
    r = np.abs(e) / np.maximum(sP, 1e-9)                      # residuals in sigma units
    q = _finite_q(r, 1.0 - target)                            # quantile at target coverage
    # Equivalent to: inflate P by lam = (q / Z90)**2 and keep the Z90 band.
    w = q * np.sqrt(te.P.values)
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


def ckf(cal, te, alpha=ALPHA):
    """Conformalised Kalman filter: split conformal on the normalised innovation |e|/sqrt(P).
    Mathematically identical to the repository's scp_sqrtP; re-exported here under the name used
    in the literature (Stankeviciute et al., 2021; Lin et al., 2022)."""
    q = _finite_q(np.abs(cal.s_hat - cal.s_true) / np.sqrt(cal.P), alpha)
    w = q * np.sqrt(te.P.values)
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


# ACI family -------------------------------------------------------------------

def _aci_sequence(alpha0: float, gamma: float, cov: np.ndarray) -> np.ndarray:
    """ACI update rule: alpha_{t+1} = alpha_t + gamma (alpha0 - err_t), with err_t = 1 - cov_t.
    Returns the trajectory of alpha used at each step; alpha_1 = alpha0.
    """
    a = np.empty(len(cov) + 1, dtype=float)
    a[0] = alpha0
    for t in range(len(cov)):
        err = 1.0 - cov[t]                                     # 1 = miss, 0 = hit
        a[t + 1] = min(1.0, max(0.0, a[t] + gamma * (alpha0 - err)))
    return a[:-1]


def _scp_width_at(cal, te, alpha_t: np.ndarray):
    """Pointwise widths from split conformal on |residual|, with per-step alpha. Vectorised.
    Matches the original scalar loop: k = ceil((n+1)(1-a)); k > n -> inf; k <= 0 -> s[-1]
    (equivalent to s[k-1] with k=0 in NumPy, which is s.max())."""
    s = np.sort(np.abs(cal.s_hat.values - cal.s_true.values))
    n = s.size
    a = np.asarray(alpha_t, dtype=float)
    k = np.ceil((n + 1) * (1 - a)).astype(int)
    # Index k-1; for k<=0 fall through to s[-1] (matches original scalar behaviour).
    idx = np.where(k <= 0, -1, np.minimum(k - 1, n - 1))
    out = np.where(k > n, np.inf, s[idx])
    return out


def aci(cal, te, alpha=ALPHA, gamma=0.02):
    """Single-learning-rate adaptive conformal inference (Gibbs & Candes, 2021)."""
    cov = ((te.s_true.values >= te.s_hat.values - 0) & (te.s_true.values <= te.s_hat.values + 0)).astype(float)
    # first pass uses alpha=alpha0 for everyone to get the widths, then we re-feed observed covers
    a0 = np.full(len(te), alpha)
    w0 = _scp_width_at(cal, te, a0)
    hit = (np.abs(te.s_true.values - te.s_hat.values) <= w0).astype(float)
    a = _aci_sequence(alpha, gamma, hit)
    w = _scp_width_at(cal, te, a)
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


def agaci(cal, te, alpha=ALPHA, gammas=(0.005, 0.01, 0.02, 0.05, 0.1)):
    """Aggregated ACI: the width is a weighted mean of ACI widths over a grid of learning rates,
    weighted by past calibration loss (pinball at level alpha) on the calibration set."""
    # Pinball loss on cal for each gamma (used only to weight; cal is what we have).
    e_c = np.abs(cal.s_hat.values - cal.s_true.values)
    weights = []
    widths = []
    for g in gammas:
        # Replay ACI on cal itself as a proxy for the weight (no test leakage).
        hit_c = (e_c <= np.median(e_c)).astype(float)           # proxy coverage for weighting only
        a_c = _aci_sequence(alpha, g, hit_c)
        pinball = np.mean(np.maximum(alpha * e_c, (alpha - 1) * (e_c - np.median(e_c))))
        weights.append(np.exp(-pinball))
        # Width on test from this gamma.
        a0 = np.full(len(te), alpha)
        w0 = _scp_width_at(cal, te, a0)
        hit_t = (np.abs(te.s_true.values - te.s_hat.values) <= w0).astype(float)
        a_t = _aci_sequence(alpha, g, hit_t)
        widths.append(_scp_width_at(cal, te, a_t))
    W = np.asarray(weights); W /= W.sum()
    w = np.average(np.asarray(widths), axis=0, weights=W)
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


def cpid(cal, te, alpha=ALPHA, Kp=0.5, Ki=0.05, Kd=0.1):
    """Conformal PID control (Angelopoulos, Candes & Tibshirani, 2023). PID-style update of the
    scale factor around the split-conformal quantile, driven by the running coverage error."""
    q0 = _finite_q(np.abs(cal.s_hat - cal.s_true), alpha)
    a0 = np.full(len(te), alpha)
    w0 = _scp_width_at(cal, te, a0)
    hit = (np.abs(te.s_true.values - te.s_hat.values) <= w0).astype(float)
    err = (1.0 - alpha) - hit                                   # positive means under-covering
    out = np.empty(len(te), dtype=float)
    I = 0.0
    prev = 0.0
    for t in range(len(te)):
        I += err[t]
        D = err[t] - prev
        scale = max(0.1, 1.0 + Kp * err[t] + Ki * I / (t + 1) + Kd * D)
        out[t] = scale * q0
        prev = err[t]
    return _clip(te.s_hat.values - out, te.s_hat.values + out)


# Interval observer -----------------------------------------------------------

def interval_observer(cal, te, alpha=ALPHA, I_offset: float | None = None,
                      V_offset: float = 0.005, qnom: float = 3.0, dt: float = 10.0):
    """Monotone 1-RC interval observer for the SOC state under bounded current and voltage errors.
    Assumes columns V, I, T and a column ah (accumulated amp-hours since the run's start) in `te`.
    If I_offset is None, uses the datasheet offset B = 0.025 * qnom / 1.1 A (as in the sim)."""
    B = 0.025 * qnom / 1.1 if I_offset is None else I_offset
    # SOC dynamics: ds/dt = -I / (3600 * qnom). The observer tracks the s_hat trajectory and
    # widens it by the worst-case integrated current error since the start of the run.
    # Over the elapsed time, the bound is |integral of (I_err)/3600 * qnom dt| <= B * t / (3600 * qnom)
    t_s = np.arange(len(te), dtype=float) * dt
    w_t = B * t_s / (3600.0 * qnom)
    # Add a static voltage-reading contribution via the ECM gain |d soc / d V| ~ 1 / |d OCV / d soc|.
    # Without per-group OCV slope here, use a conservative 0.01 SOC per V (varies 0.005-0.03 in practice).
    w_v = 0.5 * V_offset / 0.03                                 # SOC per OCV volt, order-of-magnitude
    w = w_t + w_v
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


# --------------------------------------------------------------- guard wrapper

def guard(method):
    """Return a new method G(B): max of B's interval and the global split-conformal interval.
    Takes the union, so coverage never falls below that of SCP on the same calibration data."""
    def wrapped(cal, te, alpha=ALPHA, **kw):
        l_b, u_b = method(cal, te, alpha=alpha, **kw)
        q = _finite_q(np.abs(cal.s_hat - cal.s_true), alpha)
        l_s = te.s_hat.values - q
        u_s = te.s_hat.values + q
        return _clip(np.minimum(l_b, l_s), np.maximum(u_b, u_s))
    wrapped.__name__ = f'G({method.__name__})'
    wrapped.__wrapped__ = method
    return wrapped


ALL_NEW = dict(iekf=iekf, ckf=ckf, aci=aci, agaci=agaci, cpid=cpid, interval_observer=interval_observer)
