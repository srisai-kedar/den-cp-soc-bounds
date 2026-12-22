"""Baselines and guard, version 2 (2026-12-22). Replaces a first version that was withdrawn: see
evaluation/MASTER_PLAN.log.md, addendum 5.

Rules every method here obeys:
  * no method uses the true SOC of a drive while that drive is running. The online methods (ACI, AgACI, PID)
    get one number per finished drive (its miss rate, or its residuals), then update for the next drive;
  * alpha <= 0 gives an unbounded interval (capped at the whole SOC range), alpha >= 1 gives zero width;
  * functions return HALF-WIDTHS around s_hat; `band` clips to [0, 1].
Drives are processed in (seg, run_idx, mode) order. Online state restarts in every fold.
"""
import numpy as np

ALPHA, Z90 = 0.10, 1.6448536269514722
GAMMAS = (0.005, 0.01, 0.02, 0.05, 0.1, 0.2)


def band(te, h):
    s = te.s_hat.values
    return np.clip(s - h, 0, 1), np.clip(s + h, 0, 1)


def q_at(sorted_scores, alpha):
    """Split-conformal quantile of sorted scores at miscoverage alpha, with both ends handled."""
    n = len(sorted_scores)
    k = int(np.ceil((n + 1) * (1 - alpha)))
    if k > n:
        return np.inf
    return 0.0 if k <= 0 else float(sorted_scores[k - 1])


def _res(d):
    return np.abs(d.s_hat.values - d.s_true.values)


def drives(te):
    """Row indices of each test drive, in processing order."""
    g = te.groupby(['seg', 'run_idx', 'mode'], observed=True, sort=True).indices
    return [g[k] for k in sorted(g)]


# ---------------------------------------------------------------- static
def h_scp(cal, te, alpha=ALPHA):
    return np.full(len(te), min(q_at(np.sort(_res(cal)), alpha), 1.0))


def h_iekf(cal, te, alpha=ALPHA):
    """Covariance inflation: one factor makes the mean normalised squared error 1 on calibration data; Gaussian band."""
    lam = np.mean(_res(cal) ** 2 / cal.P.values)
    return Z90 * np.sqrt(lam * te.P.values)


def h_ckf(cal, te, alpha=ALPHA):
    """Conformalised Kalman filter: split conformal on |e| / sqrt(P)."""
    return q_at(np.sort(_res(cal) / np.sqrt(cal.P.values)), alpha) * np.sqrt(te.P.values)


# ---------------------------------------------------------------- online, feedback once per finished drive
def h_aci(cal, te, alpha=ALPHA, gamma=0.1):
    """Adaptive conformal inference (Gibbs and Candes 2021), drive-level feedback, closed loop."""
    s, e, h, a = np.sort(_res(cal)), _res(te), np.empty(len(te)), alpha
    for ix in drives(te):
        w = min(q_at(s, a), 1.0)
        h[ix] = w
        a += gamma * (alpha - np.mean(e[ix] > w))
    return h


def h_agaci(cal, te, alpha=ALPHA, gammas=GAMMAS):
    """ACI experts over a grid of learning rates, combined by exponential weights on past pinball loss
    (after Zaffran et al. 2022; exponential weights instead of their BOA rule)."""
    s, e, h = np.sort(_res(cal)), _res(te), np.empty(len(te))
    a, L, g = np.full(len(gammas), alpha), np.zeros(len(gammas)), np.array(gammas)
    scale = max(np.mean(np.maximum((1 - alpha) * (s - q_at(s, alpha)), alpha * (q_at(s, alpha) - s))), 1e-9)
    for r, ix in enumerate(drives(te)):
        w = np.array([min(q_at(s, x), 1.0) for x in a])
        p = np.exp(-(L - L.min()) / (scale * np.sqrt(r + 1))); p /= p.sum()
        h[ix] = p @ w
        for j in range(len(g)):
            d = e[ix] - w[j]
            L[j] += np.mean(np.maximum((1 - alpha) * d, -alpha * d))
            a[j] += g[j] * (alpha - np.mean(d > 0))
    return h


def h_pid(cal, te, alpha=ALPHA, lr=0.1, ki=0.1):
    """Conformal PI control (after Angelopoulos et al. 2023): quantile tracking plus an integral term, drive-level."""
    s, e, h = np.sort(_res(cal)), _res(te), np.empty(len(te))
    q0 = min(q_at(s, alpha), 1.0); q, I = q0, 0.0
    for ix in drives(te):
        w = float(np.clip(q + ki * q0 * I, 0, 1))
        h[ix] = w
        err = np.mean(e[ix] > w) - alpha
        q += lr * q0 * err / alpha; I += err
    return h


def h_env(cal, te, alpha=ALPHA):
    """The error-propagation envelope used directly as a bound (interval-observer style; no calibration)."""
    return np.minimum(te.z.values, 1.0)


# ---------------------------------------------------------------- guard and its equal-width control
def guard_h(h, cal, alpha=ALPHA):
    """Union with the split-conformal interval. For symmetric bands this is max(h, q_SCP), so coverage can only
    rise and width can only grow: that is arithmetic, not a finding."""
    return np.maximum(h, min(q_at(np.sort(_res(cal)), alpha), 1.0))


def widen_h(h, target_mean):
    """Equal-width control for the guard: scale h by one constant so that its mean (capped at 1) is target_mean."""
    lo, hi = 0.0, 1.0
    while np.minimum(h * hi, 1).mean() < target_mean and hi < 1e6:
        hi *= 2
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if np.minimum(h * m, 1).mean() < target_mean else (lo, m)
    return np.minimum(h * hi, 1.0)
