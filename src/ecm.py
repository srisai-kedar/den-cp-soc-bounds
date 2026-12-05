"""2-RC equivalent-circuit model: identification and batched EKF.

V = OCV(soc) + R0*I + v1 + v2,  dv_i/dt = -v_i/tau_i + I/C_i,  I > 0 charging.
"""
import numpy as np
from dataclasses import dataclass, field


@dataclass
class ECM:
    soc_grid: np.ndarray
    ocv: np.ndarray            # OCV on soc_grid (discharge branch)
    R0: float
    R1: float
    tau1: float
    R2: float
    tau2: float
    Q: float                   # capacity used by the estimator [Ah]

    def ocv_at(self, s):
        return np.interp(s, self.soc_grid, self.ocv)

    def docv(self, s, h=0.01):
        # smoothed slope: central difference over +-1 % SOC
        return (self.ocv_at(np.clip(s + h, 0, 1)) - self.ocv_at(np.clip(s - h, 0, 1))) / (
            np.clip(s + h, 0, 1) - np.clip(s - h, 0, 1))


def _rc_response(I, dt, tau):
    """Exact ZOH discretisation, current I[k] held over the interval ending at k."""
    dt = np.broadcast_to(dt, I.shape)
    a = np.exp(-dt / tau)
    x = np.zeros_like(I, dtype=float)
    for k in range(1, len(I)):
        x[k] = a[k] * x[k - 1] + (1 - a[k]) * I[k]
    return x                       # v = R * x


def identify(segs, soc_grid, ocv, Q):
    """Grid search over (tau1, tau2), linear LS for (R0, R1, R2). Fits jointly on segs."""
    best = None
    for tau1 in [5, 10, 20, 40, 80]:
        for tau2 in [150, 300, 600, 1200, 2400]:
            A, y = [], []
            for s in segs:
                I, dt = s['I'], s['dt']
                x1 = _rc_response(I, dt, tau1)
                x2 = _rc_response(I, dt, tau2)
                m = (s['soc'] > 0.05) & (s['soc'] < 0.98)
                A.append(np.c_[I, x1, x2][m])
                y.append((s['V'] - np.interp(s['soc'], soc_grid, ocv))[m])
            A, y = np.vstack(A), np.concatenate(y)
            th, *_ = np.linalg.lstsq(A, y, rcond=None)
            th = np.maximum(th, 1e-5)
            rmse = np.sqrt(np.mean((A @ th - y) ** 2))
            if best is None or rmse < best[0]:
                best = (rmse, tau1, tau2, th)
    rmse, tau1, tau2, th = best
    return ECM(soc_grid, ocv, th[0], th[1], tau1, th[2], tau2, Q), rmse


def ekf_batch(m: ECM, I, V, dt, s0, P0, q_soc=1e-9, q_v=1e-7, r=1e-4,
              return_gain=True):
    """Batched EKF over B independent runs sharing the same model.
    I, V: (N, B) measured current/voltage. s0, P0: (B,) initial SOC mean/variance.
    Returns soc (N,B), P_soc (N,B), gain_soc (N,B) = K_soc*H_soc (closed-loop SOC contraction)."""
    N, B = I.shape
    x = np.zeros((B, 3)); x[:, 0] = s0
    P = np.zeros((B, 3, 3)); P[:, 0, 0] = P0; P[:, 1, 1] = P[:, 2, 2] = 1e-4
    Qn = np.diag([q_soc, q_v, q_v])
    soc = np.empty((N, B)); Ps = np.empty((N, B)); KH = np.empty((N, B)); Ks = np.empty((N, B))
    dt = np.broadcast_to(np.asarray(dt, float), (N,))
    for k in range(N):
        a1, a2 = np.exp(-dt[k] / m.tau1), np.exp(-dt[k] / m.tau2)
        F = np.diag([1.0, a1, a2])
        # predict
        x[:, 0] = x[:, 0] + I[k] * dt[k] / (3600 * m.Q)
        x[:, 1] = a1 * x[:, 1] + m.R1 * (1 - a1) * I[k]
        x[:, 2] = a2 * x[:, 2] + m.R2 * (1 - a2) * I[k]
        P = F @ P @ F.T + Qn
        # update
        s = np.clip(x[:, 0], 0.0, 1.0)
        H = np.stack([m.docv(s), np.ones(B), np.ones(B)], 1)          # (B,3)
        yhat = m.ocv_at(s) + m.R0 * I[k] + x[:, 1] + x[:, 2]
        PHt = np.einsum('bij,bj->bi', P, H)
        S = np.einsum('bi,bi->b', H, PHt) + r
        K = PHt / S[:, None]
        x = x + K * (V[k] - yhat)[:, None]
        P = P - np.einsum('bi,bj->bij', K, PHt)
        x[:, 0] = np.clip(x[:, 0], -0.05, 1.05)
        soc[k] = x[:, 0]; Ps[k] = P[:, 0, 0]; KH[k] = K[:, 0] * H[:, 0]; Ks[k] = K[:, 0]
    return soc, Ps, KH, Ks


def coulomb_batch(I, dt, Q, s0):
    return s0[None, :] + np.cumsum(I, 0) * dt / (3600 * Q)
