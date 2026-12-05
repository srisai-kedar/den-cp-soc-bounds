"""Bias-augmented EKF baseline (late-added): states (s, v1, v2, b) with b the current-sensor offset [A].
    s_{k+1} = s_k + (i_m - b_k) dt / (3600 Q),   b random walk (q_b),   v = OCV(s) + R0 (i_m - b) + v1 + v2
Prior on b: zero mean, variance B_MAX^2 / 3 (the datasheet offset spec, i.e. the filter is told the true spec).
Interval: s_hat +- 1.645 sqrt(P_ss). Same tuned (r, q_soc) as the EKF; runs replay the src/sim.py draws.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import sim
import aekf

Q_B = 1e-10      # A^2 per step random walk of the offset


def baekf_batch(m, I, V, dt, s0, P0, q_soc=1e-9, q_v=1e-7, r=1e-4, q_b=None, return_b=False):
    N, B = I.shape
    x = np.zeros((B, 4)); x[:, 0] = s0
    P = np.zeros((B, 4, 4)); P[:, 0, 0] = P0; P[:, 1, 1] = P[:, 2, 2] = 1e-4; P[:, 3, 3] = sim.B_MAX ** 2 / 3
    Qn = np.diag([q_soc, q_v, q_v, Q_B if q_b is None else q_b])
    bh = np.empty((N, B)) if return_b else None
    soc = np.empty((N, B)); Ps = np.empty((N, B))
    dt = np.broadcast_to(np.asarray(dt, float), (N,))
    for k in range(N):
        a1, a2 = np.exp(-dt[k] / m.tau1), np.exp(-dt[k] / m.tau2)
        g = dt[k] / (3600 * m.Q)
        F = np.array([[1, 0, 0, -g], [0, a1, 0, -m.R1 * (1 - a1)], [0, 0, a2, -m.R2 * (1 - a2)], [0, 0, 0, 1.0]])
        ic = I[k] - x[:, 3]
        x[:, 0] = x[:, 0] + ic * g
        x[:, 1] = a1 * x[:, 1] + m.R1 * (1 - a1) * ic
        x[:, 2] = a2 * x[:, 2] + m.R2 * (1 - a2) * ic
        P = F @ P @ F.T + Qn
        s = np.clip(x[:, 0], 0.0, 1.0)
        H = np.stack([m.docv(s), np.ones(B), np.ones(B), np.full(B, -m.R0)], 1)
        yhat = m.ocv_at(s) + m.R0 * (I[k] - x[:, 3]) + x[:, 1] + x[:, 2]
        PHt = np.einsum('bij,bj->bi', P, H)
        S = np.einsum('bi,bi->b', H, PHt) + r
        K = PHt / S[:, None]
        x = x + K * (V[k] - yhat)[:, None]
        P = P - np.einsum('bi,bj->bij', K, PHt)
        x[:, 0] = np.clip(x[:, 0], -0.05, 1.05)
        soc[k] = x[:, 0]; Ps[k] = np.maximum(P[:, 0, 0], 1e-12)
        if return_b: bh[k] = x[:, 3]
    return (soc, Ps, bh) if return_b else (soc, Ps)


def run_segment_baekf(*a, **kw):
    orig = aekf.aekf_batch
    aekf.aekf_batch = baekf_batch
    try:
        return aekf.run_segment_aekf(*a, **kw)
    finally:
        aekf.aekf_batch = orig
