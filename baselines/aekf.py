"""Sage-Husa adaptive EKF baseline (late-added, Amendment 8), interval = s_hat +- 1.645 sqrt(P_soc).

Same 2-RC model and initial noise settings as the tuned EKF; R and the diagonal of Q are re-estimated online with
a fading-memory Sage-Husa estimator (forgetting factor b = 0.98):
    d_k = (1 - b) / (1 - b^(k+1))
    R_k = (1 - d_k) R_{k-1} + d_k (eps_k^2 - H P^- H^T)          (clipped to >= r_min)
    Q_k = (1 - d_k) Q_{k-1} + d_k diag(K eps^2 K^T + P^+ - F P_{k-1}^+ F^T)   (clipped to >= q_min)
The runs replay exactly the sensor corruptions of src/sim.py (same RNG seeds and draw order), so results are paired
with the frozen EKF runs.
"""
import sys, os, pickle
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import sim

B_FORGET = 0.98


def aekf_batch(m, I, V, dt, s0, P0, q_soc=1e-9, q_v=1e-7, r=1e-4):
    N, B = I.shape
    x = np.zeros((B, 3)); x[:, 0] = s0
    P = np.zeros((B, 3, 3)); P[:, 0, 0] = P0; P[:, 1, 1] = P[:, 2, 2] = 1e-4
    Qd = np.tile(np.array([q_soc, q_v, q_v]), (B, 1)); R = np.full(B, r)
    qmin = np.array([q_soc, q_v, q_v]) * 1e-2; rmin = r * 1e-2
    soc = np.empty((N, B)); Ps = np.empty((N, B))
    dt = np.broadcast_to(np.asarray(dt, float), (N,))
    for k in range(N):
        a1, a2 = np.exp(-dt[k] / m.tau1), np.exp(-dt[k] / m.tau2)
        F = np.diag([1.0, a1, a2])
        Pprev = P.copy()
        x[:, 0] = x[:, 0] + I[k] * dt[k] / (3600 * m.Q)
        x[:, 1] = a1 * x[:, 1] + m.R1 * (1 - a1) * I[k]
        x[:, 2] = a2 * x[:, 2] + m.R2 * (1 - a2) * I[k]
        P = F @ P @ F.T + np.einsum('bi,ij->bij', Qd, np.eye(3))
        s = np.clip(x[:, 0], 0.0, 1.0)
        H = np.stack([m.docv(s), np.ones(B), np.ones(B)], 1)
        yhat = m.ocv_at(s) + m.R0 * I[k] + x[:, 1] + x[:, 2]
        eps = V[k] - yhat
        PHt = np.einsum('bij,bj->bi', P, H)
        HPH = np.einsum('bi,bi->b', H, PHt)
        d = (1 - B_FORGET) / (1 - B_FORGET ** (k + 1))
        R = np.maximum((1 - d) * R + d * (eps ** 2 - HPH), rmin)
        S = HPH + R
        K = PHt / S[:, None]
        x = x + K * eps[:, None]
        P = P - np.einsum('bi,bj->bij', K, PHt)
        FPF = np.einsum('ij,bjk,lk->bil', F, Pprev, F)
        qn = (K ** 2) * (eps ** 2)[:, None] + np.einsum('bii->bi', P) - np.einsum('bii->bi', FPF)
        Qd = np.maximum((1 - d) * Qd + d * qn, qmin)
        x[:, 0] = np.clip(x[:, 0], -0.05, 1.05)
        soc[k] = x[:, 0]; Ps[k] = np.maximum(P[:, 0, 0], 1e-12)
    return soc, Ps


def _pack(seg, i0, soc, P, mode, tag):
    sl = slice(None, None, sim.SUB)
    return [dict(seg=f"{seg['cell']}|{seg['temp']}|{seg['profile']}", run=f'{tag}-{j}', mode=mode,
                 s_true=seg['soc'][i0:][sl], a_hat=soc[sl, j], a_P=P[sl, j]) for j in range(soc.shape[1])]


def run_segment_aekf(seg, model, seed, n_seeds, ekf_kw, anchor_s0=None, anchor_seed=None):
    """Mirror of sim.run_segment (and of confirm2_runs.run_segment_s0 when anchor_s0 is given)."""
    rng = np.random.default_rng(seed if anchor_seed is None else anchor_seed)
    out, dt = [], seg['dt']
    Im, Vm, b, g = sim.corrupt(seg, rng, n_seeds)
    s0 = np.full(n_seeds, 1.0 if anchor_s0 is None else anchor_s0)
    soc, P = aekf_batch(model, Im, Vm, dt, s0, np.full(n_seeds, 1e-6), **ekf_kw)
    out += _pack(seg, 0, soc, P, 'anchor', seed if anchor_seed is None else anchor_seed)
    per = max(1, n_seeds // len(sim.WAKE_FRACS))
    for j, f in enumerate(sim.WAKE_FRACS):
        i0 = int(f * len(dt))
        Im, Vm, b, g = sim.corrupt(seg, rng, per); Im, Vm = Im[i0:], Vm[i0:]
        s0 = seg['soc'][i0] + rng.uniform(-sim.D0, sim.D0, per)
        soc, P = aekf_batch(model, Im, Vm, dt[i0:], s0, np.full(per, sim.D0 ** 2 / 3), **ekf_kw)
        tag = (seed * 100 + j) if anchor_seed is None else (777700 + j)
        out += _pack(seg, i0, soc, P, f'wake{f}', tag)
    return out
