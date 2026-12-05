"""Envelope components for the spec-adaptive variant (development, Amendment 10).

z = z_B + (G_MAX + eps) * z_I + z_m, where every part obeys the same closed-loop recursion as src/sim.py::envelope:
    x_{k+1} = c_k x_k + u_k,   c_k = clip(1 - K_k H_k, 0, 1)
    z_B: u = dt * B_MAX / (3600 Q)        z_I: u = dt * |i_m| / (3600 Q)        z_m: u = |K_k| sigma_m(s_hat_k)
plus the start term (z0 at wake-up), carried in z_B. With eps = EPS_Q this reproduces the frozen z exactly (checked).
Runs replay src/sim.py draws (same seeds, same order) through the frozen EKF (src/ecm.py); nothing frozen is modified.
"""
import numpy as np
import sim
from ecm import ekf_batch


def parts(KH, Kabs, Im, dt, Q, z0, sig_map):
    N, B = Im.shape
    c = np.clip(1 - KH, 0, 1)
    uB = np.broadcast_to(dt[:, None] * sim.B_MAX / (3600 * Q), (N, B))
    uI = dt[:, None] * np.abs(Im) / (3600 * Q)
    um = Kabs * sig_map
    zB = np.empty((N, B)); zI = np.empty((N, B)); zm = np.empty((N, B))
    xb = np.array(z0, float) * np.ones(B); xi = np.zeros(B); xm = np.zeros(B)
    for k in range(N):
        xb = c[k] * xb + uB[k]; xi = c[k] * xi + uI[k]; xm = c[k] * xm + um[k]
        zB[k], zI[k], zm[k] = xb, xi, xm
    return zB, zI, zm


def _pack(seg, i0, zB, zI, zm, mode, tag):
    sl = slice(None, None, sim.SUB)
    return [dict(seg=f"{seg['cell']}|{seg['temp']}|{seg['profile']}", run=f'{tag}-{j}', mode=mode,
                 zB=zB[sl, j], zI=zI[sl, j], zm=zm[sl, j]) for j in range(zB.shape[1])]


def run_segment_parts(seg, model, seed, n, ekf_kw, anchor_s0=None, anchor_seed=None):
    rng = np.random.default_rng(seed if anchor_seed is None else anchor_seed)
    out, dt = [], seg['dt']
    Im, Vm, b, g = sim.corrupt(seg, rng, n)
    s0 = np.full(n, 1.0 if anchor_s0 is None else anchor_s0)
    soc, P, KH, Ks = ekf_batch(model, Im, Vm, dt, s0, np.full(n, 1e-6), **ekf_kw)
    out += _pack(seg, 0, *parts(KH, np.abs(Ks), Im, dt, model.Q, np.zeros(n), sim.sigmap(model, soc)), 'anchor',
                 seed if anchor_seed is None else anchor_seed)
    per = max(1, n // len(sim.WAKE_FRACS))
    for j, f in enumerate(sim.WAKE_FRACS):
        i0 = int(f * len(dt))
        Im, Vm, b, g = sim.corrupt(seg, rng, per); Im, Vm = Im[i0:], Vm[i0:]
        s0 = seg['soc'][i0] + rng.uniform(-sim.D0, sim.D0, per)
        soc, P, KH, Ks = ekf_batch(model, Im, Vm, dt[i0:], s0, np.full(per, sim.D0 ** 2 / 3), **ekf_kw)
        tag = (seed * 100 + j) if anchor_seed is None else (777700 + j)
        out += _pack(seg, i0, *parts(KH, np.abs(Ks), Im, dt[i0:], model.Q, np.full(per, sim.D0), sim.sigmap(model, soc)),
                     f'wake{f}', tag)
    return out
