"""Generate estimator runs on real cycler data with BMS-grade sensor corruption.

Sensor model (per run, drawn once):  I_meas = (1+eps_g) I + b + n_I,  V_meas = V + n_V
    b ~ U(-B_MAX, B_MAX), eps_g ~ U(-G_MAX, G_MAX), n_I ~ N(0, 5 mA), n_V ~ N(0, 2 mV).
Start modes:
    anchor: start right after CC-CV full charge, SOC0 = 1 (exact), z0 = 0
    wake:   start at a fraction f of the segment with stored SOC0 = s_true + U(-D0, D0), z0 = D0

The drift envelope z (Section III of the paper) is the L1 propagation of the SOC
error recursion of the EKF:
    e_{k+1} = (1 - K_k H_k) e_k + dt (b + eps I)/(3600 Q) - K_k (model + noise error)
=> z_{k+1} = (1 - K_k H_k) z_k + dt (B_MAX + EPS_TOT |I_k|)/(3600 Q) + |K_k| SIGMA_M
Every constant is a design-time quantity (sensor datasheet, capacity-table tolerance,
model fit RMSE on the characterisation cell); nothing is fitted on calibration or test data.
"""
import numpy as np
from ecm import ekf_batch

B_MAX = 0.025      # A, Hall-sensor offset spec (0.5 % of a 5 A full scale)
G_MAX = 0.01       # current gain-error spec
EPS_Q = 0.03       # capacity-table tolerance (cell-to-cell spread)
D0 = 0.05          # stored-SOC tolerance at wake-up
SIG_I, SIG_V = 0.005, 0.002
WAKE_FRACS = (0.2, 0.35, 0.5, 0.65)
SUB = 10           # keep every 10th sample (~10 s) for scoring


def sigmap(model, soc):
    e, v = model.sig_edges, model.sig_vals
    return v[np.clip(np.digitize(np.clip(soc, 0, 1), e) - 1, 0, len(v) - 1)]


def corrupt(seg, rng, B):
    I, V = seg['I'], seg['V']
    b = rng.uniform(-B_MAX, B_MAX, B)
    g = rng.uniform(-G_MAX, G_MAX, B)
    Im = (1 + g)[None] * I[:, None] + b[None] + rng.normal(0, SIG_I, (len(I), B))
    Vm = V[:, None] + rng.normal(0, SIG_V, (len(V), B))
    return Im, Vm, b, g


def envelope(KH, Kabs, Im, dt, Q, z0, sig_m, spec=1.0, contract=True, model_term=True):
    """sig_m: scalar or (N,B) array of the model-error scale along the run."""
    sig_m = np.broadcast_to(np.asarray(sig_m, float), Im.shape)
    N, B = Im.shape
    z = np.empty((N, B)); zk = np.array(z0, float)
    drift = spec * dt[:, None] * (B_MAX + (G_MAX + EPS_Q) * np.abs(Im)) / (3600 * Q)
    for k in range(N):
        c = np.clip(1 - KH[k], 0, 1) if contract else 1.0
        zk = c * zk + drift[k] + (Kabs[k] * sig_m[k] if model_term else 0.0)
        z[k] = zk
    return z


def envelopes(KH, Kabs, Im, dt, Q, z0, sig_m, sig_map=None):
    """Proposed envelope (SOC-dependent model-error map) plus ablation variants."""
    return dict(z=envelope(KH, Kabs, Im, dt, Q, z0, sig_map),
                z_scalar=envelope(KH, Kabs, Im, dt, Q, z0, sig_m),
                z_open=envelope(KH, Kabs, Im, dt, Q, z0, sig_map, contract=False),
                z_nomodel=envelope(KH, Kabs, Im, dt, Q, z0, sig_map, model_term=False),
                z_half=envelope(KH, Kabs, Im, dt, Q, z0, sig_map, spec=0.5),
                z_double=envelope(KH, Kabs, Im, dt, Q, z0, sig_map, spec=2.0))


def run_segment(seg, model, sig_m, seed, n_seeds, ekf_kw=None):
    """Return list of run dicts (anchor + wake) for one segment."""
    ekf_kw = ekf_kw or {}
    rng = np.random.default_rng(seed)
    out = []
    dt = seg['dt']
    # ---- anchor mode: all seeds start at full charge
    Im, Vm, b, g = corrupt(seg, rng, n_seeds)
    s0 = np.ones(n_seeds)
    soc, P, KH, Ks = ekf_batch(model, Im, Vm, dt, s0, np.full(n_seeds, 1e-6), **ekf_kw)
    z = envelopes(KH, np.abs(Ks), Im, dt, model.Q, np.zeros(n_seeds), sig_m, sigmap(model, soc))
    out += _pack(seg, 0, soc, P, z, Im, Vm, b, g, 'anchor', seed)
    # ---- wake mode: n_seeds split across start fractions
    per = max(1, n_seeds // len(WAKE_FRACS))
    for j, f in enumerate(WAKE_FRACS):
        i0 = int(f * len(dt))
        Im, Vm, b, g = corrupt(seg, rng, per)
        Im, Vm = Im[i0:], Vm[i0:]
        s0 = seg['soc'][i0] + rng.uniform(-D0, D0, per)
        soc, P, KH, Ks = ekf_batch(model, Im, Vm, dt[i0:], s0, np.full(per, D0 ** 2 / 3), **ekf_kw)
        z = envelopes(KH, np.abs(Ks), Im, dt[i0:], model.Q, np.full(per, D0), sig_m, sigmap(model, soc))
        out += _pack(seg, i0, soc, P, z, Im, Vm, b, g, f'wake{f}', seed * 100 + j)
    return out


def _pack(seg, i0, soc, P, z, Im, Vm, b, g, mode, tag):
    runs = []
    sl = slice(None, None, SUB)
    t = (seg['t'][i0:] - seg['t'][i0])
    thr = np.cumsum(np.abs(Im) * seg['dt'][i0:, None], 0) / 3600
    for j in range(soc.shape[1]):
        runs.append(dict(cell=seg['cell'], chem=seg['chem'], temp=seg['temp'], profile=seg['profile'],
                         mode=mode, run=f"{tag}-{j}", b=b[j], g=g[j],
                         t=t[sl], s_true=seg['soc'][i0:][sl], s_hat=soc[sl, j], P=P[sl, j], **{k: v[sl, j] for k, v in z.items()},
                         I=Im[sl, j], V=Vm[sl, j], T=seg['T'][i0:][sl], ah=thr[sl, j]))
    return runs
