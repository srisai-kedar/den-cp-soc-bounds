"""Tuning sweep for the bias-augmented EKF on INR measured data (Amendment 12, exploratory).
Grid: offset random-walk q_b in {1e-12, 1e-10, 1e-8, 1e-6} A^2/step x measurement noise r in {r_EKF/4, r_EKF, 4 r_EKF}, plus r = 16, 64 r_EKF at q_b = 1e-10;
q_soc as tuned for the EKF. Selection uses the TEST records themselves (an optimistic bound on what tuning can reach).
Reports anchor-run SOC RMSE and coverage of +-1.645 sqrt(P) against the EKF on identical corruptions."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import sim
from ecm import ekf_batch
from baekf import baekf_batch
from baekf_diag import load

key = sys.argv[1] if len(sys.argv) > 1 else 'inr'
items = load(key); n = 8; rows = []
for i, (s, m, kw) in enumerate(items):
    rng = np.random.default_rng(4242 + i)
    Im, Vm, b, g = sim.corrupt(s, rng, n)
    s0 = np.full(n, float(s['soc'][0])); P0 = np.full(n, 1e-6); y = s['soc'][:, None]
    se, Pe = ekf_batch(m, Im, Vm, s['dt'], s0, P0, **kw)[:2]
    rows.append(dict(seg=i, filt='EKF', q_b=np.nan, r_mult=1, mse=float(np.mean((se - y) ** 2)), cov=float(np.mean(np.abs(se - y) <= 1.645 * np.sqrt(Pe)))))
    for qb, rm in [(q, r) for q in [1e-12, 1e-10, 1e-8, 1e-6] for r in [0.25, 1, 4]] + [(1e-10, 16), (1e-10, 64)]:
        if True:
            sb, Pb = baekf_batch(m, Im, Vm, s['dt'], s0, P0, q_soc=kw['q_soc'], r=kw['r'] * rm, q_b=qb)
            rows.append(dict(seg=i, filt='BA-EKF', q_b=qb, r_mult=rm, mse=float(np.mean((sb - y) ** 2)), cov=float(np.mean(np.abs(sb - y) <= 1.645 * np.sqrt(Pb)))))
    print(key, i, flush=True)
R = pd.DataFrame(rows)
S = R.groupby(['filt', 'q_b', 'r_mult'], dropna=False).agg(rmse=('mse', lambda x: 100 * np.sqrt(x.mean())), cov=('cov', lambda x: 100 * x.mean())).reset_index()
S.to_csv(f'results/baekf_sweep_{key}.csv', index=False); print(S.round(2).to_string())
