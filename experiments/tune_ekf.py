"""Tune EKF noise covariances on the characterisation cell only (its own model)."""
import sys, os, pickle, itertools, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
from sim import run_segment
segs = pickle.load(open('data/proc/calce_segments.pkl', 'rb'))
M = pickle.load(open('data/proc/calce_models.pkl', 'rb'))
res = {}
for cell in ['007', '008']:
    best = None
    for r, q in itertools.product([0.02**2, 0.04**2, 0.08**2, 0.16**2, 0.32**2], [1e-9, 1e-8, 3e-8, 1e-7]):
        errs = []
        for s in segs:
            if s['cell'] != f'A123-{cell}' or s['temp'] not in (0, 25, 50): continue
            m = M[(s['cell'], s['temp'])]
            for run in run_segment(s, m, m.fit_rmse, 7, 4, dict(r=r, q_soc=q)):
                errs.append(run['s_hat'] - run['s_true'])
        rmse = float(np.sqrt(np.mean(np.concatenate(errs) ** 2)))
        print(cell, f'r={np.sqrt(r)*1e3:.0f}mV q={q:g} rmse={rmse*100:.2f}%', flush=True)
        if best is None or rmse < best[0]: best = (rmse, r, q)
    res[f'A123-{cell}'] = dict(rmse=best[0], r=best[1], q_soc=best[2])
print(res)
json.dump(res, open('results/ekf_tuning.json', 'w'), indent=1)
