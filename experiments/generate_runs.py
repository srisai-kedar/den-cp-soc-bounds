"""Cross-cell runs: model/tuning from cell A, runs on every segment of cell B."""
import sys, os, pickle, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
from sim import run_segment
segs = pickle.load(open('data/proc/calce_segments.pkl', 'rb'))
M = pickle.load(open('data/proc/calce_models.pkl', 'rb'))
tune = json.load(open('results/ekf_tuning.json'))
N_SEEDS = 20
for A, B in [('A123-007', 'A123-008'), ('A123-008', 'A123-007')]:
    kw = dict(r=tune[A]['r'], q_soc=tune[A]['q_soc'])
    runs = []
    for i, s in enumerate(x for x in segs if x['cell'] == B):
        m = M[(A, s['temp'])]
        rs = run_segment(s, m, m.fit_rmse, 1000 + i, N_SEEDS, kw)
        for r in rs: r['model_cell'] = A; r['seg'] = f"{B}|{s['temp']}|{s['profile']}"
        runs += rs
        print(A, '->', B, s['temp'], s['profile'], len(rs), flush=True)
    pickle.dump(runs, open(f'results/runs_{A}_to_{B}.pkl', 'wb'))
