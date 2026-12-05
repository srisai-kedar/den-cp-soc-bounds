"""Sensor-corrupted runs on the characterisation cell itself (training data for learned baselines)."""
import sys, os, pickle, json
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
from sim import run_segment
segs = pickle.load(open('data/proc/calce_segments.pkl', 'rb'))
M = pickle.load(open('data/proc/calce_models.pkl', 'rb'))
tune = json.load(open('results/ekf_tuning.json'))
for A in ['A123-007', 'A123-008']:
    kw = dict(r=tune[A]['r'], q_soc=tune[A]['q_soc'])
    runs = []
    for i, s in enumerate(x for x in segs if x['cell'] == A):
        m = M[(A, s['temp'])]
        rs = run_segment(s, m, m.fit_rmse, 5000 + i, 20, kw)
        for r in rs:
            r['model_cell'] = A; r['seg'] = f"{A}|{s['temp']}|{s['profile']}"; r['Qhat'] = m.Q
        runs += rs
    pickle.dump(runs, open(f'results/trainruns_{A}.pkl', 'wb'))
    print(A, len(runs))
