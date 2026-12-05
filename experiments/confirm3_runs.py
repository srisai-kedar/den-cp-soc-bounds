"""Runs for the guarded-method confirmatory sets (Amendments 8-9). Same machinery as confirm2_runs."""
import sys, os, pickle, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
sys.path.insert(0, os.path.dirname(__file__))
import sim
from confirm2_runs import build, run_segment_s0
from sim import run_segment
import data_confirm3 as D

def main(key):
    segs = pickle.load(open('data/proc/confirm3_segments.pkl', 'rb'))[key]
    if key == 's30':
        segs = [s for s in segs if s['V'][0] >= 4.15]
    qnom = {'inr': 2.0, 's30': 3.0}[key]
    sim.B_MAX = 0.025 * qnom / 1.1
    char = D.inr_characterisation if key == 'inr' else D.s30_characterisation
    models, tunes = {}, {}
    for T in sorted({s['temp'] for s in segs}):
        models[T], tunes[T] = build(char(T), f'{key} {T}')
    pickle.dump(dict(models=models, tune=tunes), open(f'results/confirm3_models_{key}.pkl', 'wb'))
    sim.B_MAX = 0.025 * qnom / 1.1
    runs = []
    for i, s in enumerate(segs):
        m, tu = models[s['temp']], tunes[s['temp']]
        rs = run_segment_s0(s, m, tu) if key == 'inr' else run_segment(s, m, m.fit_rmse, 11000 + i, 20, tu)
        for r in rs: r['model_cell'] = s['cell']; r['seg'] = f"{s['cell']}|{s['temp']}|{s['profile']}"
        runs += rs
        print(key, s['temp'], s['profile'], len(rs), flush=True)
    pickle.dump(runs, open(f'results/confirm3_runs_{key}.pkl', 'wb'))
    print(key, 'runs', len(runs))

if __name__ == '__main__':
    main(sys.argv[1])
