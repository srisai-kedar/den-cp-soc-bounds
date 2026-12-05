"""Confirmatory runs (frozen method; protocol of Amendment 4)."""
import sys, os, pickle, json, itertools, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import sim
from sim import run_segment
from ecm import identify
from build_models import residual_map
from data_confirm import um_characterisation, hg2_characterisation, UM_T, HG2_T

GRID_R = [0.02**2, 0.04**2, 0.08**2, 0.16**2, 0.32**2]
GRID_Q = [1e-9, 1e-8, 3e-8, 1e-7]

def build(char_fn, temps, cellname):
    models, tune = {}, {}
    for T in temps:
        c = char_fn(T)
        m, rmse = identify([c['hppc']], c['grid'], c['ocv'], c['Q'])
        m.fit_rmse = float(rmse); m.sig_edges, m.sig_vals = residual_map(m, [c['hppc']])
        best = None
        for r, q in itertools.product(GRID_R, GRID_Q):
            runs = run_segment(c['hppc'], m, m.fit_rmse, 77, 4, dict(r=r, q_soc=q))
            e = np.concatenate([x['s_hat'] - x['s_true'] for x in runs])
            rm = float(np.sqrt(np.mean(e ** 2)))
            if best is None or rm < best[0]: best = (rm, r, q)
        models[T] = m; tune[T] = dict(r=best[1], q_soc=best[2], hppc_rmse=best[0], fit_rmse=rmse)
        print(cellname, T, f'Q={m.Q:.3f} R0={m.R0*1e3:.1f} R1={m.R1*1e3:.1f} tau1={m.tau1} fit={rmse*1e3:.1f}mV',
              f'EKF r={np.sqrt(best[1])*1e3:.0f}mV q={best[2]:g} hppcRMSE={best[0]*100:.2f}%', flush=True)
    return models, tune

def main(only=None):
    segs = pickle.load(open('data/proc/confirm_segments.pkl', 'rb'))
    for key, char_fn, temps, qnom in [('um', um_characterisation, UM_T, 2.5), ('hg2', hg2_characterisation, HG2_T, 3.0)]:
        if only and key != only: continue
        sim.B_MAX = 0.025 * qnom / 1.1
        models, tune = build(char_fn, temps, key)
        pickle.dump(dict(models=models, tune=tune), open(f'results/confirm_models_{key}.pkl', 'wb'))
        runs = []
        for i, s in enumerate(segs[key]):
            if key == 'hg2' and s['V'][0] < 4.15:
                print('skip (not full at start)', s['temp'], s['profile']); continue
            m = models[s['temp']]
            rs = run_segment(s, m, m.fit_rmse, 9000 + i, 20, dict(r=tune[s['temp']]['r'], q_soc=tune[s['temp']]['q_soc']))
            for r in rs: r['model_cell'] = s['cell']; r['seg'] = f"{s['cell']}|{s['temp']}|{s['profile']}"
            runs += rs
        pickle.dump(runs, open(f'results/confirm_runs_{key}.pkl', 'wb'))
        print(key, 'runs', len(runs), flush=True)

if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
