"""Build per-temperature ECMs from a characterisation cell and cache segments."""
import sys, os, pickle, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from data import all_calce, calce_ocv
from ecm import identify, _rc_response

EDGES = np.array([0, .05, .1, .2, .3, .7, .8, .9, .95, 1.0001])

def residual_map(m, segs):
    """RMS voltage residual of the ECM on the characterisation cell, by SOC bin (design-time)."""
    r, s = [], []
    for g in segs:
        v = m.ocv_at(g['soc']) + m.R0 * g['I'] + m.R1 * _rc_response(g['I'], g['dt'], m.tau1) + m.R2 * _rc_response(g['I'], g['dt'], m.tau2)
        r.append(g['V'] - v); s.append(g['soc'])
    r, s = np.concatenate(r), np.concatenate(s)
    b = np.clip(np.digitize(s, EDGES) - 1, 0, len(EDGES) - 2)
    vals = np.array([np.sqrt(np.mean(r[b == i] ** 2)) if (b == i).any() else np.sqrt(np.mean(r ** 2)) for i in range(len(EDGES) - 1)])
    return EDGES, vals

TAGS = {-10: 'N10', 0: '0', 10: '10', 20: '20', 25: '25', 30: '30', 40: '40', 50: '50'}
OUT = os.path.join(os.path.dirname(__file__), '..', 'data', 'proc')

def main():
    segs = all_calce()
    pickle.dump(segs, open(f'{OUT}/calce_segments.pkl', 'wb'))
    models = {}
    for cell in ['007', '008']:
        for T, tag in TAGS.items():
            g, o, vd, vc, Qocv = calce_ocv(cell, tag)
            mine = [s for s in segs if s['cell'] == f'A123-{cell}' and s['temp'] == T]
            Q = float(np.mean([s['Q'] for s in mine]))
            m, rmse = identify(mine, g, vd, Q)
            m.fit_rmse = float(rmse)
            m.sig_edges, m.sig_vals = residual_map(m, mine)
            models[(f'A123-{cell}', T)] = m
            print(cell, T, f'Q={Q:.3f} R0={m.R0*1e3:.1f}mOhm R1={m.R1*1e3:.1f} tau1={m.tau1} R2={m.R2*1e3:.1f} tau2={m.tau2} fitRMSE={rmse*1e3:.1f}mV')
    pickle.dump(models, open(f'{OUT}/calce_models.pkl', 'wb'))

if __name__ == '__main__':
    main()
