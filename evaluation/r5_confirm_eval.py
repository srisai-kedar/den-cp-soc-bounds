"""Round 5 CONFIRMATORY evaluation (frozen by ANALYSIS_PLAN.round5.partB.md). For every LOPO fold p of CALB:
calibration = fold p's nominal runs of the other profiles, even run_idx; test = profile p, odd run_idx (nominal) or
fold p's faulted runs of profile p, odd run_idx (drift, off2x). Methods: r5_redesign_dev.candidates (frozen; P = 'Sel',
PG = 'Sel-G', plus Group-SCP, SCP, DEN-CP v2, DEN-CP-G and the other development candidates, reported only) and the
EKF band (methods.ekf_gauss).
Outputs: results/r5c_eval_calb.csv (summarize() per method and scenario), results/r5c_units_calb.csv (per test record:
mean Winkler, coverage, width per method and scenario), results/r5c_points_calb.pkl (test points of PG, for H1)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from r5_redesign_dev import candidates
from evaluate import load_frame, winkler
from stress_eval import summarize
ROOT = os.path.join(os.path.dirname(__file__), '..')


def folds(scen):
    ps = sorted(f[len('r5c_calb_'):-4] for f in os.listdir(f'{ROOT}/results')
                if f.startswith('r5c_calb_') and f.endswith('.pkl') and f[len('r5c_calb_'):-4] in ('WLTP', 'UDDS', 'US06'))
    for p in ps:
        nom = load_frame([f'{ROOT}/results/r5c_calb_{p}.pkl'])
        cal = nom[(nom.profile != p) & (nom.run_idx % 2 == 0)]
        if scen == 'nominal':
            te = nom[(nom.profile == p) & (nom.run_idx % 2 == 1)]
        else:
            st = load_frame([f'{ROOT}/results/r5c_calb_{p}_{scen}.pkl'])
            te = st[(st.profile == p) & (st.run_idx % 2 == 1)]
        yield p, cal, te


def main():
    rows, units, pts = [], [], []
    for scen in ['nominal', 'drift', 'off2x']:
        if scen != 'nominal' and not os.path.exists(f'{ROOT}/results/r5c_calb_UDDS_{scen}.pkl'):
            continue
        parts = []
        for p, cal, te in folds(scen):
            out, _ = candidates(cal, te)
            out['EKF'] = M.ekf_gauss(cal, te)
            y = te.s_true.values
            for n, (l, u) in out.items():
                parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, fold=p, temp=te.temp.values, fam=te.family.values,
                                               s=y, cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
            print('calb', scen, p, flush=True)
        d = pd.concat(parts)
        rows += [dict(scenario=scen, method=n, **summarize(x)) for n, x in d.groupby('m')]
        u = d.groupby(['m', 'seg']).agg(w=('w', 'mean'), cover=('cover', 'mean'), width=('width', 'mean')).reset_index()
        u['scenario'] = scen; units.append(u)
        x = d[d.m == 'Sel-G'].copy(); x['scenario'] = scen; pts.append(x)
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/r5c_eval_calb.csv', index=False)
    pd.concat(units).to_csv(f'{ROOT}/results/r5c_units_calb.csv', index=False)
    pd.concat(pts).to_pickle(f'{ROOT}/results/r5c_points_calb.pkl')


if __name__ == '__main__':
    main()
