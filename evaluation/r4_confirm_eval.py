"""Round 4 CONFIRMATORY evaluation: every interval method on every LOPO fold of a group (frozen by the locked plan).
Nominal: calibration = fold p's runs of the other profiles, even run_idx; test = profile p, odd run_idx.
Stress (drift, off2x): same calibration; test = fold p's faulted runs of profile p, odd run_idx.
Methods: evaluation/r4_st_eval.methods (the exploratory implementations, unchanged). The proposed method is
'G-ACI-run(AdaZ)'; its envelope ablation is 'G-ACI-run(Group-SCP)'.
Outputs: results/r4c_eval_<g>.csv (validity summary per method and scenario) and results/r4c_units_<g>.csv
(per test record: mean Winkler, coverage and width per method; one row per record, method and scenario) and
results/r4c_points_<g>.parquet (test points of the proposed method, for the pooled H1 criterion)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import round4_p2_adaptive as A
import r4_st_eval as STE
from evaluate import load_frame, winkler
from stress_eval import summarize

ROOT = os.path.join(os.path.dirname(__file__), '..')


def folds(g, scen):
    pre = f'r4c_{g}_'
    ps = sorted(f[len(pre):-4] for f in os.listdir(f'{ROOT}/results')
                if f.startswith(pre) and f.endswith('.pkl') and not f.endswith(('_drift.pkl', '_off2x.pkl')))
    for p in ps:
        nom = load_frame([f'{ROOT}/results/r4c_{g}_{p}.pkl'])
        cal = nom[(nom.profile != p) & (nom.run_idx % 2 == 0)]
        if scen == 'nominal':
            te = nom[(nom.profile == p) & (nom.run_idx % 2 == 1)]
        else:
            st = load_frame([f'{ROOT}/results/r4c_{g}_{p}_{scen}.pkl'])
            te = st[(st.profile == p) & (st.run_idx % 2 == 1)]
        yield p, cal, te


def main(g, scens=('nominal', 'drift', 'off2x')):
    A.KEY = g
    rows, units, points = [], [], []
    for scen in scens:
        if scen != 'nominal' and not any(f.startswith(f'r4c_{g}_') and f.endswith(f'_{scen}.pkl') for f in os.listdir(f'{ROOT}/results')):
            continue
        parts = []
        for p, cal, te in folds(g, scen):
            out, best, te = STE.methods(cal, te)
            y = te.s_true.values
            for n, (l, u) in out.items():
                parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, fold=str(p), temp=te.temp.values,
                                               fam=te.family.values, s=y, cover=(y >= l) & (y <= u),
                                               w=winkler(l, u, y), width=u - l)))
            print(g, scen, p, best, flush=True)
        d = pd.concat(parts)
        pts = d[d.m == 'G-ACI-run(AdaZ)'][['seg', 'fold', 'temp', 'fam', 's', 'cover', 'w', 'width']].copy(); pts['scenario'] = scen
        points.append(pts)
        rows += [dict(group=g, scenario=scen, method=n, **summarize(x)) for n, x in d.groupby('m')]
        u = d.groupby(['m', 'seg', 'fold']).agg(w=('w', 'mean'), cover=('cover', 'mean'), width=('width', 'mean')).reset_index()
        u['group'] = g; u['scenario'] = scen; units.append(u)
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/r4c_eval_{g}.csv', index=False)
    pd.concat(units).to_csv(f'{ROOT}/results/r4c_units_{g}.csv', index=False)
    pd.concat(points).to_parquet(f'{ROOT}/results/r4c_points_{g}.parquet')


if __name__ == '__main__':
    main(sys.argv[1], tuple(sys.argv[2:]) or ('nominal', 'drift', 'off2x'))
