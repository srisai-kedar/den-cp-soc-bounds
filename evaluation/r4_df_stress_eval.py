"""Round 4 (EXPLORATORY): fault-form stress test on the drive-identified pipeline.
Calibration: nominal drive-fit runs of fold p (other profiles, even run_idx). Test: faulted runs of profile p
(odd run_idx) generated with fold p's model. A123 and A123 26650 keep their original runs and stress runs
(their models are unchanged in the drive-fit pipeline). Same methods as r4_st_eval.methods."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import round4_p2_adaptive as A
import r4_st_eval as STE
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize

ROOT = os.path.join(os.path.dirname(__file__), '..')
FOLDS = {'um': ['DST', 'FUDS', 'UDDS', 'WLTS', 'US06'], 'hg2': ['UDDS', 'HWFET', 'LA92', 'US06'],
         'inr': ['DST', 'FUDS', 'US06', 'BJDST'], 's30': ['UDDS', 'HWFET', 'LA92', 'US06']}


def bprof(key, d):
    return d.profile.str.split('_').str[0] if key == 'inr' else d.profile


def folds(key, scen):
    if key in ('a123', 'a26'):
        nom = load_frame([f'{ROOT}/{p}' for p in RUNS[key]])
        st = load_frame([f'{ROOT}/results/stress_runs_{scen}_{key}.pkl'])
        yield from lopo(key, pd.concat([nom[nom.run_idx % 2 == 0], st[st.run_idx % 2 == 1]], ignore_index=True))
        return
    if key == 'st':
        nom = load_frame([f'{ROOT}/results/r4_st_drivefit_runs.pkl'])
        st = load_frame([f'{ROOT}/results/r4_st_drivefit_runs_{scen}.pkl'])
        for p in sorted(nom.profile.unique()):
            d = nom[nom.model_cell == f'fold={p}']
            yield p, d[(d.profile != p) & (d.run_idx % 2 == 0)], st[(st.profile == p) & (st.run_idx % 2 == 1)]
        return
    ps = FOLDS.get(key)
    if ps is None:
        pre, suf = f'r4_df_{key}_', f'_{scen}.pkl'
        ps = sorted(f[len(pre):-len(suf)] for f in os.listdir(f'{ROOT}/results') if f.startswith(pre) and f.endswith(suf))
    for p in ps:
        nom = load_frame([f'{ROOT}/results/r4_df_{key}_{p}.pkl'])
        st = load_frame([f'{ROOT}/results/r4_df_{key}_{p}_{scen}.pkl'])
        yield p, nom[(bprof(key, nom) != p) & (nom.run_idx % 2 == 0)], st[(bprof(key, st) == p) & (st.run_idx % 2 == 1)]


def main(keys):
    for key in keys:
        A.KEY = key
        rows, units = [], []
        for scen in ['drift', 'off2x']:
            parts = []
            for p, cal, te in folds(key, scen):
                out, best, te = STE.methods(cal, te)
                y = te.s_true.values
                for n, (l, u) in out.items():
                    parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, fold=str(p), temp=te.temp.values,
                                                   fam=te.family.values, s=y, cover=(y >= l) & (y <= u),
                                                   w=winkler(l, u, y), width=u - l)))
                print(key, scen, p, best, flush=True)
            d = pd.concat(parts)
            rows += [dict(set=key, scenario=scen, method=n, **summarize(x)) for n, x in d.groupby('m')]
            u = d.groupby(['m', 'seg', 'fold']).w.mean().reset_index(); u['set'] = key; u['scenario'] = scen
            units.append(u)
        pd.DataFrame(rows).to_csv(f'{ROOT}/results/r4_dfs_eval_{key}.csv', index=False)
        pd.concat(units).to_csv(f'{ROOT}/results/r4_dfs_eval_units_{key}.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1:])
