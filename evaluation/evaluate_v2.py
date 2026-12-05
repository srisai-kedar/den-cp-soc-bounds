"""v2 development: candidates + key baselines on the three development cells."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, folds, winkler
ROOT = os.path.join(os.path.dirname(__file__), '..')
CAL = {'um': ['DST', 'FUDS', 'UDDS', 'WLTS', 'US06'], 'hg2': ['UDDS', 'HWFET', 'LA92', 'US06']}
BASE = {'SCP': M.scp, 'Mondrian-SOC': M.mondrian_soc, 'SCP-Mondrian(T,start)': M.scp_temp, 'DEN-CP v1': M.den_cp}

PROFILES = {'a123': ['DST', 'US06', 'FUDS'], 'um': CAL['um'], 'hg2': CAL['hg2']}


def fold_iter(key, df, scheme='single'):
    if scheme == 'lopo':
        # leave-one-profile-out: calibrate on all other profiles (even runs), test on the held-out one (odd runs)
        dirs = [('A123-007', 'A123-008'), ('A123-008', 'A123-007')] if key == 'a123' else [(None, None)]
        for A, B in dirs:
            d = df if A is None else df[(df.model_cell == A) & (df.cell == B)]
            for p in PROFILES[key]:
                cal = d[(d.profile != p) & (d.run_idx % 2 == 0)]
                te = d[(d.profile == p) & (d.run_idx % 2 == 1)]
                yield f'{key}|{A}|lopo={p}', cal, te
        return
    if key == 'a123':
        yield from folds(df)
    else:
        for p in CAL[key]:
            yield f'{key}|cal={p}', df[(df.profile == p) & (df.run_idx % 2 == 0)], df[(df.profile != p) & (df.run_idx % 2 == 1)]

def main(key, scheme='single'):
    paths = {'a123': [f'{ROOT}/results/runs_A123-007_to_A123-008.pkl', f'{ROOT}/results/runs_A123-008_to_A123-007.pkl'],
             'um': [f'{ROOT}/results/confirm_runs_um.pkl'], 'hg2': [f'{ROOT}/results/confirm_runs_hg2.pkl']}[key]
    df = load_frame(paths)
    meths = {**BASE, **M.V2_BASELINES, **M.V2_CANDIDATES}
    if scheme == 'lopo':
        meths = {k: v for k, v in meths.items() if not k.startswith('V2c')}
        meths['CQR'] = M.cqr
    out = []
    for fold, cal, te in fold_iter(key, df, scheme):
        base = te[['seg', 'temp', 'family', 's_true', 's_hat']].copy(); base['fold'] = fold
        for n, f in meths.items():
            l, u = f(cal, te); y = te.s_true.values
            r = base.copy(); r['method'] = n; r['cover'] = (y >= l) & (y <= u); r['width'] = u - l; r['wink'] = winkler(l, u, y)
            out.append(r)
        print(key, fold, flush=True)
    suffix = '' if scheme == 'single' else '_lopo'
    pd.concat(out, ignore_index=True).to_parquet(f'{ROOT}/results/points_v2dev_{key}{suffix}.parquet')

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else 'single')
