"""EXPLORATORY (round 5, step 1b). The step-1 candidates (r5_redesign_dev.candidates, unchanged) on the round-4 groups
(tg, pana, murata, m50), using the round-4 runs and folds (r4_confirm_eval.folds), nominal scenario.
Round-4 data were seen in round 4, but throughput conditioning was chosen on the eight earlier groups only and has never
been evaluated here, so this is an out-of-sample check of that choice (not a confirmatory test).
Usage: python evaluation/r5_dev_on_r4.py <g> [fold]  (one fold -> results/r5_r4_part_<g>_<fold>.pkl; then
`python evaluation/r5_dev_on_r4.py merge <g>`)
       python evaluation/r5_dev_on_r4.py <g>  -> results/r5_r4_<g>.csv, results/r5_r4_seg_<g>.csv"""
import sys, os, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from r5_redesign_dev import candidates
from evaluate import load_frame, winkler
from stress_eval import summarize
ROOT = os.path.join(os.path.dirname(__file__), '..')


def folds(g, only=None):
    pre = f'r4c_{g}_'
    ps = sorted(f[len(pre):-4] for f in os.listdir(f'{ROOT}/results')
                if f.startswith(pre) and f.endswith('.pkl') and not f.endswith(('_drift.pkl', '_off2x.pkl')))
    for p in ps:
        if only and p != only:
            continue
        nom = load_frame([f'{ROOT}/results/r4c_{g}_{p}.pkl'])
        yield p, nom[(nom.profile != p) & (nom.run_idx % 2 == 0)], nom[(nom.profile == p) & (nom.run_idx % 2 == 1)]


def main(g, only=None):
    parts = []
    for p, cal, te in folds(g, only):
        res, _ = candidates(cal, te)
        y = te.s_true.values
        for n, (l, u) in res.items():
            parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                                           cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
        print(g, p, flush=True); del cal, te; gc.collect()
    d = pd.concat(parts)
    if only:   # per-fold partial output, merged by merge()
        d.to_pickle(f'{ROOT}/results/r5_r4_part_{g}_{only}.pkl'); return
    pd.DataFrame([dict(set=g, method=n, **summarize(x)) for n, x in d.groupby('m')]).to_csv(f'{ROOT}/results/r5_r4_{g}.csv', index=False)
    d.groupby(['m', 'seg']).w.mean().reset_index().to_csv(f'{ROOT}/results/r5_r4_seg_{g}.csv', index=False)


def merge(g):
    import glob
    d = pd.concat(pd.read_pickle(f) for f in sorted(glob.glob(f'{ROOT}/results/r5_r4_part_{g}_*.pkl')))
    pd.DataFrame([dict(set=g, method=n, **summarize(x)) for n, x in d.groupby('m')]).to_csv(f'{ROOT}/results/r5_r4_{g}.csv', index=False)
    d.groupby(['m', 'seg']).w.mean().reset_index().to_csv(f'{ROOT}/results/r5_r4_seg_{g}.csv', index=False)


if __name__ == '__main__':
    if sys.argv[1] == 'merge':
        merge(sys.argv[2])
    else:
        main(*sys.argv[1:])
