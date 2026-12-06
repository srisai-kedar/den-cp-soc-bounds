"""Round 4 (EXPLORATORY, A5): all interval methods on the drive-identified runs, nominal scenario.
UM, HG2, Panasonic, INR, 30T: results/r4_df_<key>_<fold>.pkl; Stanford: results/r4_st_drivefit_runs.pkl;
A123 and A123 26650 keep their original runs (see experiments/r4_drivefit_all.py). One fold file at a time."""
import sys, os, glob, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import round4_p2_adaptive as A
import r4_st_eval as STE
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize

ROOT = os.path.join(os.path.dirname(__file__), '..')
DF = ['um', 'hg2', 'pa', 'inr', 's30']


def folds(key):
    if key in DF:
        for f in sorted(glob.glob(f'{ROOT}/results/r4_df_{key}_*.pkl')):
            p = f.rsplit('_', 1)[1][:-4]
            d = load_frame([f]); bp = d.profile.str.split('_').str[0] if key == 'inr' else d.profile
            yield p, d[(bp != p) & (d.run_idx % 2 == 0)], d[(bp == p) & (d.run_idx % 2 == 1)]
    elif key == 'st':
        yield from STE.folds('drivefit')
    else:
        yield from lopo(key, load_frame([f'{ROOT}/{p}' for p in RUNS[key]]))


def main(keys):
    for key in keys:
        A.KEY = key
        parts, est = [], []
        for p, cal, te in folds(key):
            e = te.s_hat - te.s_true
            est.append(dict(set=key, fold=str(p), rmse=float(np.sqrt((e ** 2).mean())), mean_abs=float(e.abs().mean())))
            out, best, te = STE.methods(cal, te)
            y = te.s_true.values
            for n, (l, u) in out.items():
                parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, fold=str(p), temp=te.temp.values, fam=te.family.values,
                                               s=y, cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
            print(key, p, best, flush=True)
        d = pd.concat(parts)
        pd.DataFrame([dict(set=key, method=n, **summarize(x)) for n, x in d.groupby('m')]).to_csv(
            f'{ROOT}/results/r4_df_eval_{key}.csv', index=False)
        u = d.groupby(['m', 'seg', 'fold']).w.mean().reset_index(); u['set'] = key
        u.to_csv(f'{ROOT}/results/r4_df_eval_units_{key}.csv', index=False)
        pd.DataFrame(est).to_csv(f'{ROOT}/results/r4_df_estimator_{key}.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1:])
