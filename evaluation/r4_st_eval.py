"""Round 4 (EXPLORATORY, A5): Stanford with drive-identified, nested per-fold models vs the original runs.
Same methods as Phase 2a/2b, nominal scenario only (no stress runs regenerated). Folds: test profile p uses only
runs generated for fold p (model_cell == 'fold=<p>'); cal = other profiles, even run_idx; test = p, odd run_idx."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
import round4_p2_adaptive as A
import round4_p2b_guarded_aci as B
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize, guard

ROOT = os.path.join(os.path.dirname(__file__), '..')
A.KEY = 'st'


def methods(cal, te):
    cal, te = cal.reset_index(drop=True), te.reset_index(drop=True)
    best = A.select(cal)
    g0, gb = A.Cells(cal, te, ('none', 0.0)), A.Cells(cal, te, best)
    q = M.cq(np.abs(cal.s_hat - cal.s_true).values)
    out = {'EKF': M.ekf_gauss(cal, te), 'SCP': M.scp(cal, te), 'Group-SCP': A.interval(te, g0.half(A.ALPHA)),
           'DEN-CP v2': M.v2_den(cal, te, soc_bins=M.SOC3), 'DEN-CP-G': guard(cal, te),
           'AdaZ': A.interval(te, gb.half(A.ALPHA))}
    for n, h in {'ACI-run(Group-SCP)': B.aci(te, g0), 'ACI-run(AdaZ)': B.aci(te, gb),
                 'ACIsub(Group-SCP)': B.aci(te, g0, M.okey(te)), 'ACIsub(AdaZ)': B.aci(te, gb, M.okey(te))}.items():
        out[n] = A.interval(te, h); out['G-' + n] = A.interval(te, np.maximum(h, q))
    return out, best, te


def folds(which):
    if which == 'original':
        df = load_frame([f'{ROOT}/{p}' for p in RUNS['st']])
        yield from ((p, c, t) for p, c, t in lopo('st', df))
    else:
        df = load_frame([f'{ROOT}/results/r4_st_drivefit_runs.pkl'])
        for p in sorted(df.profile.unique()):
            d = df[df.model_cell == f'fold={p}']
            yield p, d[(d.profile != p) & (d.run_idx % 2 == 0)], d[(d.profile == p) & (d.run_idx % 2 == 1)]


def main():
    rows, units, est = [], [], []
    for which in ['original', 'drivefit']:
        parts = []
        for p, cal, te in folds(which):
            e = te.s_hat - te.s_true
            est.append(dict(models=which, fold=p, rmse=np.sqrt((e ** 2).mean()), mean_abs=e.abs().mean(), max_abs=e.abs().max()))
            out, best, te = methods(cal, te)
            y = te.s_true.values
            for n, (l, u) in out.items():
                parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, fold=str(p), temp=te.temp.values, fam=te.family.values,
                                               s=y, cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
            print(which, p, best, flush=True)
        d = pd.concat(parts)
        for n, x in d.groupby('m'):
            rows.append(dict(models=which, method=n, **summarize(x)))
        u = d.groupby(['m', 'seg', 'fold']).w.mean().reset_index(); u['models'] = which; units.append(u)
    R, U, E = pd.DataFrame(rows), pd.concat(units), pd.DataFrame(est)
    R.to_csv(f'{ROOT}/results/r4_st_eval.csv', index=False); U.to_csv(f'{ROOT}/results/r4_st_eval_units.csv', index=False)
    E.to_csv(f'{ROOT}/results/r4_st_estimator.csv', index=False)
    pd.set_option('display.width', 200)
    print('\nEstimator error on test runs (SOC %)'); print((E.set_index(['models', 'fold']) * 100).round(1).unstack(0).to_string())
    print('\nInterval methods'); print(R.pivot(index='method', columns='models', values=['cov', 'worst', 'width', 'valid']).round(1).to_string())


if __name__ == '__main__':
    main()
