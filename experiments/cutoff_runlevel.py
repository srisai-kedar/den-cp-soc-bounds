"""Run-level conformal stopping (Amendment 3)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'evaluation'))
from evaluate import load_frame, folds
import methods as M
S_MIN = 0.05

def scale(name, d):
    if name == 'SCP': return np.ones(len(d))
    if name == 'EKF-sqrtP': return np.sqrt(d.P.values)
    if name == 'DEN-CP': return M.C0 + d.z.values
    if name == 'DEN-CP (scalar sigma_m)': return M.C0 + d.z_scalar.values
    if name == 'DEN-CP (no contraction)': return M.C0 + d.z_open.values
    raise KeyError(name)

def run_lambda(g, w):
    s, sh = g.s_true.values, g.s_hat.values
    ok = np.nonzero(s >= S_MIN)[0]
    kst = ok[-1] if len(ok) else 0
    return np.min((sh[:kst + 1] - S_MIN) / w[:kst + 1])

def stop(g, w, lam):
    hit = np.nonzero(g.s_hat.values - lam * w <= S_MIN)[0]
    k = hit[0] if len(hit) else len(g) - 1
    return g.s_true.values[k]

CONF = {'um': (['DST', 'FUDS', 'UDDS', 'WLTS', 'US06'], 0.05), 'hg2': (['UDDS', 'HWFET', 'LA92', 'US06'], 0.10)}


def confirm_folds(df, key):
    for p in CONF[key][0]:
        yield f'{key}|cal={p}', df[(df.profile == p) & (df.run_idx % 2 == 0)], df[(df.profile != p) & (df.run_idx % 2 == 1)]


def main(dataset='dev'):
    key = dataset
    global S_MIN
    if key == 'dev':
        df = load_frame(['results/runs_A123-007_to_A123-008.pkl', 'results/runs_A123-008_to_A123-007.pkl'])
        fl = lambda d: folds(d)
    else:
        df = load_frame([f'results/confirm_runs_{key}.pkl'])
        S_MIN = CONF[key][1]
        fl = lambda d: confirm_folds(d, key)
    df = df[df.family == 'anchor']
    rows = []
    names = ['SCP', 'EKF-sqrtP', 'DEN-CP', 'DEN-CP (scalar sigma_m)', 'DEN-CP (no contraction)']
    for fold, cal, te in fl(df):
        for name in names:
            for pooled in [True, False]:
                for alpha in [0.05, 0.10]:
                    cl = cal.assign(w=scale(name, cal)); tl = te.assign(w=scale(name, te))
                    cl['key'] = 'all' if pooled else M.tband(cl.temp)
                    tl['key'] = 'all' if pooled else M.tband(tl.temp)
                    lam = {}
                    for key, gk in cl.groupby('key'):
                        ls = [run_lambda(g, g.w.values) for _, g in gk.groupby('run_key', sort=False)]
                        n = len(ls); kq = int(np.ceil((n + 1) * (1 - alpha)))
                        lam[key] = -np.inf if kq > n else -np.sort(-np.array(ls))[kq - 1] if False else np.sort(ls)[::-1][min(kq, n) - 1] if False else None
                        # we need lam_hat such that P(lambda* > lam_hat) <= alpha  -> upper quantile
                        srt = np.sort(ls)
                        lam[key] = np.inf if kq > n else srt[kq - 1]
                    for (key, rk), g in tl.groupby(['key', 'run_key'], sort=False):
                        st = stop(g, g.w.values, lam[key])
                        rows.append(dict(fold=fold, method=name, pooled=pooled, alpha=alpha, temp=g.temp.iloc[0],
                                         seg=g.seg.iloc[0], run=rk, stranded=st, viol=st < S_MIN, lam=lam[key]))
        print(fold, flush=True)
    r = pd.DataFrame(rows); r.to_parquet(f'results/cutoff_runlevel_{dataset}.parquet')
    r['tb'] = M.tband(r.temp)
    pd.set_option('display.width', 200)
    print(r.groupby(['alpha', 'pooled', 'method']).agg(viol=('viol', 'mean'), stranded=('stranded', 'mean'), n=('viol', 'size')).round(4))
    print(r[r.alpha == 0.05].groupby(['pooled', 'method', 'tb']).agg(viol=('viol', 'mean'), stranded=('stranded', 'mean')).unstack('tb').round(4))

if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'dev')
