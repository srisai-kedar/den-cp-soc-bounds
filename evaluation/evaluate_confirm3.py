"""Guarded-method CONFIRMATORY scoring (Amendments 8-9). Run once."""
import sys, os, ast, pickle, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from stats import signflip, boot_ci, holm
ROOT = os.path.join(os.path.dirname(__file__), '..')
# the guard function is taken verbatim from the hash-locked exploratory script (only its definition is executed)
src = open(f'{ROOT}/evaluation/exploratory_guard.py').read()
fn = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'guard'][0]
ns = {'M': M, 'np': np}; exec(compile(ast.Module([fn], []), 'exploratory_guard.py', 'exec'), ns); guard = ns['guard']

def aekf(cal, te):
    w = 1.6448536269514722 * np.sqrt(te.a_P.values)
    return M._clip(te.a_hat.values - w, te.a_hat.values + w)

METHODS = {'DEN-CP-G': guard, 'SCP': M.scp, 'Mondrian-SOC': M.mondrian_soc,
           'SCP x Mondrian(T,start,SOC3)': lambda c, t: M.v2_scp(c, t, soc_bins=M.SOC3),
           'DEN-CP v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3), 'EKF': M.ekf_gauss, 'Sage-Husa AEKF': aekf, 'CQR': M.cqr}

def frame(key):
    df = load_frame([f'{ROOT}/results/confirm3_runs_{key}.pkl'])
    A = {(a['seg'], a['run']): a for a in pickle.load(open(f'{ROOT}/results/aekf_runs_{key}.pkl', 'rb'))}
    ah = np.empty(len(df)); aP = np.empty(len(df))
    for (seg, run), idx in df.groupby(['seg', 'run'], sort=False).indices.items():
        a = A[(seg, run)]; assert len(a['a_hat']) == len(idx) and np.allclose(a['s_true'], df.s_true.values[idx])
        ah[idx], aP[idx] = a['a_hat'], a['a_P']
    df['a_hat'], df['a_P'] = ah, aP
    df['base_profile'] = df.profile.str.split('_').str[0]
    return df

def folds(key, df):
    held = ['DST', 'FUDS', 'US06', 'BJDST'] if key == 'inr' else ['UDDS', 'HWFET', 'LA92', 'US06']
    for p in held:
        yield p, df[(df.base_profile != p) & (df.run_idx % 2 == 0)], df[(df.base_profile == p) & (df.run_idx % 2 == 1)]

rows, U = [], {}
for key in ['inr', 's30']:
    df = frame(key); out = []
    for p, cal, te in folds(key, df):
        for n, f in METHODS.items():
            l, u = f(cal, te); y = te.s_true.values
            out.append(pd.DataFrame(dict(method=n, seg=te.seg.values, fold=p, temp=te.temp.values, fam=te.family.values, s=y,
                                         cover=(y >= l) & (y <= u), width=u - l, wink=winkler(l, u, y))))
        print(key, p, flush=True)
    R = pd.concat(out); R.to_parquet(f'{ROOT}/results/points_confirm3_{key}.parquet')
    u = {}
    for n, d in R.groupby('method'):
        tb = np.where(d.temp <= 0, 'cold', np.where(d.temp >= 40, 'hot', 'mild'))
        g = [d.cover.groupby(tb).mean(), d.cover.groupby(pd.cut(d.s, [-1, .1, .3, .7, .9, 2]), observed=True).mean(), d.cover.groupby(d.fam.values).mean()]
        worst = min(x.min() for x in g)
        rows.append(dict(set=key, method=n, cov=d.cover.mean(), worst=worst, width=d.width.mean(), wink=d.wink.mean(),
                         valid=(d.cover.mean() >= .88) and (worst >= .80)))
        u[n] = d.groupby(['seg', 'fold']).wink.mean().groupby('seg').mean()
    U[key] = pd.DataFrame(u); del df, R; gc.collect()
S = pd.DataFrame(rows).set_index(['set', 'method']); S.to_csv(f'{ROOT}/results/confirm3_summary.csv')
pd.set_option('display.width', 250)
print((S.drop(columns='valid') * 100).round(1).join(S.valid).to_string())
T = []
for scope, Ux in list(U.items()) + [('pooled', pd.concat(U, names=['set']))]:
    res = []
    for b in [c for c in Ux.columns if c != 'DEN-CP-G']:
        d = (Ux[b] - Ux['DEN-CP-G']).dropna()
        res.append(dict(scope=scope, baseline=b, n=len(d), rel=d.mean() / Ux[b].mean(), wins=(d > 0).mean(), median_rel=((Ux[b] - Ux['DEN-CP-G']) / Ux[b]).median(),
                        ci_lo=boot_ci(d)[0], ci_hi=boot_ci(d)[1], p=signflip(d.values, 100_000)))
    r = pd.DataFrame(res); r['p_holm'] = holm(r.p.values); T.append(r)
T = pd.concat(T); T.to_csv(f'{ROOT}/results/confirm3_tests.csv', index=False); pd.concat(U, names=['set']).to_csv(f'{ROOT}/results/confirm3_units.csv')
print(T.round(4).to_string())
