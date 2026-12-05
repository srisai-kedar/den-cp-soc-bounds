"""Fault-form stress test (Amendment 12, exploratory). Calibrate on NOMINAL runs (even run_idx) and test on runs whose
sensor fault has a different form (odd run_idx of experiments/stress_runs.py output); LOPO folds as in Table I.
Scenarios: nominal (reference, = Table I protocol), drift (time-varying offset within the datasheet),
off2x (constant offset up to twice the datasheet)."""
import sys, os, ast, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
ROOT = os.path.join(os.path.dirname(__file__), '..')
src = open(f'{ROOT}/evaluation/exploratory_guard.py').read()
fn = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == 'guard'][0]
ns = {'M': M, 'np': np}; exec(compile(ast.Module([fn], []), 'exploratory_guard.py', 'exec'), ns); guard = ns['guard']
METH = {'EKF': M.ekf_gauss, 'SCP': M.scp, 'Mondrian-SOC': M.mondrian_soc,   # CQR omitted (compute)
        'SCP, DEN-CP groups': lambda c, t: M.v2_scp(c, t, soc_bins=M.SOC3),
        'DEN-CP v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3), 'DEN-CP-G': guard}


def summarize(x):
    tb = np.where(x.temp <= 0, 'cold', np.where(x.temp >= 40, 'hot', 'mild'))
    g = [x.cover.groupby(tb).mean(), x.cover.groupby(pd.cut(x.s, [-1, .1, .3, .7, .9, 2]), observed=True).mean(), x.cover.groupby(x.fam).mean()]
    worst = min(v.min() for v in g)
    return dict(cov=100 * x.cover.mean(), worst=100 * worst, width=100 * x.width.mean(), wink=100 * x.w.mean(),
                valid=bool(round(100 * x.cover.mean(), 1) >= 88.0 and worst >= .80))


def main(key):
    rows = []
    nom = load_frame([f'{ROOT}/{p}' for p in RUNS[key]])
    for scen in ['nominal', 'drift', 'off2x']:
        if scen == 'nominal':
            df = nom
        else:
            st = load_frame([f'{ROOT}/results/stress_runs_{scen}_{key}.pkl'])
            st = st[st.run_idx % 2 == 1]
            df = pd.concat([nom[nom.run_idx % 2 == 0], st], ignore_index=True); del st
        parts = []
        for fold, cal, te in lopo(key, df):
            for n, f in METH.items():
                l, u = f(cal, te); y = te.s_true.values
                parts.append(pd.DataFrame(dict(m=n, temp=te.temp.values, fam=te.family.values, s=y,
                                               cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
        d = pd.concat(parts)
        for n, x in d.groupby('m'):
            rows.append(dict(set=key, scenario=scen, method=n, **summarize(x)))
        print(key, scen, flush=True)
        if scen != 'nominal': del df
        del d, parts; gc.collect()
    pd.DataFrame(rows).to_csv(f'{ROOT}/results/stress_{key}.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1])
