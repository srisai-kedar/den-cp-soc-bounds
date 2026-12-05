"""Score AEKF +-1.645 sqrt(P) next to EKF on the test runs (odd index) of every cell group."""
import sys, os, pickle, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from evaluate import load_frame
RUNS = {'a123': ['results/runs_A123-007_to_A123-008.pkl', 'results/runs_A123-008_to_A123-007.pkl'], 'um': ['results/confirm_runs_um.pkl'],
        'hg2': ['results/confirm_runs_hg2.pkl'], 'a26': ['results/confirm2_runs_a26.pkl'], 'st': ['results/confirm2_runs_st.pkl'], 'pa': ['results/confirm2_runs_pa.pkl'],
        'inr': ['results/confirm3_runs_inr.pkl'], 's30': ['results/confirm3_runs_s30.pkl']}
rows = []
PREFIX = os.environ.get('KF', 'aekf')
NAME = {'aekf': 'Sage-Husa AEKF', 'baekf': 'Bias-augmented EKF', 'baekft': 'Bias-augmented EKF (own tuning)'}[PREFIX]
for key in sys.argv[1:] or list(RUNS):
    A = pickle.load(open(f'results/{PREFIX}_runs_{key}.pkl', 'rb'))
    amap = {(a['seg'], a['run'], a.get('model_cell')): a for a in A}
    f = load_frame(RUNS[key]); f = f[f.run_idx % 2 == 1]
    parts = []
    for (seg, run, mc), g in f.groupby(['seg', 'run', 'model_cell'], sort=False):
        a = amap.get((seg, run, mc if key == 'a123' else None))
        assert a is not None and len(a['a_hat']) == len(g) and np.allclose(a['s_true'], g.s_true.values), (seg, run)
        parts.append(pd.DataFrame(dict(seg=seg, temp=g.temp.values, fam=g.family.values, s=g.s_true.values, a=a['a_hat'], P=a['a_P'], e=g.s_hat.values)))
    d = pd.concat(parts)
    w = 1.6448536 * np.sqrt(d.P.values); l = np.clip(d.a - w, 0, 1); u = np.clip(d.a + w, 0, 1); y = d.s.values
    cov = (y >= l) & (y <= u); wink = (u - l) + 20 * np.maximum(l - y, 0) + 20 * np.maximum(y - u, 0)
    tb = np.where(d.temp <= 0, 'cold', np.where(d.temp >= 40, 'hot', 'mild'))
    c = pd.Series(cov)
    worst = min(c.groupby(tb).mean().min(), c.groupby(pd.cut(y, [-1, .1, .3, .7, .9, 2])).mean().min(), c.groupby(d.fam.values).mean().min())
    rows.append(dict(cell=key, method=NAME, n_points=len(d), cov=cov.mean(), worst=worst, width=(u - l).mean(), wink=wink.mean(),
                     rmse_aekf=np.sqrt(np.mean((d.a - y) ** 2)), rmse_ekf=np.sqrt(np.mean((d.e - y) ** 2))))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f'results/{PREFIX}_scores.csv', index=False)
