"""Downstream endpoint: one-sided 95 % lower bound used as the discharge cut-off rule.
Stop at the first sample where lower bound <= S_MIN. Stranded SOC = true SOC at stop.
Violation = true SOC at stop < S_MIN (the bound failed to protect the reserve)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'evaluation'))
from evaluate import load_frame, folds
import methods as M
S_MIN = 0.05
METHS = ['EKF-3s', 'SCP', 'SCP-sqrtP', 'Mondrian-SOC', 'SCP-Mondrian(T,start)', 'DEN-CP']

def main():
    df = load_frame(['results/runs_A123-007_to_A123-008.pkl', 'results/runs_A123-008_to_A123-007.pkl'])
    rows = []
    for fold, cal, te in folds(df):
        te = te[te.family == 'anchor']
        for m in METHS:
            lb = M.lower_bound(m, cal, te, alpha=0.05)
            t2 = te[['seg', 'run', 'temp', 's_true']].assign(lb=lb)
            for (seg, run), g in t2.groupby(['seg', 'run'], sort=False):
                hit = np.nonzero(g.lb.values <= S_MIN)[0]
                k = hit[0] if len(hit) else len(g) - 1
                rows.append(dict(fold=fold, method=m, seg=seg, run=run, temp=g.temp.iloc[0],
                                 stranded=g.s_true.values[k], viol=g.s_true.values[k] < S_MIN))
        print(fold, flush=True)
    r = pd.DataFrame(rows)
    r.to_parquet('results/cutoff.parquet')
    r['tb'] = np.where(r.temp <= 0, 'cold', np.where(r.temp >= 40, 'hot', 'mild'))
    s = r.groupby('method').agg(stranded=('stranded', 'mean'), viol=('viol', 'mean'), n=('viol', 'size'))
    s2 = r[r.tb != 'cold'].groupby('method').agg(stranded_nc=('stranded', 'mean'), viol_nc=('viol', 'mean'))
    print(pd.concat([s, s2], axis=1).round(4).sort_values('stranded'))

if __name__ == '__main__':
    main()
