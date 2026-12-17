"""Round 9, Part B (pre-registered, ANALYSIS_PLAN.round9.md): the recommended guarded bounds on CALB L148N58A,
93 drive records on which no CQR-type method has been run. Folds exactly as Round 5 (r5_confirm_eval.folds):
for each held-out profile p in {UDDS, US06, WLTP}: calibration = fold p's nominal runs of the other profiles, even
run_idx; test = profile p, odd run_idx, of the nominal / drift / 2x-offset replays.
Methods: CQR-G-0.5KB, CQR-G-2KB (r7_eval.cqr_budget), CQR-G (r5_cqr_controls.cqr_family), DEN-CP-G
(stress_eval.guard), SCP. Requires scikit-learn 1.9.1 (the version of every CQR result in the paper).
Usage: python evaluation/r9_calb.py <dir containing r5c_calb_*.pkl>
Outputs (in ./results): r9_calb_eval.csv, r9_calb_units.csv, r9_calb_tests.json
"""
import sys, os, json, numpy as np, pandas as pd, sklearn
sys.path.insert(0, os.path.dirname(__file__))
import methods as M, r7_eval as R7
from evaluate import load_frame, winkler
from stress_eval import guard, summarize
from r5_cqr_controls import cqr_family
from stats import signflip
ROOT = os.path.join(os.path.dirname(__file__), '..')
assert sklearn.__version__ == '1.9.1', f'scikit-learn {sklearn.__version__}: the plan requires 1.9.1'


def folds(src, scen):
    for p in ['UDDS', 'US06', 'WLTP']:
        nom = load_frame([f'{src}/r5c_calb_{p}.pkl'])
        cal = nom[(nom.profile != p) & (nom.run_idx % 2 == 0)]
        if scen == 'nominal':
            te = nom[(nom.profile == p) & (nom.run_idx % 2 == 1)]
        else:
            st = load_frame([f'{src}/r5c_calb_{p}_{scen}.pkl']); te = st[(st.profile == p) & (st.run_idx % 2 == 1)]
        yield p, cal, te


def main(src):
    rows, units = [], []
    for scen in ['nominal', 'drift', 'off2x']:
        parts = []
        for p, cal, te in folds(src, scen):
            res = {'DEN-CP-G': guard(cal, te), 'SCP': M.scp(cal, te), 'CQR-G': cqr_family(cal, te)['CQR-G']}
            for b in ['0.5KB', '2KB']:
                L, n = R7.BUDGETS[b]; res[f'CQR-G-{b}'] = R7.cqr_budget(cal, te, L, n)[1]
            y = te.s_true.values
            for n, (l, u) in res.items():
                parts.append(pd.DataFrame(dict(m=n, seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                                               cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
            print('calb', scen, p, flush=True)
        d = pd.concat(parts)
        rows += [dict(scenario=scen, method=n, **summarize(x)) for n, x in d.groupby('m')]
        units.append(d.groupby(['m', 'seg']).agg(w=('w', 'mean'), cover=('cover', 'mean')).reset_index().assign(scenario=scen))
    R = pd.DataFrame(rows); U = pd.concat(units)
    R.to_csv(f'{ROOT}/results/r9_calb_eval.csv', index=False); U.to_csv(f'{ROOT}/results/r9_calb_units.csv', index=False)
    out = {'sklearn': sklearn.__version__}
    for scen in ['nominal', 'drift', 'off2x']:
        W = U[U.scenario == scen].pivot(index='seg', columns='m', values='w')
        for b in ['0.5KB', '2KB']:
            dlt = (W['DEN-CP-G'] - W[f'CQR-G-{b}']).values          # positive favours CQR-G-b
            out[f'{scen}|CQR-G-{b} vs DEN-CP-G'] = dict(n=len(dlt), rel=float(dlt.mean() / W['DEN-CP-G'].mean()),
                                                         wins=float(np.mean(dlt > 0)), p=float(signflip(dlt)))
    json.dump(out, open(f'{ROOT}/results/r9_calb_tests.json', 'w'), indent=1)
    print(R.round(3).to_string()); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main(sys.argv[1])
