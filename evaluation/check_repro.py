"""Reproduction check: compare summarize() on results/points_main.parquet with the
committed reference Table 1 (rows with set == "A123 (dev.)").

PASS if |reproduced - reference| <= 0.05 percentage points for every metric
(cov, worst, width, wink) of every method present in both. Exit code 0 on PASS, 1 on FAIL.
"""
import os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
sys.path.insert(0, HERE)
from summarize import summarize

METRICS = ['cov', 'worst', 'width', 'wink']
TOL_PP = 0.05


def main():
    rep = summarize(os.path.join(ROOT, 'results', 'points_main.parquet'))
    ref = pd.read_csv(os.path.join(ROOT, 'tables', 'reference_table1_main.csv'))
    ref = ref[ref['set'] == 'A123 (dev.)'].set_index('method')

    common = [m for m in ref.index if m in rep.index]
    only_ref = [m for m in ref.index if m not in rep.index]
    only_rep = [m for m in rep.index if m not in ref.index]

    rows = []
    for m in common:
        for k in METRICS:
            a, b = float(ref.loc[m, k]), float(rep.loc[m, k])
            rows.append(dict(method=m, metric=k, reference=a * 100, reproduced=b * 100,
                             abs_diff_pp=abs(b - a) * 100))
    out = pd.DataFrame(rows)
    pd.set_option('display.width', 200)
    print('Values in percent (SOC %, or % coverage); abs_diff_pp in percentage points')
    print(out.to_string(index=False, float_format=lambda x: f'{x:.4f}'))
    if only_ref:
        print('In reference only (not compared):', only_ref)
    if only_rep:
        print('In reproduction only (not compared):', only_rep)
    worst = out.abs_diff_pp.max() if len(out) else float('nan')
    ok = len(out) > 0 and bool((out.abs_diff_pp <= TOL_PP).all())
    print(f'max |diff| = {worst:.4f} pp, tolerance = {TOL_PP} pp, methods compared = {len(common)}')
    print('VERDICT: PASS' if ok else 'VERDICT: FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
