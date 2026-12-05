"""Consolidated paper numbers (LOPO protocol, all six analysed cells). Every value -> results/paper_*.csv"""
import sys, os, gc, json, numpy as np, pandas as pd, pyarrow.dataset as ds, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(__file__))
from evaluate import load_frame
import methods as M
CELLS = [('a123', 'A123 18650', 'dev'), ('um', 'UM 18650', 'dev'), ('hg2', 'LG HG2', 'dev'),
         ('a26', 'A123 26650', 'conf'), ('st', 'Stanford 49Ah', 'conf'), ('pa', 'Pana. 18650PF', 'conf')]
SRC = {'a123': 'results/points_v2dev_a123_lopo.parquet', 'um': 'results/points_v2dev_um_lopo.parquet', 'hg2': 'results/points_v2dev_hg2_lopo.parquet',
       'a26': 'results/points_confirm2_a26.parquet', 'st': 'results/points_confirm2_st.parquet', 'pa': 'results/points_confirm2_pa.parquet'}
NAME = {'V2b: DEN x Mondrian(T,start,SOC3)': 'DEN-CP v2', 'DEN-CP v1': 'DEN-CP v1', 'SCP': 'SCP', 'Mondrian-SOC': 'Mondrian-SOC', 'CQR': 'CQR', 'DEN-CP v2': 'DEN-CP v2'}
RUNS = {'a123': ['results/runs_A123-007_to_A123-008.pkl', 'results/runs_A123-008_to_A123-007.pkl'], 'um': ['results/confirm_runs_um.pkl'],
        'hg2': ['results/confirm_runs_hg2.pkl'], 'a26': ['results/confirm2_runs_a26.pkl'], 'st': ['results/confirm2_runs_st.pkl'], 'pa': ['results/confirm2_runs_pa.pkl']}
rows = []
def add(key, meth, d):
    tb = np.where(d.temp <= 0, 'cold', np.where(d.temp >= 40, 'hot', 'mild'))
    g = [d.cover.groupby(tb).mean(), d.cover.groupby(pd.cut(d.s_true, [-1, .1, .3, .7, .9, 2]), observed=True).mean()]
    if 'family' in d: g.append(d.cover.groupby(d.family).mean())
    rows.append(dict(cell=key, method=meth, n_points=len(d), n_segs=d.seg.nunique(), cov=d.cover.mean(),
                     worst=min(x.min() for x in g), width=d.width.mean(), wink=d.wink.mean()))
for key, _, _ in CELLS:
    D = ds.dataset(SRC[key])
    for m in pq.read_table(SRC[key], columns=['method']).column(0).unique().to_pylist():
        if m not in NAME: continue
        d = D.to_table(filter=ds.field('method') == m, columns=['temp', 's_true', 'family', 'cover', 'width', 'wink', 'seg']).to_pandas()
        add(key, NAME[m], d); del d; gc.collect()
    # EKF +-1.645 sqrt(P): calibration-free, scored on all odd-index runs (the test runs of every fold)
    f = load_frame(RUNS[key]); f = f[f.run_idx % 2 == 1]
    l, u = M.ekf_gauss(None, f); y = f.s_true.values
    d = pd.DataFrame(dict(temp=f.temp.values, s_true=y, family=f.family.values, seg=f.seg.values, cover=(y >= l) & (y <= u), width=u - l,
                          wink=(u - l) + 20 * np.maximum(l - y, 0) + 20 * np.maximum(y - u, 0)))
    add(key, 'EKF', d); del f, d; gc.collect()
    print(key, flush=True)
# guarded (exploratory)
R = pd.read_csv('results/exploratory_guard_rows.csv'); g = R[R.method == 'Guarded v2 (exploratory)']
for key, _, _ in CELLS:
    t = g[(g.set == key) & g.group.isna()]; gg = g[(g.set == key) & g.group.notna()].groupby('group')[['n', 'cov_sum']].sum()
    rows.append(dict(cell=key, method='Guarded v2 (expl.)', n_points=t.n.sum(), n_segs=np.nan, cov=t.cov_sum.sum() / t.n.sum(),
                     worst=(gg.cov_sum / gg.n).min(), width=t.width_sum.sum() / t.n.sum(), wink=t.wink_sum.sum() / t.n.sum()))
P = pd.DataFrame(rows); P.to_csv('results/paper_main_table.csv', index=False)
print((P.set_index(['method', 'cell'])[['cov', 'worst', 'wink']] * 100).round(1).unstack('cell').to_string())
