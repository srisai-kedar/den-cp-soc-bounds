"""One consolidated table for all eight groups (LOPO): Cov, Worst, Width, W.S. Every cell traced to a result file."""
import sys, os, numpy as np, pandas as pd, pyarrow.dataset as ds
sys.path.insert(0, os.path.dirname(__file__))
P = pd.read_csv('results/paper_main_table.csv')          # EKF, CQR, SCP, Mondrian-SOC, v1, v2, guard, AEKF on 6 groups
S3 = pd.read_csv('results/confirm3_summary.csv')          # 2 guard-confirmatory groups (percent units)
BA = pd.read_csv('results/baekft_scores.csv').assign(method='Bias-augmented EKF'); AE = pd.read_csv('results/aekf_scores.csv')   # Amendment 12: BA-EKF with its own tuning
rows = [r for _, r in P.iterrows()]
def stats(d):
    tb = np.where(d.temp <= 0, 'cold', np.where(d.temp >= 40, 'hot', 'mild'))
    g = [d.cover.groupby(tb).mean(), d.cover.groupby(pd.cut(d.s_true, [-1, .1, .3, .7, .9, 2]), observed=True).mean(), d.cover.groupby(d.family).mean()]
    return dict(cov=d.cover.mean(), worst=min(x.min() for x in g), width=d.width.mean(), wink=d.wink.mean())
SRC = {'a123': 'results/points_v2dev_a123_lopo.parquet', 'um': 'results/points_v2dev_um_lopo.parquet', 'hg2': 'results/points_v2dev_hg2_lopo.parquet',
       'a26': 'results/points_confirm2_a26.parquet', 'st': 'results/points_confirm2_st.parquet', 'pa': 'results/points_confirm2_pa.parquet'}
out = []
for k, f in SRC.items():
    d = ds.dataset(f).to_table(filter=ds.field('method') == 'SCP x Mondrian(T,start,SOC3)', columns=['temp', 's_true', 'family', 'cover', 'width', 'wink']).to_pandas()
    out.append(dict(cell=k, method='SCP, DEN-CP groups', **stats(d)))
T = pd.concat([P[['cell', 'method', 'cov', 'worst', 'width', 'wink']], pd.DataFrame(out)], ignore_index=True)
T = T[T.method != 'Sage-Husa AEKF']
T = pd.concat([T, AE[['cell', 'method', 'cov', 'worst', 'width', 'wink']], BA[['cell', 'method', 'cov', 'worst', 'width', 'wink']]], ignore_index=True)
name3 = {'EKF': 'EKF', 'CQR': 'CQR', 'SCP': 'SCP', 'Mondrian-SOC': 'Mondrian-SOC', 'SCP x Mondrian(T,start,SOC3)': 'SCP, DEN-CP groups',
         'DEN-CP v2': 'DEN-CP v2', 'DEN-CP-G': 'Guarded v2 (expl.)', 'Sage-Husa AEKF': 'Sage-Husa AEKF'}
for _, r in S3.iterrows():
    if r.method in name3:
        T = pd.concat([T, pd.DataFrame([dict(cell=r.set, method=name3[r.method], cov=r['cov'], worst=r.worst, width=r.width, wink=r.wink)])], ignore_index=True)
# Amendment 12: HG2 Kalman rows on the 24 LOPO records, like every other HG2 row
KH = pd.read_csv('results/kalman_hg2_lopo.csv')
T = pd.concat([T[~((T.cell == 'hg2') & T.method.isin(KH.method))], KH[['cell', 'method', 'cov', 'worst', 'width', 'wink']]], ignore_index=True)
T.to_csv('results/paper_table_all.csv', index=False)
ORDER = [('EKF', r'EKF $\pm1.645\sqrt{P}$'), ('Sage-Husa AEKF', 'AEKF$^{\\ddagger}$'), ('Bias-augmented EKF', 'Bias-aug.\\ EKF$^{\\ddagger}$'),
         ('CQR', r'CQR~\cite{romano2019}'), ('SCP', 'SCP'), ('Mondrian-SOC', 'Mondrian-SOC'), ('SCP, DEN-CP groups', 'SCP, DEN-CP groups'),
         ('DEN-CP v1', 'DEN-CP v1'), ('DEN-CP v2', r'\textbf{DEN-CP v2}'), ('Guarded v2 (expl.)', r'DEN-CP-G$^{\dagger}$')]
def block(cells):
    L = []
    for m, lab in ORDER:
        c = []
        for k in cells:
            r = T[(T.cell == k) & (T.method == m)]
            if r.empty: c += ['--'] * 4; continue
            r = r.iloc[0]; valid = (round(100 * r['cov'], 1) >= 88.0) and (r.worst >= 0.80)
            cov = f'{100*r["cov"]:.1f}'; wst = f'{100*r["worst"]:.0f}'
            if round(100 * r['cov'], 1) < 88.0: cov = r'\textit{' + cov + '}'
            elif r.worst < 0.80: wst = r'\textit{' + wst + '}'
            c += [cov, wst, f'{100*r["width"]:.1f}', f'{100*r["wink"]:.1f}']
        L.append(lab + ' & ' + ' & '.join(c) + r' \\')
    return '\n'.join(L) + '\n'
open('paper/table_all_a.tex', 'w').write(block(['a123', 'um', 'hg2', 'a26']))
open('paper/table_all_b.tex', 'w').write(block(['st', 'pa', 'inr', 's30']))
print(open('paper/table_all_a.tex').read()); print(open('paper/table_all_b.tex').read())
