"""Recompute every number added or changed in draft v4 from the result files and compare with the manuscript text."""
import re, numpy as np, pandas as pd
P = open('paper/paper.tex').read()
ok = []
def chk(label, value, text):
    hit = text in P
    ok.append(hit); print(('OK  ' if hit else 'FAIL'), label, '->', value, '|', text)

T = pd.read_csv('results/paper_table_all.csv')
ba = T[T.method == 'Bias-augmented EKF']; chk('BA-EKF coverage range', (100 * ba['cov'].min(), 100 * ba['cov'].max()), f"({100*ba['cov'].min():.1f}--{100*ba['cov'].max():.1f}\\,\\%)")
chk('BA-EKF range (contribution)', None, f"bias-augmented EKF {100*ba['cov'].min():.0f}--{100*ba['cov'].max():.0f}\\,\\%")
K = T[T.method.isin(['EKF', 'Sage-Husa AEKF', 'Bias-augmented EKF'])]
lo, hi = 90 - 100 * K['cov'].max(), 90 - 100 * K['cov'].min()
chk('Kalman under-coverage', (lo, hi), f"by {lo:.0f}--{hi:.0f} percentage points")
chk('Kalman coverage range (abstract)', (100 * K['cov'].min(), 100 * K['cov'].max()), f"covered {100*K['cov'].min():.0f}--{100*K['cov'].max():.0f}\\,\\%")
valid = lambda r: round(100 * r['cov'], 1) >= 88.0 and r.worst >= .80
V = T.assign(v=T.apply(valid, axis=1)).groupby('method').v.sum()
print('validity counts', V.to_dict())
chk('same-group SCP valid count', V['SCP, DEN-CP groups'], "Group-SCP on four")
a = T[(T.cell == 'a123')].set_index('method')
chk('A123 widths', (a.loc['DEN-CP v2', 'width'], a.loc['SCP', 'width']), f"v2 was wider than SCP ({100*a.loc['DEN-CP v2','width']:.1f} against {100*a.loc['SCP','width']:.1f})")

D = pd.read_csv('results/baekf_diag_summary.csv').set_index('group')
chk('diag INR model-consistent', (D.loc['inr', 'ekf_mode'], D.loc['inr', 'baekf_mode']), f"INR: {D.loc['inr','ekf_mode']:.1f} to {D.loc['inr','baekf_mode']:.2f}\\,\\%")
chk('diag INR measured', (D.loc['inr', 'ekf_meas'], D.loc['inr', 'baekf_meas']), f"INR: {D.loc['inr','ekf_meas']:.1f} to {D.loc['inr','baekf_meas']:.1f}\\,\\%")
print('  model-consistent better on', int((D.baekf_mode < D.ekf_mode).sum()), '| measured worse on', int((D.baekf_meas > D.ekf_meas).sum()), 'of', len(D))
S = pd.read_csv('results/baekf_sweep_inr.csv'); b = S[(S.r_mult == 64)].iloc[0]; e = S[S.filt == 'EKF'].iloc[0]
chk('sweep r x64', (b.rmse, b['cov'], e.rmse), f"its RMSE fell only to {b.rmse:.1f}\\,\\% and its coverage reached only {b['cov']:.0f}\\,\\%")

E = pd.read_csv('results/envelope_isolation.csv')
B = E[E.part == 'B'].set_index('group')
low = B[B.rel > 0]
chk('isolation: lower on n groups, range', (len(low), 100 * low.rel.min(), 100 * low.rel.max()), f"{100*low.rel.min():.0f}--{100*low.rel.max():.0f}\\,\\% lower on six of the eight groups")
sig = B[B.p_holm < 0.05]; print('  significant:', {k: (round(100 * r.rel, 1), round(r.p_holm, 4)) for k, r in sig.iterrows()})
chk('isolation A123/INR', None, f"CALCE A123 ({100*B.loc['a123','rel']:.0f}\\,\\%) and INR ({100*B.loc['inr','rel']:.0f}\\,\\%)")
chk('isolation st/a26', None, f"it was {-100*B.loc['st','rel']:.0f}\\,\\% higher on Stanford and {-100*B.loc['a26','rel']:.0f}\\,\\% higher on A123 26650")
C = E[E.part == 'C'].set_index(['group', 'base'])
fmt = lambda r: f"{'+' if r.rel > 0 else '-'}{abs(100*r.rel):.0f}" + ('' if False else '')
for g in ['inr', 's30']:
    for bse in ['SCP', 'Mondrian-SOC', 'SCP x Mondrian(T,start,SOC3)', 'EKF', 'CQR']:
        r = C.loc[(g, bse)]; p = '$<$0.001' if r.p_holm < 0.001 else f'{r.p_holm:.3f}'
        print(f'   Table II v2/{g} vs {bse}: {100*r.rel:+.0f} ({p})')
chk('v2/30T vs SCP & Mondrian text', None, f"scored {100*C.loc[('s30','SCP')].rel:.0f}\\,\\% lower than SCP and {100*C.loc[('s30','Mondrian-SOC')].rel:.0f}\\,\\% lower than Mondrian-SOC on 30T")
chk('v2/INR vs same groups', None, f"{100*C.loc[('inr','SCP x Mondrian(T,start,SOC3)')].rel:.0f}\\,\\% lower than Group-SCP on INR")
chk('v2/30T vs same groups', None, f"its {100*C.loc[('s30','SCP x Mondrian(T,start,SOC3)')].rel:.0f}\\,\\% gain over the latter on 30T")
A = E[E.part == 'A'].set_index(['group', 'base'])
for g in ['um', 'hg2']:
    r = A.loc[(g, 'SCP-Mondrian(T,start)')]; print(f'   Table II v1/{g} vs same groups: {100*r.rel:+.0f} ({r.p_holm:.3f})')

X = pd.read_csv('results/stress_all.csv')
pv = X.pivot_table(index=['set', 'method'], columns='scenario', values='cov')
d_drift = (pv.drift - pv.nominal).xs('DEN-CP v2', level='method').abs().max()
print('  drift v2 max change', round(d_drift, 1))
v2 = pv.xs('DEN-CP v2', level='method'); drop = (v2.nominal - v2.off2x); k = drop.idxmax()
chk('stress 2x v2 INR', (v2.loc[k, 'nominal'], v2.loc[k, 'off2x']), f"(INR: {v2.loc['inr','nominal']:.1f} to {v2.loc['inr','off2x']:.1f}\\,\\%)")
scp = pv.xs('SCP', level='method')
chk('stress 2x drops', (drop.max(), (scp.nominal - scp.off2x).max()), f"lost up to {drop.max():.1f} points of coverage (INR: 88.0 to 67.9\\,\\%) against at most {(scp.nominal - scp.off2x).max():.1f} for SCP")
vc = X.groupby(['scenario', 'method']).valid.sum().unstack('scenario'); print(vc)
nominal_ok = X[X.scenario == 'nominal'].merge(T, left_on=['set', 'method'], right_on=['cell', 'method'])
print('  stress nominal == Table I (max |dcov| pts):', round((nominal_ok['cov_x'] - 100 * nominal_ok['cov_y']).abs().max(), 3))
neg = B[B.rel < 0]; print('  negative groups', {k: (round(100*r.rel,1), round(r.p_holm,3)) for k, r in neg.iterrows()})
chk('two negative, neither significant', (len(neg), neg.p_holm.min()), 'raised it on two (neither significant)')
c2 = pd.read_csv('results/confirm2_tests.csv'); r = c2[(c2.scope == 'pooled') & (c2.baseline == 'SCP x Mondrian(T,start,SOC3)')].iloc[0]
chk('pooled v2 vs same groups', (r.rel, r.p_holm), f"{100*r.rel:.0f}\\,\\% over identically grouped split conformal ($p={r.p_holm:.2f}$)")
tab = open('paper/table_stress.tex').read(); chk('stress table inlined', None, tab.strip().split('\n')[4])
c2p = c2[(c2.scope == 'pooled') & (c2.baseline == 'SCP')].iloc[0]
chk('abstract v2 pooled vs SCP', (c2p.rel, c2p.p_holm), f"pooled gain was {100*c2p.rel:.0f}\\,\\% over split conformal ($p={c2p.p_holm:.3f}$)")
c3 = pd.read_csv('results/confirm3_tests.csv'); g = c3[(c3.scope == 'pooled') & (c3.baseline == 'SCP')].iloc[0]
chk('abstract guard pooled vs SCP', (g.rel, g.p_holm), f"guarded variant's was {100*g.rel:.0f}\\,\\% ($p={g.p_holm:.2f}$)")
# draft v7 (review items 13, 14): stress width/interval score at 2x, and Fig. 1(b) run coverage
S = pd.read_csv('results/stress_all.csv'); S2 = S[S.scenario == 'off2x'].groupby('method')[['width', 'wink']].mean()
for m in S2.index:
    chk(f'Table III W/IS 2x {m}', tuple(S2.loc[m]), f"& {S2.loc[m,'width']:.1f} & {S2.loc[m,'wink']:.1f} \\\\")
wG, wS, iG, iS, iV = S2.loc['DEN-CP-G','width'], S2.loc['SCP','width'], S2.loc['DEN-CP-G','wink'], S2.loc['SCP','wink'], S2.loc['DEN-CP v2','wink']
chk('guard vs SCP at 2x', (wG/wS-1, 1-iG/iS), f"the guard was {100*(wG/wS-1):.0f}\\,\\% wider than SCP but its interval score was {100*(1-iG/iS):.0f}\\,\\% lower ({iG:.1f} vs {iS:.1f}), near v2 ({iV:.1f})")
import sys; sys.path[:0] = ['evaluation', 'figures']
import methods as M
from evaluate_sa import RUNS, lopo; from evaluate import load_frame; from stress_eval import guard
df = load_frame(RUNS['a123'])
for f, cal, te in lopo('a123', df):
    if f == 'a123|A123-007|lopo=FUDS': break
sel = te[(te.seg == 'A123-008|25|FUDS') & (te['mode'] == 'anchor')]; r = sel[sel.run == sel.run.unique()[3]]; y = r.s_true.values
cv = {n: 100*np.mean((y >= l) & (y <= u)) for n, (l, u) in [('e', M.ekf_gauss(cal, r)), ('v', M.v2_den(cal, r, soc_bins=M.SOC3)), ('g', guard(cal, r))]}
chk('Fig 1(b) run coverage', cv, f"EKF band {cv['e']:.0f}\\,\\%, v2 {cv['v']:.0f}\\,\\%, DEN-CP-G {cv['g']:.0f}\\,\\%")
KH = pd.read_csv('results/kalman_hg2_lopo.csv'); print('  Kalman rows rescored:', KH[['cell','method','n_seg']].values.tolist())
print('\nALL OK' if all(ok) else f'\n{ok.count(False)} FAIL')
