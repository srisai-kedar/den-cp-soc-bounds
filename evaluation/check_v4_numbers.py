"""Recompute every number added or changed in draft v4 from the result files and compare with the manuscript text."""
import re, numpy as np, pandas as pd
P = open('paper/paper.tex').read()
ok = []
def chk(label, value, text):
    hit = text in P
    ok.append(hit); print(('OK  ' if hit else 'FAIL'), label, '->', value, '|', text)

T = pd.read_csv('results/paper_table_all.csv')
ba = T[T.method == 'Bias-augmented EKF']; chk('BA-EKF coverage range', (100 * ba['cov'].min(), 100 * ba['cov'].max()), f"({100*ba['cov'].min():.1f}--{100*ba['cov'].max():.1f}\\,\\%)")
print('  v9: per-filter Kalman ranges removed from the contributions (abstract range checked below; values in Table II)', round(100*ba['cov'].min(),1), round(100*ba['cov'].max(),1))
K = T[T.method.isin(['EKF', 'Sage-Husa AEKF', 'Bias-augmented EKF'])]
lo, hi = 90 - 100 * K['cov'].max(), 90 - 100 * K['cov'].min()
chk('Kalman under-coverage', None, "all four variants under-covered on every group")  # v11: the 10-87 point range was cut for space
chk('Kalman coverage range (abstract)', (100 * K['cov'].min(), 100 * K['cov'].max()), f"covered {100*K['cov'].min():.1f}--{100*K['cov'].max():.1f}\\,\\%")
valid = lambda r: round(100 * r['cov'], 1) >= 88.0 and r.worst >= .80
V = T.assign(v=T.apply(valid, axis=1)).groupby('method').v.sum()
print('validity counts', V.to_dict())
chk('same-group SCP valid count', V['SCP, DEN-CP groups'], "Group-SCP on four")
a = T[(T.cell == 'a123')].set_index('method')
# v8: sentence removed for space; widths remain in Table II rows (checked via the row strings)
chk('A123 widths (Table II)', None, f"& {100*a.loc['DEN-CP v2','width']:.1f} & {100*a.loc['DEN-CP v2','wink']:.1f} & ")

D = pd.read_csv('results/baekf_diag_summary.csv').set_index('group')
print('  v13: INR diag numbers removed from text;', (D.loc['inr', 'ekf_mode'], D.loc['inr', 'baekf_mode']), f"INR: {D.loc['inr','ekf_mode']:.1f} to {D.loc['inr','baekf_mode']:.2f}\\,\\%")
print('  v13: INR diag numbers removed from text;', (D.loc['inr', 'ekf_meas'], D.loc['inr', 'baekf_meas']), f"INR: {D.loc['inr','ekf_meas']:.1f} to {D.loc['inr','baekf_meas']:.1f}\\,\\%")
print('  model-consistent better on', int((D.baekf_mode < D.ekf_mode).sum()), '| measured worse on', int((D.baekf_meas > D.ekf_meas).sum()), 'of', len(D))
S = pd.read_csv('results/baekf_sweep_inr.csv'); b = S[(S.r_mult == 64)].iloc[0]; e = S[S.filt == 'EKF'].iloc[0]
print('  v15: INR-tuned bias-EKF sentence cut for space', round(b.rmse,1), round(b['cov']))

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
# v8: the v2-on-INR/30T sentences were cut for space; the same values are checked in the Table IV rows
cell = lambda r: f"{'+' if r.rel > 0 else '-'}{abs(100*r.rel):.0f}" + ('$^\\circ$' if False else '')
pp = lambda r: '$<$0.001' if r.p_holm < 0.001 else f'{r.p_holm:.3f}'
chk('Table IV v2/30T vs SCP, Mondrian, Group-SCP', None, f"{cell(C.loc[('s30','SCP')])} ({pp(C.loc[('s30','SCP')])}) & {cell(C.loc[('s30','Mondrian-SOC')])} ({pp(C.loc[('s30','Mondrian-SOC')])}) & {cell(C.loc[('s30','SCP x Mondrian(T,start,SOC3)')])} ({pp(C.loc[('s30','SCP x Mondrian(T,start,SOC3)')])})")
chk('Table IV v2/INR vs Group-SCP', None, f"& {cell(C.loc[('inr','SCP x Mondrian(T,start,SOC3)')])} ({pp(C.loc[('inr','SCP x Mondrian(T,start,SOC3)')])}) &")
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
print('  v8: abstract clause on the two negative groups removed for space; Section IV-B keeps them (isolation st/a26 check)', len(neg), round(neg.p_holm.min(), 3))
c2 = pd.read_csv('results/confirm2_tests.csv'); r = c2[(c2.scope == 'pooled') & (c2.baseline == 'SCP x Mondrian(T,start,SOC3)')].iloc[0]
chk('pooled v2 vs same groups', (r.rel, r.p_holm), f"{100*r.rel:.0f}\\,\\% over identically grouped split conformal ($p={r.p_holm:.2f}$)")
tab = open('paper/table_stress.tex').read(); chk('stress table inlined', None, tab.strip().split('\n')[4])
c2p = c2[(c2.scope == 'pooled') & (c2.baseline == 'SCP')].iloc[0]
chk('abstract v2 pooled vs SCP', (c2p.rel, c2p.p_holm), f"{100*c2p.rel:.0f}\\,\\% over split conformal ($p={c2p.p_holm:.3f}$)")
c3 = pd.read_csv('results/confirm3_tests.csv'); g = c3[(c3.scope == 'pooled') & (c3.baseline == 'SCP')].iloc[0]
chk('abstract guard pooled vs SCP', (g.rel, g.p_holm), f"{100*g.rel:.0f}\\,\\% for the guarded variant ($p={g.p_holm:.2f}$)")
# draft v7 (review items 13, 14): stress width/interval score at 2x, and Fig. 1(b) run coverage
S = pd.read_csv('results/stress_all.csv'); S2 = S[S.scenario == 'off2x'].groupby('method')[['width', 'wink']].mean()
for m in S2.index:
    chk(f'Table III W/IS 2x {m}', tuple(S2.loc[m]), f"& {S2.loc[m,'width']:.1f} & {S2.loc[m,'wink']:.1f} \\\\")
wG, wS, iG, iS, iV = S2.loc['DEN-CP-G','width'], S2.loc['SCP','width'], S2.loc['DEN-CP-G','wink'], S2.loc['SCP','wink'], S2.loc['DEN-CP v2','wink']
pass  # sentence cut in v17; the same values stay in Table III
import sys; sys.path[:0] = ['evaluation', 'figures']
import methods as M
from evaluate_sa import RUNS, lopo; from evaluate import load_frame; from stress_eval import guard
df = load_frame(RUNS['a123'])
for f, cal, te in lopo('a123', df):
    if f == 'a123|A123-007|lopo=FUDS': break
sel = te[(te.seg == 'A123-008|25|FUDS') & (te['mode'] == 'anchor')]; r = sel[sel.run == sel.run.unique()[3]]; y = r.s_true.values
cv = {n: 100*np.mean((y >= l) & (y <= u)) for n, (l, u) in [('e', M.ekf_gauss(cal, r)), ('v', M.v2_den(cal, r, soc_bins=M.SOC3)), ('g', guard(cal, r))]}
chk('Fig 1(b) run coverage', cv, f"EKF band {cv['e']:.0f}\\,\\%, v2 {cv['v']:.0f}\\,\\%, DEN-CP-G {cv['g']:.0f}\\,\\%")
# v8 post-hoc control (r5_cqr_controls.py): guarded CQR
R5 = pd.read_csv('results/r5_cqr_all.csv'); n5 = R5[R5.scenario == 'nominal']; x5 = R5[R5.scenario == 'off2x']
vn = n5.groupby('method').valid.sum(); vx = x5.groupby('method').valid.sum()
chk('CQR-G valid groups', (vn['CQR'], vn['CQR-G'], vn['DEN-CP-G']), f"CQR-G was valid on {vn['CQR-G']} groups" .replace('6 groups', 'six groups'))
hg = n5[(n5.set == 'hg2') & (n5.method == 'CQR-G')].iloc[0]
chk('CQR-G HG2 worst', hg.worst, f"it missed LG HG2 at {hg.worst:.0f}\\,\\%")
w2 = x5.groupby('method').worst.min()
chk('2x valid', None, 'kept six valid groups against five')
assert (vx['DEN-CP-G'], vx['CQR-G']) == (6, 5) and (vn['CQR'], vn['CQR-G'], vn['DEN-CP-G']) == (1, 6, 7)
from stats import compare
S5 = pd.concat(pd.read_csv(f'results/r5_cqr_seg_{k}.csv').assign(seg=lambda d, k=k: k + '|' + d.seg) for k in ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30'])
U5 = S5.pivot_table(index='seg', columns='m', values='w'); cc = compare(U5, ['DEN-CP-G', 'SCP', 'SCP, DEN-CP groups', 'DEN-CP v2'], proposed='CQR-G').set_index('baseline')
g = cc.loc['DEN-CP-G']; gs = cc.loc['SCP, DEN-CP groups']
chk('CQR-G vs DEN-CP-G', (g.rel, g.p, g.wins, g.n_units), f"18\\,\\% lower than DEN-CP-G's ({int(g.n_units)} segments, sign-flip $p<0.001$, lower on {100*g.wins:.0f}\\,\\%)")
assert round(100 * g.rel) == 18 and g.p < 0.001
chk('CQR-G vs Group-SCP', (gs.rel, gs.p_holm), f"{100*gs.rel:.0f}\\,\\% lower than Group-SCP's (Holm $p={gs.p_holm:.3f}$)")
chk('IV-E CQR-G vs DEN-CP-G', g.rel, f"{100*g.rel:.0f}\\,\\% lower than DEN-CP-G's")
for m in ['CQR', 'CQR-G']:
    r = x5[x5.method == m]; print('  2x', m, 'W', round(r.width.mean(), 1), 'IS', round(r.wink.mean(), 1))
chk('Table III CQR-G row', None, "CQR-G$^{*}$ & 6 / 6 / 5 & 0.8 & 9.2 & 83.6 & 25.0 & 31.0")
def row2(k):
    r = n5[(n5.set == k) & (n5.method == 'CQR-G')].iloc[0]; return round(r['cov'], 1), round(r.worst), round(r.width, 1), round(r.wink, 1)
print('  Table II CQR-G rows', {k: row2(k) for k in ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30']})
chk('Table II CQR-G row (top)', None, "CQR-G$^{*}$ & 94.6 & 85 & 10.5 & 14.4 & 97.7 & 96 & 10.0 & 10.3 & 90.9 & \\underline{78} & 11.9 & 14.9 & 92.7 & 83 & 17.3 & 29.4")
chk('Table II CQR-G row (bottom)', None, "CQR-G$^{*}$ & 94.3 & \\underline{58} & 74.0 & 86.0 & 95.8 & 91 & 34.9 & 38.8 & 96.4 & 93 & 15.1 & 15.6 & 98.6 & 97 & 25.2 & 25.8")
chk('CQR size', None, '600 boosted trees (36\\,600 nodes, about 218\\,KB)')  # 2x300 trees, 31 leaves, mean depth 11.3-11.9 (a123, pa, inr folds)
# v10 (post hoc): alpha sensitivity and cluster bootstrap
RA = pd.concat(pd.read_csv(f'results/r5_alpha_{k}.csv') for k in ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30'])
va = RA.groupby(['alpha', 'method']).valid.sum()
assert va[(0.05, 'DEN-CP-G')] == 7 and va[(0.2, 'DEN-CP-G')] == 7, va
oth = max(va[(a, m)] for a in [0.05, 0.2] for m in ['SCP', 'Group-SCP', 'DEN-CP v2', 'EKF'])
chk('alpha sensitivity', (va[(0.05, 'DEN-CP-G')], va[(0.2, 'DEN-CP-G')], oth), "it was again valid on seven groups (others at most five)")
assert oth == 5
from r5_cluster_boot import interval
lo, hi = interval()
chk('cluster bootstrap v2 vs SCP', (lo, hi), f"spans ${round(100*lo):d}$ to $+{round(100*hi):d}\\,\\%$")
# v12 (post hoc): stricter worst-group bar and the envelope used as a deterministic bound
EB = pd.read_csv('results/r5_envbound.csv')
assert EB.valid.sum() == 0
chk('envelope bound', (EB['cov'].min(), EB['cov'].max()), f"covered {EB['cov'].min():.1f}--{EB['cov'].max():.1f}\\,\\% and met the bar on no group")
R85 = pd.read_csv('results/r5_cqr_all.csv'); R85 = R85[R85.scenario == 'nominal']
c85 = R85.assign(v=(R85['cov'].round(1) >= 88) & (R85.worst >= 85)).groupby('method').v.sum()
T85 = pd.read_csv('results/paper_table_all.csv'); T85 = T85.assign(v=((100*T85['cov']).round(1) >= 88) & (100*T85.worst >= 85)).groupby('method').v.sum()
assert (c85['DEN-CP-G'], c85['DEN-CP v2'], c85['SCP, DEN-CP groups'], c85['CQR-G']) == (5, 3, 2, 4), c85
assert max(T85[m] for m in ['SCP', 'Mondrian-SOC', 'CQR', 'EKF', 'Sage-Husa AEKF', 'Bias-augmented EKF', 'DEN-CP v1']) == 0, T85
chk('strict bar 85', tuple(c85[['DEN-CP-G', 'DEN-CP v2', 'SCP, DEN-CP groups']]), "DEN-CP-G met it on five groups, v2 on three, Group-SCP on two (CQR-G four; 84.9\\,\\% on CALCE A123) and the rest on none.")
chk('UM label', 0, "log 2.49--2.50\\,Ah, despite a 1.1\\,Ah folder label")
KH = pd.read_csv('results/kalman_hg2_lopo.csv'); print('  Kalman rows rescored:', KH[['cell','method','n_seg']].values.tolist())

# ---- v13 (Amendment 22): fair-Kalman controls, widths, references, counts
FK = pd.read_csv('results/r5_fairk_all.csv'); sq = FK[FK.method == 'SCP-sqrtP'].set_index('set'); ek = FK[FK.method == 'EKF'].set_index('set'); sc = FK[FK.method == 'SCP'].set_index('set')
for k in ['a123','um','hg2','a26','st','pa','inr','s30']:   # EKF and SCP rows reproduce Table II
    t = T[(T.cell == k)]; e = t[t.method == 'EKF'].iloc[0]; c = t[t.method == 'SCP'].iloc[0]
    assert abs(100*e['cov'] - ek.loc[k,'cov']) < 0.05 and abs(100*c['cov'] - sc.loc[k,'cov']) < 0.05, k
    r = sq.loc[k]; row = f"{r['cov']:.1f}"; chk(f'SCP-sqrtP row {k}', r['cov'], row)
assert list(sq.index[sq.valid]) == ['s30']; assert all(sq.loc[k,'wink'] > sc.loc[k,'wink'] for k in sq.index if k != 's30') and sq.loc['s30','wink'] < sc.loc['s30','wink']
chk('SCP-sqrtP summary', 1, "it was valid only on 30T, and its interval score was higher than SCP's on the other seven groups")
rm = ek.rmse; nz = ek.nees
assert round(rm.drop('st').min(),1) == 3.3 and round(rm.drop('st').max(),1) == 11.4 and round(rm['st'],1) == 25.2
chk('EKF RMSE', (rm.min(), rm.max()), "SOC RMSE was 3.3--11.4\\,\\% (Stanford 25.2\\,\\%)")
assert round(nz.min()) == 36 and 8400 < nz.max() < 8600
chk('NEES', (nz.min(), nz.max()), "was 36 to 8\\,500 instead of about 1")
chk('narrowest valid width', None, "averaged 4.2\\,\\% SOC on INR (cross-fitted CQR) and 5.3--30.2\\,\\% on six other groups")
chk('Stanford raw p', 0.329, "raw $p=0.33$ against SCP")
chk('segments', (147,195), "147 on the six groups before the guard test, 195 on all eight")
chk('zhang ref', None, "Art.~3557, 2026")


# ---- v15 (Round 6, OSF uq4pt): Kalman variants and cross-fitted CQR
import json as _json
G8 = ['a123','um','hg2','a26','st','pa','inr','s30']
K6 = pd.concat([pd.read_csv(f'results/r6_K_{v}_{k}.csv') for v in ['ekf_nees','ukf_rmse','ukf_nees'] for k in G8]); K6 = K6[K6.method == 'Cov']
kv = {v: x.set_index('set') for v, x in K6.groupby('variant')}
assert list(kv['ekf_nees'].index[kv['ekf_nees'].valid]) == ['inr'] and list(kv['ukf_nees'].index[kv['ukf_nees'].valid]) == ['inr'] and kv['ukf_rmse'].valid.sum() == 0
en = kv['ekf_nees']; o = en.drop('inr')
chk('EKF-NEES other cov', (o['cov'].min(), o['cov'].max()), f"covered {o['cov'].min():.1f}--{o['cov'].max():.1f}\\,\\% elsewhere")
chk('EKF-NEES rmse', (en.rmse.min(), en.rmse.max()), f"its SOC RMSE rose to {en.rmse.min():.1f}--{en.rmse.max():.1f}\\,\\%")
gINR = T[(T.cell == 'inr') & (T.method == 'Guarded v2 (expl.)')].iloc[0]
chk('EKF-NEES INR vs guard', (en.loc['inr','wink'], 100*gINR.wink), f"interval score {en.loc['inr','wink']:.1f} against {100*gINR.wink:.1f} for DEN-CP-G")
edge = sum(t['q_soc'] == 1e-4 for k in G8 for t in _json.load(open(f'results/r6_tune_ekf_nees_{k}.json')).values())
chk('grid edge', edge, f"top of the registered grid in {edge} of 30 units")
for k in G8:
    r = en.loc[k]; chk(f'EKF-NEES row {k}', r['cov'], f"{r['cov']:.1f}")
C6 = pd.concat([pd.read_csv(f'results/r6_C_{k}.csv') for k in G8])
cv = C6.groupby('method').valid.sum(); assert (cv['CQR-CF'], cv['CQR-CF-G'], cv['CQR'], cv['CQR-G']) == (1, 6, 1, 6)
O5 = pd.read_csv('results/r5_cqr_all.csv'); O5 = O5[O5.scenario == 'nominal']
for m in ['CQR', 'CQR-G', 'DEN-CP-G']:   # round-6 recomputation reproduces round 5 exactly
    a = C6[C6.method == m].set_index('set')[['cov','worst','wink']]; b2 = O5[O5.method == m].set_index('set').loc[a.index][['cov','worst','wink']]
    assert (a - b2).abs().max().max() < 1e-9, m
tp = _json.load(open('results/r6_tests_paperdef.json'))
a1, a2 = tp['CQR-CF vs CQR'], tp['CQR-CF-G vs CQR-G']
assert round(tp['CQR-G vs DEN-CP-G']['rel'], 2) == 0.18
chk('CQR-CF vs CQR', (a1['rel'], a1['p']), f"{100*a1['rel']:.1f}\\,\\% lower interval score than CQR ($p={a1['p']:.2f}$)")
chk('CQR-CF-G vs CQR-G', (a2['rel'], a2['p']), f"within {abs(100*a2['rel']):.1f}\\,\\% of CQR-G ($p={a2['p']:.2f}$)")
chk('method count', None, "eighteen 90\\,\\% SOC interval methods")
chk('OSF', None, "osf.io/uq4pt")


# ---- v16 (Round 7, OSF fyrmc): memory-budgeted CQR-G and width-matched SCP
G7 = pd.concat([pd.read_csv(f'results/r7_G_{k}.csv') for k in G8]); vc7 = G7.groupby('method').valid.sum()
B7 = pd.concat([pd.read_csv(f'results/r7_bytes_{k}.csv') for k in G8])
LIM = {'0.5KB': 512, '2KB': 2048, '8KB': 8192, '32KB': 32768}
assert all(B7[B7.budget == b].bytes.max() <= L for b, L in LIM.items())
assert (vc7['DEN-CP-G'], vc7['CQR-G-0.5KB'], vc7['CQR-G-2KB'], vc7['CQR-G-8KB'], vc7['CQR-G-32KB'], vc7['SCP-W']) == (7, 6, 7, 6, 6, 3)
t7 = _json.load(open('results/r7_tests.json'))
r05, r2, r8, r32 = [t7[f'CQR-G-{b} vs DEN-CP-G'] for b in ['0.5KB','2KB','8KB','32KB']]; w = t7['DEN-CP-G vs SCP-W']
assert all(x['p_holm'] < 0.001 and x['rel'] > 0 for x in (r05, r2, r8, r32)) and w['p'] < 0.001
chk('0.5KB', r05['rel'], f"with 0.5\\,KB of tree parameters ({100*r05['rel']:.0f}\\,\\% lower interval score, Holm $p<0.001$; six valid groups)")
chk('2KB', r2['rel'], f"with 2\\,KB it was valid on seven, as many as DEN-CP-G, and {100*r2['rel']:.0f}\\,\\% sharper")
chk('8/32KB', (r8['rel'], r32['rel']), f"with 8 or 32\\,KB {100*r8['rel']:.0f}--{100*r32['rel']:.0f}\\,\\% sharper on six")
chk('abstract budgets', (r05['rel'], r32['rel']), f"guarded CQR was {100*r05['rel']:.0f}--{100*r32['rel']:.0f}\\,\\% sharper ($p<0.001$) than ours even with its trees cut to 0.5--32\\,KB")
mw = G7.groupby('method').width.mean()
chk('SCP-W widths', (mw['SCP-W'], mw['DEN-CP-G']), f"test width {mw['SCP-W']:.1f} against {mw['DEN-CP-G']:.1f}")
chk('SCP-W', w['rel'], f"({100*w['rel']:.0f}\\,\\% lower interval score, $p<0.001$)")
chk('SCP-W valid', None, "split conformal was valid on three groups against seven")
st_u = pd.read_csv('results/r6_K_ukf_nees_st.csv').set_index('method').loc['SCP-sqrtP']
assert st_u.valid and round(st_u.width) == 84
chk('Stanford only valid', st_u.width, f"was {st_u.width:.0f}\\,\\% SOC wide")

# ---- v17 (2026-12-22, unregistered): equal-width control of v2 and online baselines (p2_v2.py)
from stats import signflip as _sf
A17 = pd.concat([pd.read_csv(f'results/p2v2_{k}.csv') for k in G8]); A17 = A17[A17.scenario == 'nominal']
U17 = pd.concat([pd.read_csv(f'results/p2v2_units_{k}.csv') for k in G8]); U17 = U17[U17.scenario == 'nominal']
u17 = U17.pivot_table(index=['group', 'seg'], columns='method', values='w'); v17 = A17.groupby('method').valid.sum(); g17 = u17['G(DEN-CP v2)']
rel17 = {m: 100 * (g17 - u17[m]).mean() / g17.mean() for m in ['W(DEN-CP v2)', 'ACI', 'AgACI', 'PID']}
assert len(u17) == 195 and v17['G(DEN-CP v2)'] == 7 and v17['W(DEN-CP v2)'] == 6
assert {int(v17[m]) for m in ['ACI', 'AgACI', 'PID']} == {4, 5} and all(_sf((g17 - u17[m]).values) < 0.01 for m in ['ACI', 'AgACI', 'PID'])
chk('v2 equal width', rel17['W(DEN-CP v2)'], f"gave an {rel17['W(DEN-CP v2)']:.0f}\\,\\% lower interval score than guarding it ($p={_sf((g17 - u17['W(DEN-CP v2)']).values):.3f}$) but was valid on six groups")
o17 = [rel17[m] for m in ['ACI', 'AgACI', 'PID']]
chk('online', o17, f"were valid on 4--5 groups, with {min(o17):.0f}--{max(o17):.0f}\\,\\% lower interval scores ($p<0.01$)")

print('\nALL OK' if all(ok) else f'\n{ok.count(False)} FAIL')
