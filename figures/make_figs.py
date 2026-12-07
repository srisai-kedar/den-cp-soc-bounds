"""Publication figures (IEEE column width 3.5 in, vector PDF + 300-dpi PNG).
Categorical palette (validated, light mode) in fixed slot order; markers as secondary encoding."""
import sys, os, pickle
import numpy as np, pandas as pd, pyarrow.parquet as pq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, f'{ROOT}/src'); sys.path.insert(0, f'{ROOT}/evaluation')

C = dict(blue='#257de0', orange='#f47230', aqua='#00b894', yellow='#f2a600', magenta='#ee7fac', green='#008a17')
METH_STYLE = {  # fixed entity -> colour/marker (never by rank)
    'DEN-CP': (C['blue'], 'o', 'DEN-CP (ours)'),
    'SCP': (C['orange'], 's', 'SCP'),
    'Mondrian-SOC': (C['aqua'], '^', 'Mondrian-SOC'),
    'CQR': (C['yellow'], 'D', 'CQR'),
    'EKF-3s': (C['magenta'], 'v', 'EKF $\\pm1.645\\sqrt{P}$'),
}
TXT, GRID = '#191919', '#d9d9d9'
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['DejaVu Serif'], 'font.size': 8,
                     'axes.labelsize': 8, 'axes.titlesize': 8, 'legend.fontsize': 7,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.edgecolor': '#666666',
                     'axes.linewidth': 0.6, 'lines.linewidth': 1.4, 'axes.grid': True,
                     'grid.color': GRID, 'grid.linewidth': 0.4, 'axes.axisbelow': True,
                     'pdf.fonttype': 42, 'savefig.dpi': 300})


def save(fig, name):
    fig.savefig(f'{ROOT}/figures/{name}.pdf', bbox_inches='tight')
    fig.savefig(f'{ROOT}/figures/{name}.png', bbox_inches='tight')
    plt.close(fig)


def fig_motivation():
    """(a) OCV slope for the three cells; (b) one test run: error vs EKF band vs DEN-CP band."""
    from data import calce_ocv
    import methods as M
    from evaluate import load_frame, folds
    fig, ax = plt.subplots(2, 1, figsize=(3.5, 3.9), gridspec_kw=dict(height_ratios=[1, 1.25], hspace=0.75))
    g, o, vd, vc, _ = calce_ocv('007', '25')
    um = pickle.load(open(f'{ROOT}/results/confirm_models_um.pkl', 'rb'))['models'][25]
    hg = pickle.load(open(f'{ROOT}/results/confirm_models_hg2.pkl', 'rb'))['models'][25]
    for (name, grid, ocv), col, mk in [(('A123 LFP', g, vd), C['blue'], 'o'), (('UM LFP', um.soc_grid, um.ocv), C['aqua'], '^'),
                                       (('LG HG2 NMC', hg.soc_grid, hg.ocv), C['orange'], 's')]:
        h = 0.03                                            # slope over +-3 % SOC (what the EKF sees)
        sl = np.abs(np.interp(grid + h, grid, ocv) - np.interp(grid - h, grid, ocv)) / (2 * h) * 10
        sl = np.maximum(sl, 0.05)
        k = (grid > 0.04) & (grid < 0.96)
        ax[0].semilogy(grid[k] * 100, sl[k], color=col, label=name, marker=mk, markevery=18, ms=3.5)
    ax[0].axvspan(30, 70, color='#efefef', zorder=0)
    ax[0].text(50, 0.07, 'LFP plateau', ha='center', fontsize=7, color='#666666')
    ax[0].set_xlabel('SOC (%)'); ax[0].set_ylabel('OCV slope (mV/%)'); ax[0].set_ylim(0.04, 60)
    ax[0].legend(loc='upper center', ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.22), handlelength=1.6)
    ax[0].set_title('(a)', loc='left', x=-0.20, y=1.04)
    # (b) example run: v2 and the guard, in their leave-one-profile-out fold (test profile FUDS, A123-007 -> 008)
    sys.path.insert(0, f'{ROOT}/evaluation')
    from evaluate_sa import RUNS, lopo
    from stress_eval import guard
    df = load_frame([f'{ROOT}/{x}' for x in RUNS['a123']])
    for fold, cal, te in lopo('a123', df):
        if fold == 'a123|A123-007|lopo=FUDS':
            break
    sel = te[(te.seg == 'A123-008|25|FUDS') & (te['mode'] == 'anchor')]
    run = sel.run.unique()[3]
    r = sel[sel.run == run]
    t = r.t.values / 60
    e = (r.s_hat - r.s_true).values * 100
    l, u = guard(cal, r); ax[1].fill_between(t, (l - r.s_true) * 100, (u - r.s_true) * 100, color=C['aqua'], alpha=0.22, lw=0, label='DEN-CP-G')
    l, u = M.ekf_gauss(cal, r); ax[1].fill_between(t, (l - r.s_true) * 100, (u - r.s_true) * 100, color=C['magenta'], alpha=0.30, lw=0, label='EKF $\\pm1.645\\sqrt{P}$')
    l, u = M.v2_den(cal, r, soc_bins=M.SOC3); ax[1].plot(t, (l - r.s_true) * 100, color=C['blue'], lw=1.2, label='DEN-CP v2'); ax[1].plot(t, (u - r.s_true) * 100, color=C['blue'], lw=1.2)
    ax[1].plot(t, e, color=TXT, lw=1.0, label='SOC error of EKF')
    ax[1].axhline(0, color='#999999', lw=0.5)
    ax[1].set_xlabel('time since full charge (min)'); ax[1].set_ylabel('bound $-$ true SOC (%)')
    ax[1].set_ylim(-12, 12)
    ax[1].legend(loc='upper center', ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.30), handlelength=1.6)
    ax[1].set_title('(b)', loc='left', x=-0.20, y=1.04)
    save(fig, 'fig1_motivation')


def fig_coverage():
    """Coverage by true-SOC region, development and confirmatory LFP sets."""
    fig, ax = plt.subplots(1, 2, figsize=(3.5, 2.2), sharey=True, gridspec_kw=dict(wspace=0.08))
    regs = ['0-10', '10-30', '30-70', '70-90', '90-100']
    for a, (path, title) in zip(ax, [('points_main.parquet', '(a) A123, cross-cell'), ('points_confirm_um.parquet', '(b) UM LFP, confirmatory')]):
        t = pq.read_table(f'{ROOT}/results/{path}', columns=['method', 's_true', 'cover']).to_pandas()
        t = t[t.method.isin(METH_STYLE)]
        t['sreg'] = pd.cut(t.s_true, [-1, .1, .3, .7, .9, 2], labels=regs)
        c = t.groupby(['method', 'sreg'], observed=True).cover.mean().unstack('sreg')[regs]
        for m in ['EKF-3s', 'SCP', 'Mondrian-SOC', 'CQR', 'DEN-CP']:
            col, mk, lab = METH_STYLE[m]
            a.plot(range(5), c.loc[m].values * 100, color=col, marker=mk, ms=4, label=lab, lw=1.2 if m != 'DEN-CP' else 1.8)
        a.axhline(90, color=TXT, lw=0.7, ls=':')
        a.set_xticks(range(5)); a.set_xticklabels(['0-\n10', '10-\n30', '30-\n70', '70-\n90', '90-\n100'])
        a.set_xlabel('true SOC region (%)'); a.set_title(title, fontsize=7)
        a.set_ylim(30, 101)
    ax[0].set_ylabel('empirical coverage (%)')
    ax[0].text(4.1, 91.2, 'target', fontsize=6, ha='right', color='#666666')
    h, lab = ax[0].get_legend_handles_labels()
    fig.legend(h, lab, loc='upper center', ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.12), handlelength=1.6)
    save(fig, 'fig2_coverage')


def fig_mechanism():
    """Binned |error| vs envelope z: median and 90th percentile, three cells."""
    B = pd.read_csv(f'{ROOT}/results/mechanism_bins.csv')
    fig, ax = plt.subplots(figsize=(3.5, 2.0))
    for (name, col, mk) in [('A123 (dev)', C['blue'], 'o'), ('UM-LFP', C['aqua'], '^'), ('LG-HG2', C['orange'], 's')]:
        b = B[B.set == name]
        if b.empty: continue
        ax.plot(b.z_med * 100, b.ae_q90 * 100, color=col, marker=mk, ms=4, label=f'{name}, 90th pct.')
        ax.plot(b.z_med * 100, b.ae_med * 100, color=col, marker=mk, ms=3, ls='--', mfc='white', label=f'{name}, median')
    ax.set_xlabel('drift envelope $z$, decile median (% SOC)'); ax.set_ylabel('|SOC error| (%)')
    ax.set_yscale('log')
    ax.legend(ncol=2, frameon=False, fontsize=6, loc='upper left')
    save(fig, 'fig3_mechanism')




CELLS = [('a123', 'CALCE\nA123'), ('um', 'UM\n18650'), ('hg2', 'LG\nHG2'), ('a26', 'A123\n26650'), ('st', 'Stanf.\n49Ah'), ('pa', 'Pana.\n18650PF')]


def fig_validity():
    T = pd.read_csv(f'{ROOT}/results/paper_table_all.csv')
    cells = [(k, l.replace('Pana.\n18650PF', 'Pana.\nPF')) for k, l in CELLS] + [('inr', 'INR\n20R'), ('s30', 'Sams.\n30T')]
    def cov(k, m):
        return T[(T.cell == k) & (T.method == m)]['cov'].iloc[0] * 100
    # Kalman-covariance bounds share one hue (one family), told apart by marker
    sty = {'EKF': (C['magenta'], 'v', 'EKF'), 'Sage-Husa AEKF': (C['magenta'], 'x', 'AEKF'),
           'Bias-augmented EKF': (C['magenta'], '+', 'Bias-aug. EKF'),
           'CQR': (C['yellow'], 'D', 'CQR'), 'SCP': (C['orange'], 's', 'SCP'),
           'Mondrian-SOC': (C['aqua'], '^', 'Mondrian-SOC'), 'DEN-CP v2': (C['blue'], 'o', 'DEN-CP v2'),
           'Guarded v2 (expl.)': (C['green'], 'P', 'DEN-CP-G')}
    fig, ax = plt.subplots(figsize=(3.5, 2.55))
    off = dict(zip(sty, np.linspace(-0.34, 0.34, len(sty))))
    for m, (col, mk, lab) in sty.items():
        y = [cov(k, m) for k, _ in cells]
        ax.plot(np.arange(len(cells)) + off[m], y, ls='none', marker=mk, color=col, ms=4.0, mew=1.1, label=lab)
    ax.axhline(90, color=TXT, lw=0.7, ls=':'); ax.axhspan(88, 92, color='#efefef', zorder=0)
    for xv in (2.5, 5.5): ax.axvline(xv, color='#999999', lw=0.6, ls='--')
    for xc, txt in [(1.0, 'development'), (4.0, 'confirm. (v2)'), (6.5, 'confirm. (G)')]:
        ax.text(xc, 103, txt, ha='center', fontsize=6, color='#666666')
    ax.set_xticks(range(len(cells))); ax.set_xticklabels([c[1] for c in cells], fontsize=5.8)
    ax.set_ylabel('marginal coverage (%)'); ax.set_ylim(0, 108)
    ax.legend(ncol=4, frameon=False, fontsize=5.6, loc='upper center', bbox_to_anchor=(0.5, 1.24), handlelength=1.2, columnspacing=0.8)
    save(fig, 'fig4_validity')


def fig_segments():
    import pickle
    U = pd.read_csv(f'{ROOT}/results/exploratory_guard_units.csv')
    u = U.groupby(['set', 'seg', 'method']).wink.mean().unstack('method')
    g = ((u['SCP'] - u['DEN-CP v2']) / u['SCP'] * 100).rename('gain').reset_index()
    fig, ax = plt.subplots(figsize=(3.5, 2.1))
    rng = np.random.default_rng(0)
    for i, (k, lab) in enumerate(CELLS):
        y = g[g.set == k].gain.values
        x = i + rng.uniform(-0.18, 0.18, len(y))
        keep = ~g[g.set == k].seg.str.contains('A003').values
        ax.plot(x[keep], np.clip(y[keep], -150, 100), ls='none', marker='o', ms=2.8, color=C['blue'], alpha=0.75)
        ax.plot([i - 0.25, i + 0.25], [np.median(y)] * 2, color=TXT, lw=1.4)
    a003 = g[g.seg.str.contains('A003')].gain.iloc[0]
    ax.plot([3], [a003], ls='none', marker='D', ms=5, mfc='white', mec=C['orange'], mew=1.4, zorder=5)
    ax.annotate('A003 (2nd cell): capacity\n24 % below table,\ncoverage 25 %', xy=(3, a003), xytext=(2.62, 48), fontsize=6,
                color='#333333', arrowprops=dict(arrowstyle='-', color='#666666', lw=0.6))
    ax.text(-0.45, -146, 'points below -150 % clipped', fontsize=5.5, color='#666666')
    ax.axhline(0, color='#999999', lw=0.6); ax.axvline(2.5, color='#999999', lw=0.6, ls='--')
    ax.set_xticks(range(len(CELLS))); ax.set_xticklabels([c[1] for c in CELLS], fontsize=6.5)
    ax.set_ylabel('Winkler gain over SCP (%)'); ax.set_ylim(-155, 100)
    save(fig, 'fig5_segments')


if __name__ == '__main__':
    for f in sys.argv[1:] or ['fig_motivation', 'fig_coverage', 'fig_mechanism']:
        globals()[f](); print('done', f)
