"""Memory-light summary: per method overall, worst-group coverage, width, Winkler."""
import sys, pandas as pd, numpy as np, pyarrow.parquet as pq
COLS = ['method', 'temp', 's_true', 'family', 'cover', 'width', 'wink', 'seg', 'fold']
def summarize(path):
    t = pq.read_table(path, columns=COLS).to_pandas()
    t['tb'] = np.where(t.temp <= 0, 'cold', np.where(t.temp >= 40, 'hot', 'mild'))
    t['sreg'] = pd.cut(t.s_true, [-1, .1, .3, .7, .9, 2], labels=['0-10', '10-30', '30-70', '70-90', '90-100'])
    rows = []
    for m, d in t.groupby('method'):
        gs = {k: d.groupby(k, observed=True).cover.mean() for k in ['tb', 'sreg', 'family']}
        worst = min((v.min(), f'{k}={v.idxmin()}') for k, v in gs.items())
        nc = d.tb != 'cold'
        rows.append(dict(method=m, cov=d.cover.mean(), worst=worst[0], worst_at=worst[1],
                         width=d.width.mean(), width_nocold=d.width[nc].mean(),
                         wink=d.wink.mean(), wink_nocold=d.wink[nc].mean(),
                         cov_plateau=d.cover[(d.s_true > .3) & (d.s_true < .7)].mean()))
    return pd.DataFrame(rows).set_index('method')
if __name__ == '__main__':
    out = pd.concat([summarize(p) for p in sys.argv[1:]])
    pd.set_option('display.width', 250)
    print(out.round(3).sort_values('wink').to_string())
