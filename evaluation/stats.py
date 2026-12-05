"""Paired inference at the test-segment level (pre-registered primary endpoint)."""
import sys, numpy as np, pandas as pd, pyarrow.parquet as pq

PROPOSED = 'DEN-CP'


def unit_table(path, metric='wink'):
    t = pq.read_table(path, columns=['method', 'seg', 'fold', metric]).to_pandas()
    # mean over runs/time inside (segment, fold), then over folds -> one value per test segment
    u = t.groupby(['method', 'seg', 'fold'])[metric].mean().groupby(['method', 'seg']).mean()
    return u.unstack('method')


def signflip(d, n=100_000, seed=0):
    rng = np.random.default_rng(seed)
    d = np.asarray(d); obs = abs(d.mean())
    s = rng.choice([-1, 1], size=(n, len(d)))
    null = np.abs((s * d).mean(1))
    return (1 + (null >= obs).sum()) / (n + 1)


def boot_ci(d, n=20_000, seed=1):
    rng = np.random.default_rng(seed); d = np.asarray(d)
    b = rng.choice(d, size=(n, len(d))).mean(1)
    return np.percentile(b, [2.5, 97.5])


def holm(p):
    p = np.asarray(p); o = np.argsort(p); m = len(p)
    adj = np.empty(m); run = 0
    for i, j in enumerate(o):
        run = max(run, (m - i) * p[j]); adj[j] = min(1, run)
    return adj


def compare(U, baselines, proposed=PROPOSED):
    rows = []
    for b in baselines:
        d = (U[b] - U[proposed]).dropna()          # positive favours the proposed method
        rows.append(dict(baseline=b, n_units=len(d), mean_base=U[b].mean(), mean_prop=U[proposed].mean(),
                         diff=d.mean(), rel=d.mean() / U[b].mean(), ci_lo=boot_ci(d)[0], ci_hi=boot_ci(d)[1],
                         wins=(d > 0).mean(), p=signflip(d)))
    r = pd.DataFrame(rows)
    r['p_holm'] = holm(r.p.values)
    return r


if __name__ == '__main__':
    path = sys.argv[1]
    U = unit_table(path)
    base = [c for c in U.columns if c != PROPOSED]
    pd.set_option('display.width', 220)
    print(compare(U, base).round(4).to_string())
