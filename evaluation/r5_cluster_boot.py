"""EXPLORATORY (post hoc): two-level bootstrap of the pooled v2 gain over SCP (Table IV row 'v2 / pooled'),
resampling datasets (a26, pa, st) and then segments within each, 4000 draws, seed 2027.
Output: printed 95 % interval of 1 - mean(W_v2) / mean(W_SCP)."""
import numpy as np, pandas as pd, os
ROOT = os.path.join(os.path.dirname(__file__), '..')


def interval(b='SCP', p='DEN-CP v2', B=4000, seed=2027):
    rng = np.random.default_rng(seed)
    U = pd.read_csv(f'{ROOT}/results/confirm2_units.csv'); sets = U.set.unique(); g = {s: U[U.set == s] for s in sets}; out = []
    for _ in range(B):
        X = pd.concat([g[s].sample(len(g[s]), replace=True, random_state=int(rng.integers(1e9))) for s in rng.choice(sets, len(sets))])
        out.append(1 - X[p].mean() / X[b].mean())
    return np.percentile(out, [2.5, 97.5])


if __name__ == '__main__':
    print(np.round(100 * interval(), 1))
