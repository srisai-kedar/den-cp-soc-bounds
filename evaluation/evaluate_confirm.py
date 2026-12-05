"""Confirmatory evaluation with the frozen method (Amendment 4 protocol)."""
import sys, os, pickle
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'baselines'))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import methods as M
from evaluate import load_frame, winkler, METHODS
ROOT = os.path.join(os.path.dirname(__file__), '..')
CAL_PROFILES = {'um': ['DST', 'FUDS', 'UDDS', 'WLTS', 'US06'], 'hg2': ['UDDS', 'HWFET', 'LA92', 'US06']}


def gru_fold(key, cal, te, runs_by_id, Qmap, n_members=5, epochs=15):
    import de_gru as D
    tr_ids = cal[cal.run_idx % 4 == 0].run_key.unique()
    tr = [runs_by_id[i] for i in tr_ids]
    nets = [D.train(tr, None, s, epochs=epochs, Qmap=Qmap) for s in range(n_members)]
    need = pd.concat([cal[cal.run_idx % 4 == 2], te]).run_key.unique()
    preds = D.predict(nets, [runs_by_id[i] for i in need], None, Qmap=Qmap)
    return {i: p for i, p in zip(need, preds)}


def attach(d, P):
    mu = np.empty(len(d)); var = np.empty(len(d))
    for rk, idx in d.groupby('run_key').indices.items():
        mu[idx], var[idx] = P[rk][0], np.maximum(P[rk][1], 1e-10)
    return d.assign(g_mu=mu, g_var=var)


def main(key):
    runs = pickle.load(open(f'{ROOT}/results/confirm_runs_{key}.pkl', 'rb'))
    for r in runs:
        r['run_key'] = r['seg'] + '#' + r['run']
    runs_by_id = {r['run_key']: r for r in runs}
    Qmap = {T: m.Q for T, m in pickle.load(open(f'{ROOT}/results/confirm_models_{key}.pkl', 'rb'))['models'].items()}
    df = load_frame([f'{ROOT}/results/confirm_runs_{key}.pkl'])
    out = []
    for p in CAL_PROFILES[key]:
        fold = f'{key}|cal={p}'
        cal = df[(df.profile == p) & (df.run_idx % 2 == 0)]
        te = df[(df.profile != p) & (df.run_idx % 2 == 1)]
        P = gru_fold(key, cal, te, runs_by_id, Qmap)
        cal_g = attach(cal[cal.run_idx % 4 == 2], P).assign(gru_cal=True)
        te_g = attach(te, P)
        meths = {**METHODS, 'SCP-Mondrian(T,start)': M.scp_temp, 'DE-GRU': M.degru, 'DE-GRU+CP': M.degru_cp}
        base = te[['seg', 'temp', 'profile', 'family', 'mode', 'run', 's_true', 's_hat']].copy()
        base['fold'] = fold
        for name, f in meths.items():
            if 'GRU' in name:
                l, u = f(cal_g, te_g)
            else:
                l, u = f(cal, te)
            y = te.s_true.values
            r = base.copy(); r['method'] = name; r['lo'], r['hi'] = l, u
            r['cover'] = (y >= l) & (y <= u); r['width'] = u - l; r['wink'] = winkler(l, u, y)
            out.append(r)
            print(fold, name, f"cov={r.cover.mean():.3f} width={r.width.mean()*100:.2f} wink={r.wink.mean()*100:.2f}", flush=True)
    pd.concat(out, ignore_index=True).to_parquet(f'{ROOT}/results/points_confirm_{key}.parquet')


if __name__ == '__main__':
    main(sys.argv[1])
