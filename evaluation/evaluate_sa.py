"""Spec-adaptive DEN-CP (development; Amendment 10). Candidates fixed in advance: SA-v2, SA-v1."""
import sys, os, gc, pickle, zlib, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import methods as M, sim
from evaluate import load_frame, winkler
from evaluate_v2 import fold_iter
ROOT = os.path.join(os.path.dirname(__file__), '..')
DELTA_SOH = 0.02
RUNS = {'a123': ['results/runs_A123-007_to_A123-008.pkl', 'results/runs_A123-008_to_A123-007.pkl'], 'um': ['results/confirm_runs_um.pkl'],
        'hg2': ['results/confirm_runs_hg2.pkl'], 'a26': ['results/confirm2_runs_a26.pkl'], 'st': ['results/confirm2_runs_st.pkl'],
        'pa': ['results/confirm2_runs_pa.pkl'], 'inr': ['results/confirm3_runs_inr.pkl'], 's30': ['results/confirm3_runs_s30.pkl']}

def capacities(key):
    """(Q_true per segment, Q_table per (segment, model cell))"""
    if key == 'a123':
        segs = pickle.load(open('data/proc/calce_segments.pkl', 'rb')); Ms = pickle.load(open('data/proc/calce_models.pkl', 'rb'))
        qt = {f"{s['cell']}|{s['temp']}|{s['profile']}": s['Q'] for s in segs}
        qm = lambda seg, mc: Ms[(mc, int(seg.split('|')[1]))].Q
        return qt, qm
    src = {'um': ('confirm_segments', 'confirm_models_um'), 'hg2': ('confirm_segments', 'confirm_models_hg2'),
           'a26': ('confirm2_segments', 'confirm2_models_a26'), 'st': ('confirm2_segments', 'confirm2_models_st'),
           'pa': ('confirm2_segments', 'confirm2_models_pa'), 'inr': ('confirm3_segments', 'confirm3_models_inr'),
           's30': ('confirm3_segments', 'confirm3_models_s30')}[key]
    segs = pickle.load(open(f'data/proc/{src[0]}.pkl', 'rb'))[key]; Ms = pickle.load(open(f'results/{src[1]}.pkl', 'rb'))['models']
    qt = {f"{s['cell']}|{s['temp']}|{s['profile']}": s['Q'] for s in segs}
    return qt, (lambda seg, mc: Ms[int(seg.split('|')[1])].Q)

def frame(key):
    df = load_frame(RUNS[key])
    P = pickle.load(open(f'results/parts_runs_{key}.pkl', 'rb'))
    pm = {(p['seg'], p['run'], p.get('model_cell')): p for p in P}
    qt, qm = capacities(key)
    zB = np.empty(len(df)); zI = np.empty(len(df)); zm = np.empty(len(df)); eps = np.empty(len(df))
    for (seg, run, mc), idx in df.groupby(['seg', 'run', 'model_cell'], sort=False).indices.items():
        p = pm[(seg, run, mc if key == 'a123' else None)]
        assert len(p['zB']) == len(idx)
        zB[idx], zI[idx], zm[idx] = p['zB'], p['zI'], p['zm']
        u = np.random.default_rng(zlib.crc32(seg.encode())).uniform(-DELTA_SOH, DELTA_SOH)   # SOH estimator error, fixed per record
        q_soh = qt[seg] * (1 + u)
        eps[idx] = max(sim.EPS_Q, abs(qm(seg, mc) / q_soh - 1) + DELTA_SOH)
    df['z_sa'] = zB + (sim.G_MAX + eps) * zI + zm
    df['eps_cell'] = eps
    chk = zB + (sim.G_MAX + sim.EPS_Q) * zI + zm
    assert np.allclose(chk, df.z.values, atol=1e-9)
    return df

def lopo(key, df):
    if key in ('a123', 'um', 'hg2'):
        yield from fold_iter(key, df, 'lopo'); return
    if key == 'inr':
        bp = df.profile.str.split('_').str[0]
        for p in ['DST', 'FUDS', 'US06', 'BJDST']:
            yield p, df[(bp != p) & (df.run_idx % 2 == 0)], df[(bp == p) & (df.run_idx % 2 == 1)]
        return
    if key == 's30':
        for p in ['UDDS', 'HWFET', 'LA92', 'US06']:
            yield p, df[(df.profile != p) & (df.run_idx % 2 == 0)], df[(df.profile == p) & (df.run_idx % 2 == 1)]
        return
    for p in sorted(df.profile.unique()):
        yield p, df[(df.profile != p) & (df.run_idx % 2 == 0)], df[(df.profile == p) & (df.run_idx % 2 == 1)]

CAND = {'SCP': M.scp, 'DEN-CP v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3),
        'SA-v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3, zcol='z_sa'),
        'SA-v1': lambda c, t: M.den_cp(c, t, zcol='z_sa')}

def main(keys):
    for key in keys:
        df = frame(key); out = []
        for fold, cal, te in lopo(key, df):
            for n, f in CAND.items():
                l, u = f(cal, te); y = te.s_true.values
                out.append(pd.DataFrame(dict(method=n, seg=te.seg.values, fold=str(fold), temp=te.temp.values, fam=te.family.values,
                                             s=y, cover=(y >= l) & (y <= u), width=u - l, wink=winkler(l, u, y))))
        pd.concat(out).to_parquet(f'results/points_sa_{key}.parquet'); print(key, flush=True)
        del df, out; gc.collect()

if __name__ == '__main__':
    main(sys.argv[1:])
