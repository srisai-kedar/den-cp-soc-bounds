"""v2 CONFIRMATORY scoring (Amendment 5 protocol). Run once."""
import sys, os, gc, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
ROOT = os.path.join(os.path.dirname(__file__), '..')
METHODS = {
    'DEN-CP v2': lambda c, t: M.v2_den(c, t, soc_bins=M.SOC3),
    'DEN-CP v1': M.den_cp,
    'SCP': M.scp,
    'Mondrian-SOC': M.mondrian_soc,
    'SCP x Mondrian(T,start,SOC3)': lambda c, t: M.v2_scp(c, t, soc_bins=M.SOC3),
    'EKF-3s': M.ekf_gauss,
    'CQR': M.cqr,
}

def main(key):
    df = load_frame([f'{ROOT}/results/confirm2_runs_{key}.pkl'])
    out = []
    for p in sorted(df.profile.unique()):
        cal = df[(df.profile != p) & (df.run_idx % 2 == 0)]
        te = df[(df.profile == p) & (df.run_idx % 2 == 1)]
        base = te[['seg', 'temp', 'family', 's_true', 's_hat']].copy(); base['fold'] = f'{key}|lopo={p}'
        for n, f in METHODS.items():
            l, u = f(cal, te); y = te.s_true.values
            r = base.copy(); r['method'] = n; r['cover'] = (y >= l) & (y <= u); r['width'] = u - l; r['wink'] = winkler(l, u, y)
            out.append(r)
        print(key, p, flush=True)
    pd.concat(out, ignore_index=True).to_parquet(f'{ROOT}/results/points_confirm2_{key}.parquet')

if __name__ == '__main__':
    main(sys.argv[1])
