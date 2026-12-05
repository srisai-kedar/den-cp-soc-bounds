"""Does the drift envelope z track the actual error? Spearman and binned quantiles (all runs)."""
import sys, os, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
from evaluate import load_frame
SETS = {'A123 (dev)': ['results/runs_A123-007_to_A123-008.pkl', 'results/runs_A123-008_to_A123-007.pkl'],
        'UM-LFP': ['results/confirm_runs_um.pkl'], 'LG-HG2': ['results/confirm_runs_hg2.pkl'],
        'A123-26650': ['results/confirm2_runs_a26.pkl'], 'Stanford-49Ah': ['results/confirm2_runs_st.pkl'], 'Pana-18650PF': ['results/confirm2_runs_pa.pkl']}
rows, bins = [], []
for name, paths in SETS.items():
    if not all(os.path.exists(p) for p in paths): continue
    d = load_frame(paths)
    d = d[d.temp > 0] if False else d
    ae = (d.s_hat - d.s_true).abs().values
    rz = spearmanr(d.z, ae).statistic; rP = spearmanr(np.sqrt(d.P), ae).statistic
    rs = spearmanr(-np.abs(d.s_hat - 0.5), ae).statistic  # SOC-position proxy (mid-plateau)
    rows.append(dict(set=name, n=len(d), rho_z=rz, rho_sqrtP=rP, rho_midSOC=rs))
    q = pd.qcut(d.z, 10, labels=False, duplicates='drop')
    b = pd.DataFrame({'q': q, 'z': d.z, 'ae': ae}).groupby('q').agg(z_med=('z', 'median'), ae_med=('ae', 'median'), ae_q90=('ae', lambda x: x.quantile(.9)))
    b['set'] = name; bins.append(b)
print(pd.DataFrame(rows).round(3).to_string()); pd.DataFrame(rows).to_csv('results/mechanism_rho.csv', index=False)
B = pd.concat(bins); B.to_csv('results/mechanism_bins.csv'); print(B.round(4).to_string())
