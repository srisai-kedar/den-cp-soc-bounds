"""EXPLORATORY (post hoc): the drift envelope used directly as a deterministic bound, [s_hat - z, s_hat + z], with no
calibration (the bounded-error interval of Remark 1), on the eight groups' leave-one-profile-out test runs.
Output: results/r5_envbound.csv (stress_eval.summarize per group)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import methods as M
from evaluate import load_frame, winkler
from evaluate_sa import RUNS, lopo
from stress_eval import summarize
ROOT = os.path.join(os.path.dirname(__file__), '..')
rows = []
for k in ['a123', 'um', 'hg2', 'a26', 'st', 'pa', 'inr', 's30']:
    parts = []
    for f, cal, te in lopo(k, load_frame([f'{ROOT}/{p}' for p in RUNS[k]])):
        y, sh, z = te.s_true.values, te.s_hat.values, te.z.values
        l, u = M._clip(sh - z, sh + z)
        parts.append(pd.DataFrame(dict(seg=te.seg.values, temp=te.temp.values, fam=te.family.values, s=y,
                                       cover=(y >= l) & (y <= u), w=winkler(l, u, y), width=u - l)))
    rows.append(dict(set=k, **summarize(pd.concat(parts)))); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f'{ROOT}/results/r5_envbound.csv', index=False)
