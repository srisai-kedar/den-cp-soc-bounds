"""Pooled H1 criterion: stress_eval.summarize on the proposed method's nominal test points of all listed groups."""
import os, sys, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from stress_eval import summarize
ROOT = os.path.join(os.path.dirname(__file__), '..')


def pooled(groups, method='G-ACI-run(AdaZ)', scen='nominal'):
    d = pd.concat(pd.read_parquet(f'{ROOT}/results/r4c_points_{g}.parquet') for g in groups)
    d = d[d.scenario == scen]
    r = summarize(d)
    return {k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()}
