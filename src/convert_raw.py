"""Convert raw CALCE A123, UM LFP and LG HG2 files to a common parquet schema.
Schema: t [s], I [A, + = charge], V [V], T [degC], step [int], src cols."""
import sys, glob, os, re
import pandas as pd, numpy as np
RAW, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)

def calce(f):
    x = pd.ExcelFile(f)
    sheets = [s for s in x.sheet_names if s.startswith('Channel')]
    parts = [x.parse(s) for s in sheets]
    d = pd.concat(parts, ignore_index=True).sort_values('Test_Time(s)')
    tcol = [c for c in d.columns if c.startswith('Temperature')]
    return pd.DataFrame({'t': d['Test_Time(s)'].values, 'I': d['Current(A)'].values,
        'V': d['Voltage(V)'].values, 'T': d[tcol[0]].values if tcol else np.nan,
        'step': d['Step_Index'].values, 'Qc': d['Charge_Capacity(Ah)'].values,
        'Qd': d['Discharge_Capacity(Ah)'].values}), sheets

for f in sorted(glob.glob(f'{RAW}/calce/**/*.xls*', recursive=True)):
    b = os.path.basename(f)
    if b.startswith('~$'): continue
    d, sh = calce(f)
    name = 'calce_' + os.path.splitext(b)[0]
    d.to_parquet(f'{OUT}/{name}.parquet')
    print(name, sh, len(d), f"{d.t.iloc[-1]/3600:.1f} h", 'dt med', np.median(np.diff(d.t)))
