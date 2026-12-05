"""Confirmatory datasets for the guarded method (Amendments 8-9).

CALCE INR 18650-20R (NMC, 2.0 Ah): drive cell SP2 (DST/FUDS/US06/BJDST at 0/25/45 C, each started at 80 % and 50 % SOC
after a full charge, a 1 A pre-discharge and a 2 h rest); characterisation cells SP1 (low-current OCV, Q_hat) and SP3
(incremental-current OCV test: ECM, model-error map, EKF tuning). Reference SOC = 1 - Ah since full charge / Ah from
full charge to cut-off (CALCE convention); anchor runs start at the recorded start SOC.
Samsung INR21700 30T (NMC, 3 Ah, Kollmeyer): identical layout to LG HG2 -> same rules as data_confirm.hg2_*.
"""
import glob, os, re
import numpy as np, pandas as pd, scipy.io as sio
from scipy.interpolate import PchipInterpolator

RAW = os.path.join(os.path.dirname(__file__), '..', 'data', 'raw')
INR = f'{RAW}/inr'
S30 = glob.glob(f'{RAW}/s30t/*')[0] if glob.glob(f'{RAW}/s30t/*') else None
S30_T = {-20: '-20degC', -10: '-10degC', 0: '0degC', 10: '10degC', 25: '25degC', 40: '40degC'}


def _seg(cell, chem, temp, profile, t, I, V, T, soc, Q):
    dt = np.diff(t, prepend=t[0]); dt[0] = np.median(dt[1:])
    return dict(cell=cell, chem=chem, temp=temp, profile=profile, t=t - t[0], I=I, V=V, T=T, dt=dt, Q=Q, soc=soc)


def _arbin(f):
    x = pd.ExcelFile(f)
    sh = [s for s in x.sheet_names if s.startswith('Channel')]
    d = pd.concat([x.parse(s) for s in sh]).sort_values('Test_Time(s)').reset_index(drop=True)
    return d['Test_Time(s)'].values.astype(float), d['Current(A)'].values.astype(float), d['Voltage(V)'].values.astype(float), d['Step_Index'].values


def _lc(f):
    x = pd.ExcelFile(f)
    if any(s.startswith('Channel') for s in x.sheet_names):
        t, I, V, _ = _arbin(f); return t, I, V
    d = x.parse(x.sheet_names[0])
    return d['Duration (sec)'].values.astype(float), d['mA'].values / 1000.0, d['mV'].values / 1000.0


def _uniq_t(t, *xs):
    _, k = np.unique(t, return_index=True)
    return (t[k],) + tuple(x[k] for x in xs)


# ------------------------------------------------------------------ CALCE INR 18650-20R
def inr_segments():
    out = []
    for f in sorted(glob.glob(f'{INR}/SP2_*/*.xls*')):
        b = os.path.basename(f)
        temp = 0 if '_0C_' in f else (45 if '_45C_' in f else 25)
        prof = re.search(r'(DST|FUDS|US06|BJDST)', b).group(1)
        start = '80' if '80SOC' in b else '50'
        t, I, V, step = _uniq_t(*_arbin(f))
        # CALCE protocol steps: 2-3 CC-CV charge, 4 rest, 5 1-A pre-discharge, 6 rest, 7/8 drive cycle until cut-off
        i_full = int(np.nonzero(step == 5)[0][0])
        i0 = int(np.nonzero(step == 7)[0][0])
        q = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600
        q = q - q[i_full]
        i_end = i_full + int(np.argmin(q[i_full:]))
        Qtot = -q[i_end]
        sl = slice(i0, i_end + 1)
        soc = 1 + q[sl] / Qtot
        out.append(_seg('INR-18650-20R', 'NMC', temp, f'{prof}_{start}', t[sl], I[sl], V[sl], np.full(i_end + 1 - i0, float(temp)), soc, Qtot))
    return out


def inr_characterisation(temp):
    tag = {0: '0C', 25: '25C', 45: '45C'}[temp]
    lc = [f for f in glob.glob(f'{INR}/SP1_{tag}_LC_OCV*/*')][0]
    t, I, V = _uniq_t(*_lc(lc))
    q = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600
    i0 = np.nonzero(I < -0.05)[0][0]; i1 = int(np.argmin(q))
    qq = q[i0:i1 + 1] - q[i0]; Qhat = -qq[-1]
    s = 1 + qq / Qhat
    grid = np.linspace(0, 1, 201)
    ocv = np.interp(grid, s[::-1], V[i0:i1 + 1][::-1])
    ic = [f for f in glob.glob(f'{INR}/SP3_{tag}_IC_OCV*/*')][0]
    t, I, V, step = _uniq_t(*_arbin(ic))
    q = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600
    j0 = np.nonzero(I < -0.5)[0][0]; j1 = int(np.argmin(q))
    qq = q[j0:j1 + 1] - q[j0]
    hp = _seg('INR-18650-20R', 'NMC', temp, 'ICOCV', t[j0:j1 + 1], I[j0:j1 + 1], V[j0:j1 + 1],
              np.full(j1 + 1 - j0, float(temp)), 1 + qq / (-qq[-1]), -qq[-1])
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=Qhat)


# ------------------------------------------------------------------ Samsung 30T (HG2 rules)
def _s30_files(temp, key):
    fs = [f for f in glob.glob(f'{S30}/{S30_T[temp]}/*.mat') if f'_{key}_' in os.path.basename(f) and 'Charge' not in f]
    return sorted(fs)


def _mat(f):
    m = sio.loadmat(f)['meas'][0, 0]
    t = m['Time'].ravel().astype(float); I = m['Current'].ravel().astype(float)
    V = m['Voltage'].ravel().astype(float); T = m['Battery_Temp_degC'].ravel().astype(float)
    ok = np.isfinite(t) & np.isfinite(I) & np.isfinite(V) & np.isfinite(T)
    t, I, V, T = t[ok], I[ok], V[ok], T[ok]
    b = np.floor(t).astype(int); _, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
    f_ = lambda x: np.bincount(inv, x) / cnt
    return f_(t), f_(I), f_(V), f_(T)


def s30_capacity(temp):
    caps = []
    for f in _s30_files(temp, 'Cap_1C'):
        t, I, V, T = _mat(f); dt = np.diff(t, prepend=t[0])
        caps.append(-np.sum(I[I < 0] * dt[I < 0]) / 3600)
    return float(np.max(caps))


def s30_segments():
    out = []
    for temp in S30_T:
        Q = s30_capacity(temp)
        for p in ['UDDS', 'HWFET', 'LA92', 'US06'] + [f'Mixed{i}' for i in range(1, 9)]:
            fs = _s30_files(temp, p)
            if not fs: continue
            t, I, V, T = _mat(fs[0])
            q = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600
            out.append(_seg('S30T', 'NMC', temp, p, t, I, V, T, 1 + q / Q, Q))
    return out


def s30_characterisation(temp):
    Q = s30_capacity(temp)
    t, I, V, T = _mat(_s30_files(temp, 'C20DisCh')[0])
    i0 = np.nonzero(I < -0.05)[0][0]
    q = np.cumsum(I * np.diff(t, prepend=t[0])) / 3600
    i1 = int(np.argmin(q)); qq = q[i0:i1 + 1] - q[i0]
    s = 1 + qq / -qq[-1]
    grid = np.linspace(0, 1, 201); ocv = np.interp(grid, s[::-1], V[i0:i1 + 1][::-1])
    t, I, V, T = _mat(_s30_files(temp, 'HPPC')[0])
    q = np.cumsum(I * np.diff(t, prepend=t[0])); k = int(np.argmin(q)) + 1
    t, I, V, T = t[:k], I[:k], V[:k], T[:k]
    qa = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600
    hp = _seg('S30T', 'NMC', temp, 'HPPC', t, I, V, T, 1 + qa / (-qa[-1]), -qa[-1])
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=Q)
