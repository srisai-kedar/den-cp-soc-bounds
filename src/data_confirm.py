"""Confirmatory datasets: UM LiFePO4 (2.5 Ah measured, labelled 1100 mAh) and LG HG2 (NMC, 3 Ah).

For each (cell, temperature) the estimator is built from CHARACTERISATION tests only:
    OCV curve, HPPC (ECM identification + model-error map), capacity test (Q_hat).
Drive cycles are the calibration/test pool.
"""
import glob, os
import numpy as np, pandas as pd, scipy.io as sio
from scipy.interpolate import PchipInterpolator

RAW = os.path.join(os.path.dirname(__file__), '..', 'data', 'raw')
UM = f'{RAW}/um/Battery Test Data/LiFePO4 18650 Rechargeable Cell 3.3V 1100 mAh'
UM_T = {5: '5 Degree', 25: '25 Degree', 45: '45 DEGREE'}
HG2_T = {-20: 'n20degC', -10: 'n10degC', 0: '0degC', 10: '10degC', 25: '25degC', 40: '40degC'}


def _seg(cell, chem, temp, profile, t, I, V, T, Qref=None):
    dt = np.diff(t, prepend=t[0]); dt[0] = np.median(dt[1:])
    q = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600
    Q = -q[-1] if Qref is None else Qref
    return dict(cell=cell, chem=chem, temp=temp, profile=profile, t=t - t[0], I=I, V=V,
                T=T, dt=dt, Q=Q, soc=1 + q / Q)


# ----------------------------------------------------------------------------- UM LFP
def _um_sheet(temp, sheet):
    d = pd.read_excel(f'{UM}/{UM_T[temp]}/DST FUDS UDDS HPPC WLTS US06.xlsx', sheet_name=sheet).iloc[:, :3]
    d.columns = ['t', 'I', 'V']
    d = d.dropna()
    return d.t.values.astype(float), d.I.values / 1000.0, d.V.values.astype(float)


def um_segments():
    out = []
    for temp in UM_T:
        for p in ['DST', 'FUDS', 'UDDS', 'WLTS', 'US06']:
            t, I, V = _um_sheet(temp, p)
            out.append(_seg('UM-LFP', 'LFP', temp, p, t, I, V, np.full(len(t), float(temp))))
    return out


def um_characterisation(temp):
    t, I, V = _um_sheet(temp, 'HPPC')
    hp = _seg('UM-LFP', 'LFP', temp, 'HPPC', t, I, V, np.full(len(t), float(temp)))
    # OCV: last voltage of every rest >= 1 h, plus start (full) and end (after final rest if any)
    rest = np.abs(I) < 1e-3
    idx = np.nonzero(np.diff(rest.astype(int)) == -1)[0]          # last rest sample before current
    pts = [(hp['soc'][i], V[i]) for i in idx if _rest_len(rest, i, t) >= 3000]
    pts.append((hp['soc'][-1], V[-1]))
    pts = sorted(set((round(s, 4), v) for s, v in pts))
    s, v = np.array(pts).T
    grid = np.linspace(0, 1, 201)
    ocv = PchipInterpolator(s, v, extrapolate=True)(grid)
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=hp['Q'])


def _rest_len(rest, i, t):
    j = i
    while j > 0 and rest[j - 1]:
        j -= 1
    return t[i] - t[j]


# ----------------------------------------------------------------------------- LG HG2
def _hg2_file(temp, key):
    fs = [f for f in glob.glob(f'{RAW}/hg2/{HG2_T[temp]}/*.mat') if f'_{key}_' in os.path.basename(f) or
          os.path.basename(f).endswith(f'_{key}.mat')]
    fs = [f for f in fs if 'Charge' not in f]
    return sorted(fs)


def _hg2_load(f, bin_s=1.0):
    m = sio.loadmat(f)['meas'][0, 0]
    t = m['Time'].ravel().astype(float); I = m['Current'].ravel().astype(float)
    V = m['Voltage'].ravel().astype(float); T = m['Battery_Temp_degC'].ravel().astype(float)
    ok = np.isfinite(t) & np.isfinite(I) & np.isfinite(V) & np.isfinite(T)   # 2 NaN rows in 10degC LA92
    t, I, V, T = t[ok], I[ok], V[ok], T[ok]
    # synchronous 1-s bin means (current and voltage averaged over the same window)
    b = np.floor(t / bin_s).astype(int)
    _, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
    f_ = lambda x: np.bincount(inv, x) / cnt
    return f_(t), f_(I), f_(V), f_(T)


def hg2_capacity(temp):
    f = [x for x in _hg2_file(temp, 'Cap_1C')]
    caps = []
    for x in f:
        t, I, V, T = _hg2_load(x)
        caps.append(-np.sum(I[I < 0] * np.diff(t, prepend=t[0])[I < 0]) / 3600)
    return float(np.max(caps))


def hg2_segments():
    out = []
    for temp in HG2_T:
        Q = hg2_capacity(temp)
        for p in ['UDDS', 'HWFET', 'LA92', 'US06'] + [f'Mixed{i}' for i in range(1, 9)]:
            fs = _hg2_file(temp, p)
            if not fs:
                continue
            t, I, V, T = _hg2_load(fs[0])
            out.append(_seg('LG-HG2', 'NMC', temp, p, t, I, V, T, Qref=Q))
    return out


def hg2_characterisation(temp):
    Q = hg2_capacity(temp)
    t, I, V, T = _hg2_load(_hg2_file(temp, 'C20DisCh')[0])
    dis = I < -0.05
    i0, i1 = np.nonzero(dis)[0][[0, -1]]
    q = np.cumsum(I[i0:i1 + 1] * np.diff(t, prepend=t[0])[i0:i1 + 1]) / 3600
    s = 1 + q / -q[-1]
    grid = np.linspace(0, 1, 201)
    ocv = np.interp(grid, s[::-1], V[i0:i1 + 1][::-1])
    t, I, V, T = _hg2_load(_hg2_file(temp, 'HPPC')[0])
    # some HPPC files end with a recharge: keep the test up to its deepest discharge point
    q = np.cumsum(I * np.diff(t, prepend=t[0]))
    k = int(np.argmin(q)) + 1
    hp = _seg('LG-HG2', 'NMC', temp, 'HPPC', t[:k], I[:k], V[:k], T[:k])
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=Q)
