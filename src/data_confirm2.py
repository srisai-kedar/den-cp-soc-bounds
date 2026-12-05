"""v2 confirmatory datasets (Amendment 5). Loaders + characterisation; declared choices are in
Amendment 6 of evaluation/ANALYSIS_PLAN.md and were fixed before any scoring.

Stanford 49 Ah LFP pouch (Pozzato et al., Mendeley 68rs3d99zc), 25 degC:
  drive files: real_world_data/profile_1..7 (current > 0 = discharge in the raw files; flipped here)
  reference SOC: soc_start - int I dt / Q_ref, Q_ref = C/12 constant-current discharge capacity
  characterisation: OCV = mean of GITT C/6 charge/discharge rest-end points (discharge branch used,
  consistent with the other cells); ECM + model-error map fitted on the GITT C/6 discharge record.
Panasonic 18650PF NCA (Kollmeyer, Mendeley wykht8y7tg), -20..25 degC:
  drive files: Cycle_1..4, US06, HWFET (HWFTa at 25 degC), UDDS, LA92, NN; files that concatenate several
  profiles are excluded. Each file is cut at its deepest discharge point; reference SOC is the lab coulomb
  count normalised by the delivered charge (CALCE convention).
  characterisation: OCV from the 25 degC C/20 discharge (only temperature available, used at all T);
  ECM + model-error map from the 5-pulse HPPC file of each temperature (cut at deepest discharge);
  Q_hat = 25 degC C/20 discharge capacity at every temperature (single-capacity BMS).
"""
import glob, os, re
import numpy as np, scipy.io as sio

RAW = os.path.join(os.path.dirname(__file__), '..', 'data', 'raw')
ST = glob.glob(f'{RAW}/stanford/*')[0] if glob.glob(f'{RAW}/stanford/*') else None
PA = f'{RAW}/pana/Panasonic 18650PF Data'
PA_T = {-20: f'{PA}/-20degC', -10: f'{PA}/-10degC', 0: f'{PA}/0degC', 10: f'{PA}/10degC',
        25: f'{PA}/Panasonic 18650PF Data/25degC'}
PA_PROFILES = ['Cycle_1', 'Cycle_2', 'Cycle_3', 'Cycle_4', 'US06', 'HWFET', 'UDDS', 'LA92', 'NN']


def _bin1s(t, *xs):
    b = np.floor((t - t[0])).astype(int)
    _, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
    f = lambda x: np.bincount(inv, x) / cnt
    return (f(t),) + tuple(f(x) for x in xs)


def _seg(cell, chem, temp, profile, t, I, V, T, soc):
    dt = np.diff(t, prepend=t[0]); dt[0] = np.median(dt[1:])
    return dict(cell=cell, chem=chem, temp=temp, profile=profile, t=t - t[0], I=I, V=V, T=T, dt=dt,
                Q=None, soc=soc)


def _cut_deepest(t, I, V, T):
    q = np.cumsum(I * np.diff(t, prepend=t[0]))
    k = int(np.argmin(q)) + 1
    return t[:k], I[:k], V[:k], T[:k]


# ------------------------------------------------------------------ Stanford 49 Ah LFP
def _st_field(d, n):
    x = d[n]
    return np.ravel(x[0, 0] if x.dtype == object else x).astype(float)


def stanford_qref():
    d = sio.loadmat(f'{ST}/const_current_data/cc_0_08.mat')['discharge'][0, 0]
    I, t = _st_field(d, 'current'), _st_field(d, 'time')
    return float(np.sum(I * np.diff(t, prepend=t[0])) / 3600)


def stanford_segments():
    Q = stanford_qref(); out = []
    for f in sorted(glob.glob(f'{ST}/real_world_data/profile_*.mat')):
        m = sio.loadmat(f)
        t, I, V = m['time'].ravel().astype(float), -m['current'].ravel().astype(float), m['voltage'].ravel().astype(float)
        ok = np.isfinite(t) & np.isfinite(I) & np.isfinite(V); t, I, V = t[ok], I[ok], V[ok]
        t, I, V = _bin1s(t, I, V)
        s0 = float(np.ravel(m['soc_start'])[0])
        soc = s0 + np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600 / Q
        s = _seg('ST-49Ah', 'LFP', 25, os.path.basename(f)[:-4], t, I, V, np.full(len(t), 25.0), soc)
        s['Q'] = Q; s['s0'] = s0
        out.append(s)
    return out


def stanford_characterisation():
    Q = stanford_qref()
    g = sio.loadmat(f'{ST}/GITT_data/gitt_0_17C.mat')
    pts = []
    recs = {}
    for k, sign in [('discharge', -1.0), ('charge', -1.0)]:
        d = g[k][0, 0]
        t, I, V, soc = _st_field(d, 'time'), sign * _st_field(d, 'current'), _st_field(d, 'voltage'), _st_field(d, 'soc')
        recs[k] = (t, I, V, soc)
    # OCV: last sample of each rest (|I| small, rest >= 20 min) on the discharge record
    t, I, V, soc = recs['discharge']
    rest = np.abs(I) < 0.05 * Q / 6
    ends = np.nonzero(np.diff(rest.astype(int)) == -1)[0]
    for i in ends:
        j = i
        while j > 0 and rest[j - 1]:
            j -= 1
        if t[i] - t[j] >= 1200:
            pts.append((soc[i], V[i]))
    pts.append((soc[-1], V[-1]))
    P = np.array(pts); P = P[np.argsort(P[:, 0])]
    su, inv = np.unique(np.round(P[:, 0], 3), return_inverse=True)      # merge duplicate SOC points
    s, v = su, np.bincount(inv, P[:, 1]) / np.bincount(inv)
    from scipy.interpolate import PchipInterpolator
    grid = np.linspace(0, 1, 201)
    inside = (grid >= s[0]) & (grid <= s[-1])
    ocv = np.interp(grid, s, v)                       # edge-hold outside the measured range
    ocv[inside] = PchipInterpolator(s, v)(grid[inside])
    tb, Ib, Vb = _bin1s(t, I, V)
    socb = np.interp(tb, t, soc)
    hp = _seg('ST-49Ah', 'LFP', 25, 'GITT', tb, Ib, Vb, np.full(len(tb), 25.0), socb)
    hp['Q'] = Q
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=Q)


# ------------------------------------------------------------------ Panasonic 18650PF
def _pa_load(f):
    m = sio.loadmat(f)['meas'][0, 0]
    t = m['Time'].ravel().astype(float); I = m['Current'].ravel().astype(float)
    V = m['Voltage'].ravel().astype(float); T = m['Battery_Temp_degC'].ravel().astype(float)
    ok = np.isfinite(t) & np.isfinite(I) & np.isfinite(V) & np.isfinite(T)
    return _bin1s(t[ok], I[ok], V[ok], T[ok])


def _pa_drive_file(temp, prof):
    pat = 'HWF' if prof == 'HWFET' else prof
    cands = []
    for f in glob.glob(f'{PA_T[temp]}/*/*.mat'):
        b = os.path.basename(f)
        name = b.split(' ', 1)[1] if ' ' in b else b
        parts = name.replace('_Pan18650PF.mat', '').split('_')
        body = '_'.join(parts[1:])          # strip temperature prefix
        if prof.startswith('Cycle'):
            if body == prof: cands.append(f)
        elif prof == 'HWFET':
            if body in ('HWFET', 'HWFTa'): cands.append(f)
        elif body == prof:
            cands.append(f)
    return sorted(cands)


def pana_c20():
    f = glob.glob(f'{PA_T[25]}/C20*/*C20*.mat')[0]
    t, I, V, T = _pa_load(f)
    dis = I < -0.05
    i0 = np.nonzero(dis)[0][0]
    q = np.cumsum(I * np.diff(t, prepend=t[0])) / 3600
    i1 = int(np.argmin(q))
    qq = q[i0:i1 + 1] - q[i0]
    Q = -qq[-1]
    s = 1 + qq / Q
    grid = np.linspace(0, 1, 201)
    ocv = np.interp(grid, s[::-1], V[i0:i1 + 1][::-1])
    return grid, ocv, Q


def pana_segments():
    out = []
    for temp in PA_T:
        for p in PA_PROFILES:
            fs = _pa_drive_file(temp, p)
            if not fs:
                continue
            t, I, V, T = _cut_deepest(*_pa_load(fs[0]))
            q = np.concatenate([[0], np.cumsum(0.5 * (I[1:] + I[:-1]) * np.diff(t))]) / 3600
            Q = -q[-1]
            s = _seg('PA-18650PF', 'NCA', temp, p, t, I, V, T, 1 + q / Q); s['Q'] = Q
            out.append(s)
    return out


def pana_characterisation(temp):
    """HPPC pulse file only (the 10 % step discharges are logged in a separate, too sparsely sampled file).
    SOC of each pulse block (blocks are separated by logging gaps > 60 s) is anchored on the block's first,
    relaxed voltage through the inverse C/20 OCV (NCA OCV is monotonic), then coulomb-counted within the block."""
    grid, ocv, Qc20 = pana_c20()
    f = [x for x in glob.glob(f'{PA_T[temp]}/*/*.mat') if re.search('5[Pp]ulse', os.path.basename(x))][0]
    m = sio.loadmat(f)['meas'][0, 0]
    t = m['Time'].ravel().astype(float); I = m['Current'].ravel().astype(float)
    V = m['Voltage'].ravel().astype(float); T = m['Battery_Temp_degC'].ravel().astype(float)
    ok = np.isfinite(t) & np.isfinite(I) & np.isfinite(V) & np.isfinite(T)
    t, I, V, T = t[ok], I[ok], V[ok], T[ok]
    gap = np.r_[True, np.diff(t) > 60]
    blk = np.cumsum(gap)
    socs, keep = np.empty(len(t)), np.zeros(len(t), bool)
    inv_ocv = lambda v: np.interp(v, ocv, grid)          # ocv increasing in grid
    for b in np.unique(blk):
        k = np.nonzero(blk == b)[0]
        if len(k) < 30:
            continue
        s0 = inv_ocv(V[k[0]]) if abs(I[k[0]]) < 0.02 else np.nan
        if not np.isfinite(s0):
            continue
        dtk = np.diff(t[k], prepend=t[k[0]])
        socs[k] = s0 + np.cumsum(I[k] * dtk) / 3600 / Qc20
        keep[k] = True
    t, I, V, T, socs = t[keep], I[keep], V[keep], T[keep], socs[keep]
    tb, Ib, Vb, Tb, sb = _bin1s(t, I, V, T, socs)
    hp = _seg('PA-18650PF', 'NCA', temp, 'HPPC', tb, Ib, Vb, Tb, sb); hp['Q'] = Qc20
    # bins straddling a logging gap get a 1-s dt (continuity of the RC states is not assumed across blocks)
    hp['dt'] = np.minimum(hp['dt'], 1.0)
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=Qc20)


# ------------------------------------------------------------------ A123 26650 m1b LFP (Univ. Colorado, Plett ESC protocol)
A26 = f'{RAW}/a123_26650'
A26_TEMPS = {'N25': -25, 'N15': -15, 'N05': -5, 'P05': 5, 'P15': 15, 'P25': 25, 'P35': 35, 'P45': 45}


def _L(f):
    return sio.loadmat(f, squeeze_me=True, struct_as_record=False)


def _a26_dyn(f):
    D = _L(f)['DYNData']; s1, s2 = D.script1, D.script2
    Qtot = (s1.disAh[-1] - s1.chgAh[-1]) + (s2.disAh[-1] - s2.chgAh[-1])
    t = np.asarray(s1.time, float); I = -np.asarray(s1.current, float); V = np.asarray(s1.voltage, float)
    soc = 1 - (np.asarray(s1.disAh) - np.asarray(s1.chgAh)) / Qtot
    return t, I, V, soc, Qtot


def a26_files():
    """characterisation = first DYN file per temperature (sorted); test = the rest + UDDS files."""
    dyn = sorted(glob.glob(f'{A26}/DYNdata/A002_DYN/*.mat'))
    by_t = {}
    for f in dyn:
        tag = os.path.basename(f)[:-4].split('_')[-1]
        by_t.setdefault(tag, []).append(f)
    char = {A26_TEMPS[k]: v[0] for k, v in by_t.items()}
    test = [(A26_TEMPS[k], f) for k, v in by_t.items() for f in v[1:]]
    test += [(25, f'{A26}/Misc/A002_UDDS_P25.mat'), (35, f'{A26}/Misc/A002_UDDS_P35.mat')]
    return char, test


def a26_segments():
    char, test = a26_files()
    out = []
    for T, f in test:
        name = os.path.basename(f)[:-4]
        if 'UDDS' in f:
            d = _L(f)['Data']
            Q = _a26_dyn(char[T])[4]
            t = np.asarray(d.time, float); I = np.asarray(d.current, float); V = np.asarray(d.voltage, float)  # UDDS files: - = discharge
            soc = 1 - (np.asarray(d.disAh) - np.asarray(d.chgAh)) / Q
        else:
            t, I, V, soc, Q = _a26_dyn(f)
        t, I, V, soc = _bin1s(t, I, V, soc)
        s = _seg('A123-26650', 'LFP', T, name, t, I, V, np.full(len(t), float(T)), soc); s['Q'] = Q
        out.append(s)
    return out


def a26_characterisation(T):
    char, _ = a26_files()
    t, I, V, soc, Q = _a26_dyn(char[T])
    t, I, V, soc = _bin1s(t, I, V, soc)
    hp = _seg('A123-26650', 'LFP', T, 'DYNchar', t, I, V, np.full(len(t), float(T)), soc); hp['Q'] = Q
    tag = [k for k, v in A26_TEMPS.items() if v == T][0]
    O = _L(f'{A26}/OCVdata/A002_OCV_{tag}.mat')['OCVData'].script1
    dA = np.diff(np.asarray(O.disAh, float), prepend=O.disAh[0])     # sign-convention free
    i0, i1 = np.nonzero(dA > 0)[0][[0, -1]]
    ah = np.asarray(O.disAh)[i0:i1 + 1] - O.disAh[i0]
    s = 1 - ah / ah[-1]
    grid = np.linspace(0, 1, 201)
    ocv = np.interp(grid, s[::-1], np.asarray(O.voltage)[i0:i1 + 1][::-1])
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=Q)
