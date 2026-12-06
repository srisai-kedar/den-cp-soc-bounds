"""Round 4 fresh (confirmatory) datasets. Loaders only; the rules are copied from the existing loaders.

Turnigy Graphene 5 Ah (Kollmeyer, McMaster, Mendeley 10.17632/4fx8cjprxm.1): same file format and same rules as
  LG HG2 in data_confirm.py (1-s synchronous bin means; first file in sorted name order when a test is duplicated;
  Q = largest Cap_1C discharge at that temperature; OCV from the C/20 discharge; HPPC cut at its deepest point).
  Temperatures with drive cycles: 40, 25, 10, 0, -10 degC (-20 degC has characterisation only).
Panasonic NCR18650B (NCA) and Murata VTC6 (NMC), University of Malaya (Mendeley 10.17632/29kw38kzwj.1): same
  workbook format and same rules as the UM LFP cell in data_confirm.py (first three columns time / current [mA] /
  voltage; OCV from the end of every HPPC rest >= 3000 s, plus the end of the HPPC record). Panasonic at 45, 25, 5,
  -5 degC; Murata at -5 degC only (its 45, 25 and 5 degC files are unsplit cycler exports, the 45 degC one a pulse
  discharge test, so they are not used).
LG M50LT (Yao and Kowal, TU Berlin): loader added separately (secondary analysis).
"""
import glob, os
import numpy as np, pandas as pd, scipy.io as sio
from scipy.interpolate import PchipInterpolator
from data_confirm import _seg, _rest_len

RAW = os.path.join(os.path.dirname(__file__), '..', 'data', 'raw')

# ----------------------------------------------------------------------------- Turnigy
TG_T = {40: '40 degC', 25: '25 degC', 10: '10 degC', 0: '0 degC', -10: '-10 degC'}
TG_PROFILES = ['UDDS', 'HWFET', 'LA92', 'US06'] + [f'Mixed{i}' for i in range(1, 9)]


def _tg_file(temp, key):
    fs = [f for f in glob.glob(f'{RAW}/turnigy/{TG_T[temp]}/*.mat') if f'_{key}_' in os.path.basename(f)]
    return sorted(f for f in fs if 'Charge' not in os.path.basename(f))


def _tg_load(f, bin_s=1.0):
    m = sio.loadmat(f)['meas'][0, 0]
    t = m['Time'].ravel().astype(float); I = m['Current'].ravel().astype(float)
    V = m['Voltage'].ravel().astype(float); T = m['Battery_Temp_degC'].ravel().astype(float)
    ok = np.isfinite(t) & np.isfinite(I) & np.isfinite(V) & np.isfinite(T)
    t, I, V, T = t[ok], I[ok], V[ok], T[ok]
    b = np.floor(t / bin_s).astype(int)
    _, inv, cnt = np.unique(b, return_inverse=True, return_counts=True)
    f_ = lambda x: np.bincount(inv, x) / cnt
    return f_(t), f_(I), f_(V), f_(T)


def tg_capacity(temp):
    caps = []
    for x in _tg_file(temp, 'Cap_1C'):
        t, I, V, T = _tg_load(x)
        caps.append(-np.sum(I[I < 0] * np.diff(t, prepend=t[0])[I < 0]) / 3600)
    return float(np.max(caps))


MIN_DISCHARGE_FRAC = 0.5   # structural exclusion: records discharging < 50% of Q are truncated tests


def tg_segments():
    """Duplicated drive files: the one with the largest discharged charge (the completed test) is used.
    Records whose net discharged charge is below MIN_DISCHARGE_FRAC * Q are excluded (25 degC Mixed2, -10 degC
    Mixed5)."""
    out = []
    for temp in TG_T:
        Q = tg_capacity(temp)
        for p in TG_PROFILES:
            fs = _tg_file(temp, p)
            if not fs:
                continue
            loads = [_tg_load(f) for f in fs]
            dis = [-np.sum(I[I < 0] * np.diff(t, prepend=t[0])[I < 0]) for t, I, V, T in loads]
            t, I, V, T = loads[int(np.argmax(dis))]
            if -np.sum(I * np.diff(t, prepend=t[0])) / 3600 < MIN_DISCHARGE_FRAC * Q:
                continue
            out.append(_seg('Turnigy-5Ah', 'Li-ion', temp, p, t, I, V, T, Qref=Q))
    return out


def tg_characterisation(temp):
    Q = tg_capacity(temp)
    t, I, V, T = _tg_load(_tg_file(temp, 'C20DisCh')[0])
    dis = I < -0.05
    i0, i1 = np.nonzero(dis)[0][[0, -1]]
    q = np.cumsum(I[i0:i1 + 1] * np.diff(t, prepend=t[0])[i0:i1 + 1]) / 3600
    s = 1 + q / -q[-1]
    grid = np.linspace(0, 1, 201)
    ocv = np.interp(grid, s[::-1], V[i0:i1 + 1][::-1])
    t, I, V, T = _tg_load(_tg_file(temp, 'HPPC')[0])
    q = np.cumsum(I * np.diff(t, prepend=t[0]))
    k = int(np.argmin(q)) + 1
    hp = _seg('Turnigy-5Ah', 'Li-ion', temp, 'HPPC', t[:k], I[:k], V[:k], T[:k])
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=Q)


# ----------------------------------------------------------------------------- UM Panasonic / Murata
UMF = f'{RAW}/umfresh'
UMF_CELLS = {
    'pana': ('UM-NCR18650B', 'NCA', 'NCA - NCR18650B',
             {45: '45 dgree/DST FUDS UDDS HPPC WLTS US06.xlsx', 25: '25 Degree/DST FUDS UDDS HPPC WLTS US06.xlsx',
              5: '5 Degree/DST_FUDS_UDDS_HPPC_WLTS_US06.xlsx', -5: 'N5 Degree/DST_FUDS_UDDS_HPPC_WLTP_US06.xlsx'}),
    'murata': ('UM-VTC6', 'NMC', 'NMC - Murata VTC6 18650 3000mAh 15A',
               {-5: 'Negative 5 drgree/DST_FUDS_UDDS_HPPC_WLTP_US06.xlsx'})}
UMF_PROFILES = ['DST', 'FUDS', 'UDDS', 'WLTS', 'US06']


def _umf_sheet(key, temp, sheet):
    cell, chem, folder, files = UMF_CELLS[key]
    d = pd.read_excel(f'{UMF}/{folder}/{files[temp]}', sheet_name=sheet).iloc[:, :3]
    d.columns = ['t', 'I', 'V']
    d = d.dropna()
    return d.t.values.astype(float), d.I.values / 1000.0, d.V.values.astype(float)


def umf_segments(key):
    """UDDS, WLTS and US06 sheets are labelled by their peak current (UDDS 3.00 A, WLTS 2.95 A, US06 3.89 A in every
    consistently labelled workbook). This relabels the three sheets of Panasonic -5 degC, whose labels are rotated.
    If the peaks do not give a one-to-one assignment the original labels are kept."""
    cell, chem, folder, files = UMF_CELLS[key]
    out = []
    for temp in files:
        sheets = pd.ExcelFile(f'{UMF}/{folder}/{files[temp]}').sheet_names
        recs = {}
        for p in UMF_PROFILES:
            if p in sheets:
                recs[p] = _umf_sheet(key, temp, p)
        sig = {'UDDS': 3.00, 'WLTS': 2.95, 'US06': 3.89}
        have = [p for p in sig if p in recs]
        lab = {p: min(sig, key=lambda q: abs(round(np.abs(recs[p][1]).max(), 2) - sig[q])) for p in have}
        if sorted(lab.values()) == sorted(have):
            moved = {lab[p]: recs[p] for p in have}
            recs.update(moved)
        for p, (t, I, V) in recs.items():
            out.append(_seg(cell, chem, temp, p, t, I, V, np.full(len(t), float(temp))))
    return out


def umf_characterisation(key, temp):
    cell, chem, folder, files = UMF_CELLS[key]
    t, I, V = _umf_sheet(key, temp, 'HPPC')
    hp = _seg(cell, chem, temp, 'HPPC', t, I, V, np.full(len(t), float(temp)))
    rest = np.abs(I) < 1e-3
    idx = np.nonzero(np.diff(rest.astype(int)) == -1)[0]
    pts = [(hp['soc'][i], V[i]) for i in idx if _rest_len(rest, i, t) >= 3000]
    pts.append((hp['soc'][-1], V[-1]))
    pts = sorted(set((round(s, 4), v) for s, v in pts))
    s, v = np.array(pts).T
    grid = np.linspace(0, 1, 201)
    ocv = PchipInterpolator(s, v, extrapolate=True)(grid)
    return dict(grid=grid, ocv=ocv, hppc=hp, Q=hp['Q'])


# ----------------------------------------------------------------------------- LG M50LT (secondary analysis)
M50 = f'{RAW}/m50lt'
M50_T = [45, 35, 25, 15, 5]
M50_CELL_OF = {'1_BCDC': 'NMC063', '2_LA92': 'NMC063', '3_HHDDT': 'NMC063', '8_IM': 'NMC063',
               '4_CSHVC': 'NMC068', '5_FTP-72': 'NMC068', '6_FTP-75': 'NMC068', '7_HWFET': 'NMC068',
               '9_US06': 'NMC069', '10_PDTCB': 'NMC069', '11_PDMHC': 'NMC069', '12_OCTBC': 'NMC069'}


def m50_segments():
    """2_preprocessed (10 Hz) averaged to 1 s bins. Every record runs from full charge after a 2 h rest to 2.5 V, so
    the record's own discharged charge is its Q (the UM convention: SOC 1 -> 0). Profile name = the cycle name."""
    out = []
    for temp in M50_T:
        for f in sorted(glob.glob(f'{M50}/2_preprocessed/JY_SOC_{temp}deg/*.csv')):
            name = os.path.basename(f).rsplit(f'_{temp}deg', 1)[0]
            d = pd.read_csv(f)
            b = np.floor(d.Time.values).astype(int)
            g = pd.DataFrame(dict(b=b, t=d.Time, I=d.Current, V=d.Voltage, T=d.Temperature)).groupby('b').mean()
            prof = name.split('_', 1)[1]
            out.append(_seg(f'M50LT-{M50_CELL_OF[name]}', 'NMC', temp, prof, g.t.values, g.I.values, g.V.values,
                            g['T'].values))
    return out


def m50_characterisation(cell):
    """Pseudo-OCV (no OCV test exists): mean of the 1C CC-charge and 1C discharge voltage curves of the cell's 25 degC
    capacity test, each on its own charge-throughput SOC axis; used at every temperature. Q = 1C discharge capacity."""
    rows = [l.split() for l in open(f'{M50}/0_raw/capacity_test/{cell.lower()}_capacity_25deg.txt', errors='ignore')
            if not l.startswith('~')]
    cmd = np.array([r[7] for r in rows]); line = np.array([int(r[6]) for r in rows])
    th = np.array([float(r[0]) for r in rows]) * 3600; U = np.array([float(r[8]) for r in rows])
    I = np.array([float(r[9]) for r in rows])
    grid = np.linspace(0, 1, 201)

    def curve(mask, charge):
        t, i, u = th[mask], I[mask], U[mask]
        q = np.cumsum(np.abs(i) * np.diff(t, prepend=t[0])) / 3600
        s = q / q[-1] if charge else 1 - q / q[-1]
        o = np.argsort(s)
        return np.interp(grid, s[o], u[o]), q[-1]

    cc = (cmd == 'Charge') & (line == np.min(line[cmd == 'Charge']))          # first charge line = CC part
    vc, _ = curve(cc, True)
    vd, Q = curve(cmd == 'Discharge', False)
    return dict(grid=grid, ocv=0.5 * (vc + vd), Q=float(Q))
