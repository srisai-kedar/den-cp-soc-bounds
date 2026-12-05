"""Interval methods. Every method maps (calibration frame, test frame) -> (lower, upper)."""
import numpy as np
import pandas as pd

ALPHA = 0.10
Z90 = 1.6448536269514722
C0 = 0.005
SOC_BINS = [-np.inf, 0.1, 0.3, 0.7, 0.9, np.inf]


def tband(T):
    T = np.asarray(T)
    return np.where(T <= 0, 'cold', np.where(T >= 40, 'hot', 'mild'))


def cq(scores, alpha=ALPHA):
    """Finite-sample split-conformal quantile."""
    s = np.sort(np.asarray(scores))
    n = len(s)
    k = int(np.ceil((n + 1) * (1 - alpha)))
    return np.inf if k > n else s[k - 1]


def _clip(l, u):
    return np.clip(l, 0, 1), np.clip(u, 0, 1)


def ekf_gauss(cal, te, alpha=ALPHA):
    w = Z90 * np.sqrt(te.P.values)
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


def scp(cal, te, alpha=ALPHA):
    q = cq(np.abs(cal.s_hat - cal.s_true), alpha)
    return _clip(te.s_hat.values - q, te.s_hat.values + q)


def scp_sqrtP(cal, te, alpha=ALPHA):
    q = cq(np.abs(cal.s_hat - cal.s_true) / np.sqrt(cal.P), alpha)
    w = q * np.sqrt(te.P.values)
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


def mondrian(cal, te, key_cal, key_te, score_cal, scale_te, alpha=ALPHA):
    w = np.empty(len(te))
    for g in np.unique(key_te):
        m = key_cal == g
        q = cq(score_cal[m], alpha) if m.sum() > 0 else cq(score_cal, alpha)
        w[key_te == g] = q * scale_te[key_te == g]
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


def mondrian_soc(cal, te, alpha=ALPHA):
    kc = pd.cut(cal.s_hat, SOC_BINS, labels=False).values
    kt = pd.cut(te.s_hat, SOC_BINS, labels=False).values
    return mondrian(cal, te, kc, kt, np.abs(cal.s_hat - cal.s_true).values, np.ones(len(te)), alpha)


def okey(d, family=True):
    """Operating-condition key known to the BMS at run time: temperature band x start type."""
    k = tband(d.temp)
    return np.char.add(np.char.add(k.astype(str), '|'), d.family.values.astype(str)) if family else k


def den_cp(cal, te, alpha=ALPHA, zcol='z', c0=C0, temp_mondrian=True, family=True):
    """PROPOSED: drift-envelope-normalised conformal, Mondrian over operating condition."""
    sc = (np.abs(cal.s_hat - cal.s_true) / (c0 + cal[zcol])).values
    st = (c0 + te[zcol]).values
    if temp_mondrian:
        return mondrian(cal, te, okey(cal, family), okey(te, family), sc, st, alpha)
    q = cq(sc, alpha)
    return _clip(te.s_hat.values - q * st, te.s_hat.values + q * st)


def scp_temp(cal, te, alpha=ALPHA, family=True):
    return mondrian(cal, te, okey(cal, family), okey(te, family),
                    np.abs(cal.s_hat - cal.s_true).values, np.ones(len(te)), alpha)


# ------------------------------------------------------------------ CQR
CQR_FEATS = ['s_hat', 'sqrtP', 'V', 'I', 'T', 't', 'ah', 'wake']


def _feats(d, extra=()):
    X = d.assign(sqrtP=np.sqrt(d.P), wake=(d['mode'] != 'anchor').astype(float))
    return X[CQR_FEATS + list(extra)].values


def cqr(cal, te, alpha=ALPHA, extra=(), seed=0):
    from sklearn.ensemble import HistGradientBoostingRegressor
    idx = cal.run_idx.values
    tr, cc = cal[idx % 4 == 0], cal[idx % 4 == 2]
    y = (tr.s_true - tr.s_hat).values           # model the residual quantiles
    lo = HistGradientBoostingRegressor(loss='quantile', quantile=alpha / 2, max_iter=300,
                                       learning_rate=0.05, max_leaf_nodes=31, random_state=seed)
    hi = HistGradientBoostingRegressor(loss='quantile', quantile=1 - alpha / 2, max_iter=300,
                                       learning_rate=0.05, max_leaf_nodes=31, random_state=seed)
    Xtr = _feats(tr, extra)
    lo.fit(Xtr, y); hi.fit(Xtr, y)
    Xc = _feats(cc, extra)
    yc = (cc.s_true - cc.s_hat).values
    E = np.maximum(lo.predict(Xc) - yc, yc - hi.predict(Xc))
    q = cq(E, alpha)
    Xt = _feats(te, extra)
    return _clip(te.s_hat.values + lo.predict(Xt) - q, te.s_hat.values + hi.predict(Xt) + q)


def cqr_z(cal, te, alpha=ALPHA):
    return cqr(cal, te, alpha, extra=('z',))


# ------------------------------------------------------------------ one-sided lower bounds (cut-off rule)
def lower_bound(method, cal, te, alpha=0.05):
    """One-sided (1-alpha) lower bound on SOC."""
    if method == 'EKF-3s':
        return te.s_hat.values - 1.6448536 * np.sqrt(te.P.values)
    e_c = (cal.s_hat - cal.s_true).values                     # overestimation is the risk
    if method == 'SCP':
        return te.s_hat.values - cq(e_c, alpha)
    if method == 'SCP-sqrtP':
        return te.s_hat.values - cq(e_c / np.sqrt(cal.P.values), alpha) * np.sqrt(te.P.values)
    if method == 'Mondrian-SOC':
        kc = pd.cut(cal.s_hat, SOC_BINS, labels=False).values
        kt = pd.cut(te.s_hat, SOC_BINS, labels=False).values
        out = np.empty(len(te))
        for g in np.unique(kt):
            m = kc == g
            out[kt == g] = te.s_hat.values[kt == g] - cq(e_c[m] if m.any() else e_c, alpha)
        return out
    if method == 'SCP-Mondrian(T,start)':
        kc, kt = okey(cal), okey(te)
        out = np.empty(len(te))
        for g in np.unique(kt):
            m = kc == g
            out[kt == g] = te.s_hat.values[kt == g] - cq(e_c[m], alpha)
        return out
    if method == 'DEN-CP':
        kc, kt = okey(cal), okey(te)
        sc = e_c / (C0 + cal.z.values)
        out = np.empty(len(te))
        for g in np.unique(kt):
            m = kc == g
            out[kt == g] = te.s_hat.values[kt == g] - cq(sc[m], alpha) * (C0 + te.z.values[kt == g])
        return out
    raise KeyError(method)


# ------------------------------------------------------------------ deep-ensemble GRU estimator
def degru(cal, te, alpha=ALPHA):
    w = Z90 * np.sqrt(te.g_var.values)
    return _clip(te.g_mu.values - w, te.g_mu.values + w)


def degru_cp(cal, te, alpha=ALPHA):
    c = cal if 'gru_cal' not in cal else cal[cal.gru_cal]
    q = cq(np.abs(c.g_mu - c.s_true) / np.sqrt(c.g_var), alpha)
    w = q * np.sqrt(te.g_var.values)
    return _clip(te.g_mu.values - w, te.g_mu.values + w)


# ================================================================== v2 candidates (development)
SOC3 = [-np.inf, 0.3, 0.9, np.inf]


def vkey(d, soc_bins=SOC_BINS, temp=True, start=True):
    """Mondrian key known at run time: [temperature band] x [start type] x [estimated-SOC region]."""
    parts = []
    if temp:
        parts.append(tband(d.temp).astype(str))
    if start:
        parts.append(d.family.values.astype(str))
    parts.append(pd.cut(d.s_hat, soc_bins, labels=False).values.astype(int).astype(str))
    k = parts[0]
    for p in parts[1:]:
        k = np.char.add(np.char.add(k, '|'), p)
    return k


def _mond_fallback(cal, te, kc, kt, sc, st, alpha, kc2, kt2):
    """Mondrian with fallback to a coarser key when a cell has < 50 calibration points."""
    w = np.empty(len(te))
    for g in np.unique(kt):
        m = kc == g
        if m.sum() >= 50:
            q = cq(sc[m], alpha)
        else:
            g2 = kt2[kt == g][0]; m2 = kc2 == g2
            q = cq(sc[m2] if m2.any() else sc, alpha)
        w[kt == g] = q * st[kt == g]
    return _clip(te.s_hat.values - w, te.s_hat.values + w)


def v2_den(cal, te, alpha=ALPHA, soc_bins=SOC_BINS, c0=C0, zcol='z'):
    sc = (np.abs(cal.s_hat - cal.s_true) / (c0 + cal[zcol])).values
    st = (c0 + te[zcol]).values
    return _mond_fallback(cal, te, vkey(cal, soc_bins), vkey(te, soc_bins), sc, st, alpha, okey(cal), okey(te))


def v2_scp(cal, te, alpha=ALPHA, soc_bins=SOC_BINS):
    """Same keys, no envelope: isolates what z adds."""
    sc = np.abs(cal.s_hat - cal.s_true).values
    return _mond_fallback(cal, te, vkey(cal, soc_bins), vkey(te, soc_bins), sc, np.ones(len(te)), alpha, okey(cal), okey(te))


V2_CANDIDATES = {
    'V2a: DEN x Mondrian(T,start,SOC5)': lambda c, t: v2_den(c, t),
    'V2b: DEN x Mondrian(T,start,SOC3)': lambda c, t: v2_den(c, t, soc_bins=SOC3),
    'V2c: DEN x Mondrian(SOC5) only': lambda c, t: _clip(*[x for x in (lambda l, u: (l, u))(*_v2c(c, t))]),
}


def _v2c(cal, te, alpha=ALPHA):
    sc = (np.abs(cal.s_hat - cal.s_true) / (C0 + cal.z)).values
    st = (C0 + te.z).values
    kc = pd.cut(cal.s_hat, SOC_BINS, labels=False).values; kt = pd.cut(te.s_hat, SOC_BINS, labels=False).values
    return mondrian(cal, te, kc, kt, sc, st, alpha)


V2_BASELINES = {
    'SCP x Mondrian(T,start,SOC5)': lambda c, t: v2_scp(c, t),
    'SCP x Mondrian(T,start,SOC3)': lambda c, t: v2_scp(c, t, soc_bins=SOC3),
}
