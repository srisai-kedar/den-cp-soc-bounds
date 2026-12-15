"""Batched unscented Kalman filter on the same 2-RC ECM and state (s, v1, v2) as ecm.ekf_batch.

The ECM state transition is linear in the state for a known current, so the prediction step is the
exact linear Kalman prediction (identical to the EKF). Only the measurement
    y = OCV(s) + R0 i + v1 + v2
is nonlinear; it is propagated with the scaled unscented transform (alpha=1, beta=2, kappa=0, n=3).
Same noise parameters (q_soc, q_v, r), initialisation and SOC clipping as ekf_batch, so the two
filters differ only in how the measurement update linearises OCV(s).
Returns soc, P_soc, KH, K_soc with KH = K_soc * dOCV/ds at the prior mean (for the envelope), as in ekf_batch.
"""
import numpy as np

ALPHA, BETA, KAPPA = 1.0, 2.0, 0.0
_N = 3
_LAM = ALPHA ** 2 * (_N + KAPPA) - _N
_WM = np.full(2 * _N + 1, 1.0 / (2 * (_N + _LAM)))
_WC = _WM.copy()
_WM[0] = _LAM / (_N + _LAM)
_WC[0] = _LAM / (_N + _LAM) + (1 - ALPHA ** 2 + BETA)


def _sqrt_psd(P):
    """Batched symmetric square root via Cholesky with jitter fallback (B,3,3)."""
    P = 0.5 * (P + np.transpose(P, (0, 2, 1)))
    try:
        return np.linalg.cholesky(P)
    except np.linalg.LinAlgError:
        w, V = np.linalg.eigh(P)
        w = np.clip(w, 1e-14, None)
        return V * np.sqrt(w)[:, None, :]


def ukf_batch(m, I, V, dt, s0, P0, q_soc=1e-9, q_v=1e-7, r=1e-4, return_gain=True):
    N, B = I.shape
    x = np.zeros((B, 3)); x[:, 0] = s0
    P = np.zeros((B, 3, 3)); P[:, 0, 0] = P0; P[:, 1, 1] = P[:, 2, 2] = 1e-4
    Qn = np.zeros((B, 3, 3)); Qn[:, 0, 0] = q_soc; Qn[:, 1, 1] = Qn[:, 2, 2] = q_v   # q_soc, r: scalar or (B,)
    r = np.broadcast_to(np.asarray(r, float), (B,))
    soc = np.empty((N, B)); Ps = np.empty((N, B)); KH = np.empty((N, B)); Ks = np.empty((N, B))
    dt = np.broadcast_to(np.asarray(dt, float), (N,))
    c = np.sqrt(_N + _LAM)
    for k in range(N):
        a1, a2 = np.exp(-dt[k] / m.tau1), np.exp(-dt[k] / m.tau2)
        F = np.diag([1.0, a1, a2])
        # predict (linear, identical to the EKF)
        x[:, 0] = x[:, 0] + I[k] * dt[k] / (3600 * m.Q)
        x[:, 1] = a1 * x[:, 1] + m.R1 * (1 - a1) * I[k]
        x[:, 2] = a2 * x[:, 2] + m.R2 * (1 - a2) * I[k]
        P = F @ P @ F.T + Qn
        # unscented measurement update
        H0 = m.docv(np.clip(x[:, 0], 0.0, 1.0))                # OCV slope at the prior mean (as in the EKF)
        L = _sqrt_psd(P) * c                                   # (B,3,3), columns are offsets
        X = np.concatenate([x[:, None, :], x[:, None, :] + np.transpose(L, (0, 2, 1)),
                            x[:, None, :] - np.transpose(L, (0, 2, 1))], 1)   # (B,7,3)
        sX = np.clip(X[:, :, 0], 0.0, 1.0)
        Y = m.ocv_at(sX.ravel()).reshape(B, 2 * _N + 1) + m.R0 * I[k][:, None] + X[:, :, 1] + X[:, :, 2]
        yhat = Y @ _WM
        dY = Y - yhat[:, None]
        dX = X - x[:, None, :]
        S = (dY ** 2) @ _WC + r
        Pxy = np.einsum('j,bj,bji->bi', _WC, dY, dX)
        K = Pxy / S[:, None]
        x = x + K * (V[k] - yhat)[:, None]
        P = P - S[:, None, None] * np.einsum('bi,bj->bij', K, K)
        x[:, 0] = np.clip(x[:, 0], -0.05, 1.05)
        soc[k] = x[:, 0]; Ps[k] = P[:, 0, 0]; KH[k] = K[:, 0] * H0; Ks[k] = K[:, 0]
    return soc, Ps, KH, Ks
