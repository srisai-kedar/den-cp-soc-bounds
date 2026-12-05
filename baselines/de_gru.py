"""Deep-ensemble GRU SOC estimator (Lakshminarayanan et al. 2017 style, Gaussian NLL heads).

Inputs per 10-s step: measured V, measured I, temperature, coulomb count from the stored/anchor
SOC (cc = s0 + int I dt / Q_hat), wake flag. Trained on sensor-corrupted runs of the
characterisation cell A only; evaluated on cell B like every other method.
Output: per-step mean and variance; ensemble of 5 members -> mixture mean/variance.
"""
import sys, os, pickle
import numpy as np, torch, torch.nn as nn
torch.set_num_threads(1)
ROOT = os.path.join(os.path.dirname(__file__), '..')
sys.path.insert(0, os.path.join(ROOT, 'src'))
M = pickle.load(open(f'{ROOT}/data/proc/calce_models.pkl', 'rb'))


def features(r, A, Q=None):
    Q = M[(A, r['temp'])].Q if Q is None else Q
    dt = np.diff(r['t'], prepend=r['t'][0])
    s0 = r['s_hat'][0] if r['mode'] != 'anchor' else 1.0
    # stored SOC at wake is the EKF initial mean (the first EKF output is within 1 step of it)
    cc = s0 + np.cumsum(r['I'] * dt) / (3600 * Q)
    wake = 0.0 if r['mode'] == 'anchor' else 1.0
    X = np.c_[(r['V'] - 3.2) / 0.2, r['I'] / 2.0, r['T'] / 30.0, cc, np.full(len(cc), wake)]
    return X.astype(np.float32)


class Net(nn.Module):
    def __init__(self, h=32):
        super().__init__()
        self.gru = nn.GRU(5, h, num_layers=1, batch_first=True)
        self.head = nn.Linear(h, 2)

    def forward(self, x):
        o, _ = self.gru(x)
        y = self.head(o)
        return y[..., 0], nn.functional.softplus(y[..., 1]) + 1e-5


def pad(seqs):
    L = max(len(s) for s in seqs)
    X = np.zeros((len(seqs), L, seqs[0].shape[1]), np.float32)
    m = np.zeros((len(seqs), L), np.float32)
    for i, s in enumerate(seqs):
        X[i, :len(s)] = s; m[i, :len(s)] = 1
    return torch.tensor(X), torch.tensor(m)


def train(runs, A, seed, epochs=20, Qmap=None):
    torch.manual_seed(seed); np.random.seed(seed)
    Xs = [features(r, A, None if Qmap is None else Qmap[r['temp']]) for r in runs]
    Ys = [r['s_true'].astype(np.float32) for r in runs]
    net = Net(); opt = torch.optim.Adam(net.parameters(), 3e-3)
    idx = np.arange(len(runs))
    for ep in range(epochs):
        np.random.shuffle(idx)
        for b in range(0, len(idx), 64):
            bi = idx[b:b + 64]
            X, m = pad([Xs[i] for i in bi]); Y, _ = pad([Ys[i][:, None] for i in bi]); Y = Y[..., 0]
            mu, var = net(X)
            nll = 0.5 * (torch.log(var) + (Y - mu) ** 2 / var)
            loss = (nll * m).sum() / m.sum()
            opt.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(net.parameters(), 1.0); opt.step()
        if ep % 5 == 4:
            print(f'  {A} seed{seed} ep{ep+1} nll={loss.item():.3f}', flush=True)
    return net


def predict(nets, runs, A, Qmap=None):
    out = []
    with torch.no_grad():
        for r in runs:
            X = torch.tensor(features(r, A, None if Qmap is None else Qmap[r['temp']]))[None]
            mus, vs = zip(*[(n(X)[0][0].numpy(), n(X)[1][0].numpy()) for n in nets])
            mus, vs = np.array(mus), np.array(vs)
            mu = mus.mean(0); var = (vs + mus ** 2).mean(0) - mu ** 2
            out.append((mu, var))
    return out


def main():
    for A, B in [('A123-007', 'A123-008'), ('A123-008', 'A123-007')]:
        tr = pickle.load(open(f'{ROOT}/results/trainruns_{A}.pkl', 'rb'))
        nets = [train(tr, A, s) for s in range(5)]
        te = pickle.load(open(f'{ROOT}/results/runs_{A}_to_{B}.pkl', 'rb'))
        preds = predict(nets, te, A)
        pickle.dump([dict(seg=r['seg'], run=r['run'], mu=p[0], var=p[1]) for r, p in zip(te, preds)],
                    open(f'{ROOT}/results/degru_{A}_to_{B}.pkl', 'wb'))
        e = np.concatenate([p[0] - r['s_true'] for r, p in zip(te, preds)])
        print(A, '->', B, 'DE-GRU RMSE', np.sqrt(np.mean(e ** 2)))


if __name__ == '__main__':
    main()
