#!/usr/bin/env python3
"""Linear mesh response learned from recorded traces (method of a1954 12Be mesh/resp.py):
mesh(bin j) = sum_k h_k q(j-k), q = pad-charge time profile (sum of hit trace integrals per 8 TB, all hits, prof/).
Mesh = raw trace (tr/) minus the median of samples 0-50, resampled to 8-TB bins: centre_j = t0 + rt*8*(j+.5).
Scan rt (mesh samples per TB) and t0; fit on odd runs, test on even runs and vice versa. -> respfit.npz"""
import numpy as np, glob, os, sys
from scipy.stats import spearmanr
def load():
    P, M, I = [], [], []
    for f in sorted(glob.glob('tr/run_*.npz')):
        r = int(f[-8:-4]); pf = f'prof/run_{r:04d}.bin'
        if not os.path.exists(pf): continue
        a = np.fromfile(pf, np.float32).reshape(-1, 67); ix = {int(e): j for j, e in enumerate(a[:, 0])}; d = np.load(f)
        for e, w, x in zip(d['evt'], d['word'], d['raw']):
            j = ix.get(int(e))
            if j is None: continue
            P.append(a[j, 3:] / 1e5); x = x.astype(np.float32); M.append(x - np.median(x[:50])); I.append((r, e, w, np.median(x[:50])))
    return np.array(P), np.array(M), np.array(I, float)
NB, K, PRE = 64, 40, 1
def resample(M, rt, t0):
    n = max(int(rt * 4), 1); c = t0 + rt * 8 * (np.arange(NB) + .5); Y = np.full((len(M), NB), np.nan)
    for j, cc in enumerate(c):
        a, b = int(cc) - n, int(cc) + n + 1
        if b <= 2048 and a >= 0: Y[:, j] = M[:, a:b].mean(1)
    return Y
def win(rt, t0):  # bins inside the trace and inside the trigger window [1150, 2048)
    c = t0 + rt * 8 * (np.arange(NB) + .5); return (c - rt * 4 >= 1150) & (c + rt * 4 < 2048)
def design(Q):
    X = np.zeros((len(Q), NB, K))
    for j in range(NB):
        for a in range(K):
            i = j - a + PRE
            if 0 <= i < NB: X[:, j, a] = Q[:, i]
    return X
def fitk(X, Y, lam=3e-2):
    x = X.reshape(-1, X.shape[2]); y = Y.reshape(-1); g = np.isfinite(y); x, y = x[g], y[g]; S = x.T @ x; R = np.diff(np.eye(K), 2, axis=0)
    return np.linalg.solve(S + lam * np.trace(S) / K * (R.T @ R), x.T @ y)
if __name__ == '__main__':
    P, M, I = load(); m = M[:, 1150:2048].max(1); ok = (m < 1700) & (P.sum(1) > 0); odd = I[:, 0] % 2 == 1; X = design(P)
    print('events', len(P), 'usable', ok.sum(), 'runs', len(set(I[:, 0])))
    best = (9e9,)
    for rt in np.arange(3.7, 4.21, .1):
        for t0 in range(1040, 1111, 10):
            Y = resample(M, rt, t0); e = 0
            for a in (odd, ~odd): h = fitk(X[a & ok], Y[a & ok]); e += np.nanmean((X[~a & ok] @ h - Y[~a & ok]) ** 2)
            e = np.sqrt(e / 2); best = min(best, (e, rt, t0))
    e, rt, t0 = best; Y = resample(M, rt, t0); print(f'best: test rms {e:.1f} ADC per bin, rt {rt:.2f} samples/TB, t0 {t0}; rms of the mesh itself {np.sqrt(np.nanmean(Y[ok]**2)):.1f}'); W = win(rt, t0)
    p = np.zeros(len(P))
    for a in (odd, ~odd): p[~a] = (X[~a] @ fitk(X[a & ok], Y[a & ok]))[:, W].max(1)
    h = fitk(X[ok], Y[ok]); print('kernel', h.round(1).tolist())
    u = ok & (m > 100); r_ = np.log(p[u].clip(5) / m[u]); print(f'pred vs meas (held-out): spearman {spearmanr(p[u], m[u])[0]:.2f}, median pred/meas {np.exp(np.median(r_)):.2f}, 68% log width {np.subtract(*np.percentile(r_, [84, 16]))/2:.2f}')
    for lo, hi in ((13, 25), (26, 48), (49, 87), (88, 133)):
        k = u & (I[:, 0] >= lo) & (I[:, 0] <= hi)
        if k.sum() > 20: rr = np.log(p[k].clip(5) / m[k]); print(f'  runs {lo}-{hi}: n {k.sum()} spearman {spearmanr(p[k], m[k])[0]:.2f} median pred/meas {np.exp(np.median(rr)):.2f} width {np.subtract(*np.percentile(rr, [84, 16]))/2:.2f}')
    np.savez('respfit.npz', rt=rt, t0=t0, h=h, p=p, m=m, I=I, Psum=P.sum(1))
