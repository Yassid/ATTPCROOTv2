#!/usr/bin/env python3
"""Fit Ngs/N_eff (per run, runs 37-133) = C x X^alpha for candidate live-time ratios X; alpha ~ 1 supports X as the missing
factor. Also against IC rate (ch4 / ch0 clock if ch0 is a clock) to separate live time from rate effects. NOTHING APPLIED."""
import numpy as np
from scipy.optimize import minimize_scalar
A = np.loadtxt('live_runs.txt'); r = A[:, 0].astype(int)
NR = {int(l.split()[0]): (float(l.split()[9]), float(l.split()[10])) for l in open('../norm/norm_runs.txt') if l[0] != '#'}
sel = np.array([(x in NR) and 37 <= x <= 133 and NR[x][1] > 50 and x not in (59, 32) for x in r]); A = A[sel]; r = r[sel]
y = np.array([NR[x][1] / NR[x][0] for x in r]); e = y / np.sqrt([NR[x][1] for x in r])
def fitx(X):
    def c2(a):
        u = y / X**a; w = 1 / (e / X**a)**2; m = np.sum(u * w) / np.sum(w); return np.sum(((u - m) ** 2) * w)
    o = minimize_scalar(c2, bounds=(-5, 5), method='bounded'); a = o.x
    h = 1e-3; curv = (c2(a + h) - 2 * c2(a) + c2(a - h)) / h**2; return a, np.sqrt(2 / curv) * np.sqrt(o.fun / (len(y) - 2)), o.fun / (len(y) - 2), c2(0) / (len(y) - 1)
rate = A[:, 6]   # ch0 (free clock?) total, used only as a proxy denominator below
for nm, X in (('live_mesh/live_ds', A[:, 4] / A[:, 3]), ('live_all/live_ds', A[:, 1] / A[:, 3]), ('live_mesh', A[:, 4]),
              ('clock live ch1/ch0', A[:, 7]), ('live_mesh/clock', A[:, 4] / A[:, 7])):
    a, da, c2a, c20 = fitx(X); print(f'{nm:22} alpha = {a:+.2f} +- {da:.2f}   chi2/ndf {c20:.2f} -> {c2a:.2f}   X range {X.min():.3f}-{X.max():.3f}')

# rate vs live time: rate proxy = ic_sca / ch0 (ch0 = free-running count; ratio ch1/ch0 behaves as a live clock)
S = {}
for x in r:
    z = np.load(f'../norm/out/run_{x:04d}_trig.npz'); S[x] = z['scalers'].astype(float)
rt = np.array([S[x][4] / S[x][0] for x in r]); lm = A[:, 4] / A[:, 3]
print('\ncorr(rate proxy, live_mesh/live_ds) = %.2f' % np.corrcoef(rt, lm)[0, 1])
a, da, c2a, c20 = fitx(rt / rt.mean()); print(f'rate alone             alpha = {a:+.2f} +- {da:.2f}   chi2/ndf {c20:.2f} -> {c2a:.2f}')
# two-variable: y = C x lm^a x rt^b
from scipy.optimize import minimize
def c2ab(p):
    X = lm**p[0] * (rt / rt.mean())**p[1]; u = y / X; w = 1 / (e / X)**2; m = np.sum(u * w) / np.sum(w); return np.sum(((u - m)**2) * w)
o = minimize(c2ab, [1, 0], method='Nelder-Mead'); H = np.zeros((2, 2)); h = 1e-3
for i in range(2):
    for j in range(2):
        d = np.zeros(2); d[i] += h; g = np.zeros(2); g[j] += h
        H[i, j] = (c2ab(o.x + d + g) - c2ab(o.x + d - g) - c2ab(o.x - d + g) + c2ab(o.x - d - g)) / (4 * h * h)
C = np.linalg.inv(H / 2) * o.fun / (len(y) - 3)
print(f'both: alpha(live) = {o.x[0]:+.2f} +- {np.sqrt(C[0,0]):.2f}, beta(rate) = {o.x[1]:+.2f} +- {np.sqrt(C[1,1]):.2f}, chi2/ndf {o.fun/(len(y)-3):.2f}')
print('outliers (live_mesh < 0.5):', [(int(x), round(v, 3)) for x, v in zip(r, A[:, 4]) if v < .5])
