#!/usr/bin/env python3
"""Mesh-trigger model for 15C(d,d') per analysis region (method adapted from a1954 12Be thr/joint.py; NOT APPLIED to any result).
signal s = raw max in [1150,2048) - event baseline (median samples 0-50); trigger <=> s >= t = 2718 - baseline (exact step);
saturation: s >= 4095 - baseline is censored.
Model per region:  ln s = ln g_run + mu + sigma*N(0,1),  g_run = mesh gain of the run (../gainrun.npy, g.s. based).
Likelihood: recorded mesh events (word 1) truncated at t (and censored at saturation); downscaled events (word 2,3) with a
real in-time signal (s >= 100) UNtruncated.  Fit on runs 32-133 (26-30 misaligned; 13-25 held out).
usage: jfit.py [raw]   (raw: exact threshold from rawall/; default: prototype with ../joined.npy amp and t = 486)"""
import numpy as np, sys, glob, os
from scipy.optimize import minimize
from scipy.stats import norm
RAW = len(sys.argv) > 1 and sys.argv[1] == 'raw'
X = np.load('../joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T; gr = np.load('../gainrun.npy')
res = np.load('../tbres.npy')   # mesh-time residual vs triggered events of the same cell (in-time check), from trig_direct
if RAW:
    if os.path.exists('rawjoin.npy'): B = np.load('rawjoin.npy')
    else:
        B = np.full((len(run), 2), np.nan); key = run.astype(np.int64) * 10**7 + ev.astype(np.int64)
        for f in glob.glob('rawall/run_*.npy'):
            a = np.load(f); r = int(f[-8:-4])
            if not a.size: continue
            k2 = r * 10**7 + a[:, 0].astype(np.int64); j = np.searchsorted(k2, key); j = np.clip(j, 0, len(k2) - 1); hit = k2[j] == key
            B[hit, 0] = a[j[hit], 2]; B[hit, 1] = a[j[hit], 6]
        np.save('rawjoin.npy', B)
    bl = np.where((B[:, 1] > 2150) & (B[:, 1] < 2320), B[:, 1], np.nan)   # corrupted baselines (pulse in samples 0-50) unusable
    s = B[:, 0] - bl; t = 2718 - bl; sat = 4095 - bl
else:
    s = amp.copy(); t = np.full(len(run), 486.); sat = np.full(len(run), 1860.)
ds = (w == 2) | (w == 3); good = np.isfinite(gr) & np.isfinite(s) & (s > 0) & ~((run >= 26) & (run <= 30))
dsok = ds & (s >= 100) & np.isfinite(res) & (np.abs(res) < 120)
rec = (w == 1) & (s >= t) & good
N = {int(l.split()[0]): float(l.split()[9]) for l in open('../../norm/norm_runs.txt') if l[0] != '#'}
REG = [('g.s.', -1, 1, a, a + 5) for a in (10, 15, 20, 25, 30)] + [('Ex1-3.5', 1, 3.5, a, a + 5) for a in (10, 15, 20, 25, 30)] + \
      [('P1 3.5-5.5', 3.5, 5.5, a, a + 5) for a in (10, 15, 20, 25, 30)] + [('P2 5.5-7.5', 5.5, 7.5, a, a + 5) for a in (10, 15, 20, 25, 30)] + \
      [('Ex7.5-12', 7.5, 12, a, a + 10) for a in (10, 20, 30)]
def fit(m):
    R = np.where(m & rec)[0]; U = np.where(m & dsok & good)[0]; lg = np.log(gr)
    def nll(v):
        mu, sg = v[0], np.exp(v[1]); L = 0
        a = lg[R] + mu; z = (np.log(s[R]) - a) / sg; zt = (np.log(t[R]) - a) / sg; zs = (np.log(sat[R]) - a) / sg; cen = s[R] >= sat[R] - 1
        L += np.where(cen, norm.logsf(zs), norm.logpdf(z) - np.log(sg)).sum() - norm.logsf(zt).sum()
        a = lg[U] + mu; z = (np.log(s[U]) - a) / sg; zs = (np.log(sat[U]) - a) / sg; cen = s[U] >= sat[U] - 1
        L += np.where(cen, norm.logsf(zs), norm.logpdf(z) - np.log(sg)).sum()
        return -L
    if len(R) < 10: return None
    r = min((minimize(nll, [m0, np.log(s0)], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-4, maxiter=4000)) for m0 in (5.5, 6.5, 7.0) for s0 in (.15, .3, .6)), key=lambda r: r.fun)
    # profile-likelihood 68% interval on the run-group efficiency via Hessian-free scan of mu,sigma
    return r.x, r.fun, len(R), len(U)
def eps_ev(v, i): mu, sg = v[0], np.exp(v[1]); return norm.sf((np.log(t[i]) - np.log(gr[i]) - mu) / sg)
if __name__ == '__main__':
    tag = 'raw' if RAW else 'proto'; out = open(f'jfit_{tag}.txt', 'w')
    def P(x): print(x); out.write(x + '\n')
    P(f'# {tag}: ' + ('exact per-event threshold' if RAW else 'amp (median 0-300 baseline), t = 486 fixed') + '; fit runs 32-133; NOT APPLIED')
    P('# region thcm | N rec  N ds-unbiased | mu sigma | ds check: fired obs / pred (n) | eps runs 37-87, 98-133, 13-25(held out) | corrected yield per 1e8 beam (trigger model x KE reference): 37-60 61-87 98-115 116-133 | flat chi2/3')
    G = [(37, 60), (61, 87), (98, 115), (116, 133)]
    # non-trigger reference: g.s. (|Ex|<1, KE 1-5, trigger eps ~1) recorded per beam in each run group, relative to runs 37-60,
    # in KE bands -> r_g(KE); the excited regions are divided by it (the late-run loss of fast deuterons, see README)
    KB = np.array([0, 1.5, 2, 2.5, 3, 4, 5, 99]); BG = [sum(N.get(r, 0) for r in set(run[good & (run >= lo) & (run <= hi)].astype(int))) for lo, hi in G]
    RG = np.ones((len(G), len(KB) - 1))
    for j in range(len(KB) - 1):
        k0, k1 = max(KB[j], 1.0), min(KB[j + 1], 5.0) if KB[j] < 5 else 5.0
        if KB[j] >= 5: k0, k1 = 4.0, 5.0
        mm = rec & (np.abs(ex) < 1) & (ke >= k0) & (ke < k1); y0 = (mm & (run >= G[0][0]) & (run <= G[0][1])).sum() / BG[0]
        for g_, (lo, hi) in enumerate(G): RG[g_, j] = (mm & (run >= lo) & (run <= hi)).sum() / BG[g_] / y0
    P('# reference r_g(KE bands ' + ' '.join(f'{a}-{b}' for a, b in zip(KB[:-1], KB[1:])) + '): ' + ' | '.join(' '.join(f'{x:.2f}' for x in r) for r in RG))
    rfac = lambda g_, i: RG[g_, np.clip(np.digitize(ke[i], KB) - 1, 0, len(KB) - 2)]
    for lab, e0, e1, c0, c1 in REG:
        m = good & (ex >= e0) & (ex < e1) & (thc >= c0) & (thc < c1); fm = m & (run >= 32); f = fit(fm)
        if f is None: P(f'{lab:11s} {c0:2d}-{c1:2d} | too few'); continue
        v, nl, nr, nu = f; U = np.where(fm & dsok & (run >= 37))[0]; obs = int((w[U] == 3).sum()); pred = eps_ev(v, U).sum() if len(U) else 0
        def eg(lo, hi):   # beam-weighted efficiency of the recorded population: N_rec / sum(N_rec/eps)
            i = np.where(m & rec & (run >= lo) & (run <= hi))[0]; return len(i) / (1 / eps_ev(v, i).clip(1e-3)).sum() if len(i) else np.nan
        Y = []
        for lo, hi in G:
            i = np.where(m & rec & (run >= lo) & (run <= hi))[0]; B = sum(N.get(r, 0) for r in set(run[good & (run >= lo) & (run <= hi)].astype(int)))
            g_ = G.index((lo, hi)); y = (1 / (eps_ev(v, i).clip(1e-3) * rfac(g_, i))).sum() / B * 1e8 if B else np.nan; dy = np.sqrt(len(i)) / max(len(i), 1) * y; Y.append((y, dy))
        y, dy = np.array(Y).T; mw = np.sum(y / dy ** 2) / np.sum(1 / dy ** 2); c2 = np.sum(((y - mw) / dy) ** 2)
        P(f'{lab:11s} {c0:2d}-{c1:2d} | {nr:6d} {nu:3d} | {v[0]:.3f} {np.exp(v[1]):.3f} | {obs:2d} / {pred:5.1f} ({len(U):2d}) | {eg(37,87):.2f} {eg(98,133):.2f} {eg(13,25):.2f} | '
          + ' '.join(f'{a:7.1f}+-{b:5.1f}' for a, b in Y) + f' | {c2:5.1f}')
