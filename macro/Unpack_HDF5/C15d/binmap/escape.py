#!/usr/bin/env python3
"""Does the deuteron STOP inside the active volume? range(KE) (SRIM deuteron in D2 table x2 = 300 torr, as ../trig/resp/kinmesh.py)
vs path to r = 250 mm / pad plane z = 0 / entrance z = 1000 from the fitted vertex. stop margin = path - range (mm).
Beam (downscaled-IC) sample fired fraction for stoppers vs escapers, every state; recorded escape fraction per bin. NOTHING APPLIED."""
import numpy as np, sys
sys.path.insert(0, '../trig/resp'); from kinmesh import rng_of
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T; B = np.load('../trig/resp/rawjoin.npy')
bl = np.where((B[:, 1] > 2150) & (B[:, 1] < 2320), B[:, 1], np.nan); x = (B[:, 0] - bl) / (2718 - bl)
c, s = np.cos(np.radians(thl)), np.sin(np.radians(thl))
with np.errstate(divide='ignore', invalid='ignore'):
    path = np.minimum(np.where(c > 1e-6, vz / c, np.where(c < -1e-6, (vz - 1000) / c, np.inf)), np.where(s > 1e-6, 250 / s, np.inf))
rg = rng_of(ke); marg = path - rg; stop = marg > 0
R = (run >= 37) & (run <= 133) & (run != 39); ds = R & ((w == 2) | (w == 3)); rec = R & ((w == 1) | (w == 3))
print('# beam sample, runs 37-133: fired/all   [range, path from the fitted KE, thlab, vz]')
for nm, sel in (('g.s. |Ex|<1', np.abs(ex) < 1), ('Ex 1-3.5', (ex >= 1) & (ex < 3.5)), ('Ex 3.5-8', (ex >= 3.5) & (ex < 8)), ('Ex 8-12', (ex >= 8) & (ex < 12))):
    for lab, k in (('stops  ', stop), ('escapes', ~stop)):
        m = ds & sel & k; f = (m & (w == 3)).sum()
        print(f'{nm:12} {lab} | {f:3d} / {m.sum():3d}' + (f' = {f/m.sum():.2f}' if m.sum() else '') + f' | median s/t unfired {np.nanmedian(x[m & (w==2)]) if (m&(w==2)).sum() else np.nan:.2f}')
print('\n# recorded, per bin: N | escape fraction | median range, path (mm) | frac s/t<1.2 stoppers / escapers')
ST = [('g.s.', -1, 1), ('Ex 1-3.5', 1, 3.5), ('P1 3.5-5.5', 3.5, 5.5), ('P2 5.5-7.5', 5.5, 7.5), ('Ex 7.5-12', 7.5, 12)]
for nm, a, b in ST:
    for t0 in range(10, 45, 5):
        m = rec & (ex >= a) & (ex < b) & (thc >= t0) & (thc < t0 + 5) & (x >= 1)
        if m.sum() < 20: continue
        p1 = np.mean(x[m & stop] < 1.2) if (m & stop).sum() else np.nan; p2 = np.mean(x[m & ~stop] < 1.2) if (m & ~stop).sum() else np.nan
        print(f'{nm:11} {t0}-{t0+5} | {m.sum():6d} | {np.mean(~stop[m]):.2f} | {np.median(rg[m]):5.0f} {np.median(path[m]):5.0f} | {p1:.2f} / {p2:.2f}')
