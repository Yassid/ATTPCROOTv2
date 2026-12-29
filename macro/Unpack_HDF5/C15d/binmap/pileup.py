#!/usr/bin/env python3
"""Mesh pulse of RECORDED deuterons per (state window x theta_cm) bin, runs 37-133, and the beam-sample fired fraction pooled
over KE. x = s/t (raw pulse over the event's own threshold, both above the event baseline); s/t >= 1 by construction for
recorded events. A distribution piled up at x ~ 1 is the upper tail of a population mostly below threshold (cf. the (p,p')
continuum diagnostic). Gain is NOT divided out (runs pooled); compare bins, not absolute values. NOTHING APPLIED."""
import numpy as np
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T; B = np.load('../trig/resp/rawjoin.npy')
bl = np.where((B[:, 1] > 2150) & (B[:, 1] < 2320), B[:, 1], np.nan); s = B[:, 0] - bl; t = 2718 - bl; x = s / t
R = (run >= 37) & (run <= 133) & (run != 39) & np.isfinite(x); rec = R & ((w == 1) | (w == 3)) & (x >= 1); ds = R & ((w == 2) | (w == 3))
ST = [('g.s.', -1, 1), ('Ex 1-3.5', 1, 3.5), ('P1 3.5-5.5', 3.5, 5.5), ('P2 5.5-7.5', 5.5, 7.5), ('Ex 7.5-12', 7.5, 12)]
print('# recorded events: N | median s/t | frac s/t<1.2 | frac s/t<1.5 | KE median | thlab median      (runs 37-133)')
for nm, a, b in ST:
    for t0 in range(10, 45, 5):
        m = rec & (ex >= a) & (ex < b) & (thc >= t0) & (thc < t0 + 5)
        if m.sum() < 20: continue
        print(f'{nm:11} {t0}-{t0+5} | {m.sum():6d} | {np.median(x[m]):.2f} | {np.mean(x[m] < 1.2):.3f} | {np.mean(x[m] < 1.5):.3f} | '
              f'{np.median(ke[m]):5.2f} | {np.median(thl[m]):5.1f}')
print('\n# beam (downscaled-IC) sample, runs 37-133: fired / all, and unfired with s/t > 0.4 (clearly real, just below threshold)')
for nm, sel in (('g.s. |Ex|<1', np.abs(ex) < 1), ('Ex 1-3.5', (ex >= 1) & (ex < 3.5)), ('Ex 3.5-8', (ex >= 3.5) & (ex < 8)), ('Ex 8-12', (ex >= 8) & (ex < 12))):
    for a, b in ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 99)):
        m = ds & sel & (ke >= a) & (ke < b)
        if m.sum() == 0: continue
        f = (m & (w == 3)).sum(); u = m & (w == 2)
        print(f'{nm:12} KE {a}-{b:<2} | {f:3d} / {m.sum():3d} = {f/m.sum():.2f} | unfired s/t>0.4: {(u & (x > .4)).sum():2d}  s/t of unfired: {np.round(np.sort(x[u]),2)}')
