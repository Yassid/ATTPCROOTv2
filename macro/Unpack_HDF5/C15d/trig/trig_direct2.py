#!/usr/bin/env python3
"""DIRECT mesh-trigger efficiency of 15C(d,d') from the downscaled-IC (unbiased beam) sample, per analysis region.
Events taken by the downscaled IC trigger (word 2 or 3) that hold a selected deuteron (adopted cuts) with a REAL,
IN-TIME mesh signal: amplitude >= 100 ADC (below = no signal at all, fake/pile-up track) and mesh-pulse time within
120 TB of the triggered events of the same (theta_lab, vz) cell. eps = N(word 3)/N. The sample is beam-proportional,
so over a run range it is the beam-weighted efficiency the yields need. Wilson 68% intervals."""
import numpy as np
X = np.load('joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = [X[:, i] for i in range(9)]; res = np.load('tbres.npy')
ds = (w == 2) | (w == 3); real = ds & (amp >= 100) & np.isfinite(res) & (np.abs(res) < 120)
def wil(k, n, z=1.0):
    if n == 0: return np.nan, np.nan, np.nan
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, c - h, c + h
out = open('trig_direct2.txt', 'w')
def row(lab, m, rr):
    for lo, hi in rr:
        mm = real & m & (run >= lo) & (run <= hi); n = int(mm.sum()); k = int((mm & (w == 3)).sum()); p, a, b = wil(k, n)
        s = f'{lab:28s} runs {lo:3d}-{hi:3d}  N {n:3d} trig {k:3d}  eps {p:.2f} [{a:.2f},{b:.2f}]'; print(s); out.write(s + '\n')
R = [(13, 25), (32, 133), (37, 133), (37, 87), (98, 133)]
out.write('# ' + __doc__.replace('\n', '\n# ') + '\n')
row('g.s. all angles', (ex > -1) & (ex < 1), R)
for lo in (10, 15, 20, 25):
    row(f'g.s. thcm {lo}-{lo+5}', (ex > -1) & (ex < 1) & (thc >= lo) & (thc < lo + 5), [(37, 133)])
row('Ex 1-3', (ex > 1) & (ex < 3), [(37, 133)])
row('P1 window Ex 3.5-5.5', (ex > 3.5) & (ex < 5.5), [(13, 36), (37, 133)])
row('P2 window Ex 5.5-7.5', (ex > 5.5) & (ex < 7.5), [(13, 36), (37, 133)])
row('Ex 3.5-7.5 thcm 10-20', (ex > 3.5) & (ex < 7.5) & (thc >= 10) & (thc < 20), [(37, 133)])
row('Ex 3.5-7.5 thcm 20-35', (ex > 3.5) & (ex < 7.5) & (thc >= 20) & (thc < 35), [(37, 133)])
row('Ex 7.5-12', (ex > 7.5) & (ex < 12), [(37, 133)])
row('EXCESS thlab 40-60 KE 0.5-4', (thl >= 40) & (thl < 60) & (ke >= 0.5) & (ke < 4), [(13, 36), (37, 133)])
