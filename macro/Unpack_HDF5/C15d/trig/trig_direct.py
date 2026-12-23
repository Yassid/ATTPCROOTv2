#!/usr/bin/env python3
"""Direct mesh-trigger efficiency for 15C(d,d'): events taken by the downscaled IC trigger (unbiased beam sample) that also
contain a selected deuteron. word 3 = mesh fired too, word 2 = it did not. eps = N3/(N2+N3) per region.
Input: dd_events.txt (dumpev.C, adopted selection) + ../norm/out/run_XXXX_trig.npz (FRIBDAQ word per evtid)."""
import numpy as np, glob, re, collections
W = {}
for fn in glob.glob('../norm/out/run_*_trig.npz'):
    d = np.load(fn); W[int(d['run'])] = dict(zip(d['evt'].tolist(), d['word'].tolist()))
rows = []
for l in open('dd_events.txt'):
    if l.startswith('#'): continue
    r, e, ke, thl, thc, ex, vz = l.split(); r, e = int(r), int(e)
    if r not in W or e not in W[r]: continue
    rows.append((r, e, float(ke), float(thl), float(thc), float(ex), W[r][e]))
a = np.array(rows); print(f'joined {len(a)} of the selected events; words', collections.Counter(a[:, 6].astype(int)))
ds = a[(a[:, 6] == 2) | (a[:, 6] == 3)]
np.savetxt('ds_events.txt', ds, fmt='%d %d %.4f %.3f %.3f %.4f %d', header='run event ke thlab thcm ex word  (downscaled-IC events with a selected deuteron)')
def eff(m, lab):
    n3 = int(((ds[:, 6] == 3) & m).sum()); n2 = int(((ds[:, 6] == 2) & m).sum()); n = n2 + n3
    print(f'{lab:42s} N {n:5d}  mesh fired {n3:5d}  not {n2:4d}  eps {n3/max(n,1):.3f}')
ex, thc, ke, run = ds[:, 5], ds[:, 4], ds[:, 2], ds[:, 0]
eff(np.ones(len(ds), bool), 'all')
for lo, hi in [(-1, 1), (1, 3), (3, 5), (5, 8), (8, 12)]: eff((ex >= lo) & (ex < hi), f'Ex {lo}-{hi}')
for lo in range(10, 60, 5): eff((thc >= lo) & (thc < lo + 5), f'thcm {lo}-{lo+5}')
for lo, hi in [(0.5, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 5), (5, 18)]: eff((ke >= lo) & (ke < hi), f'KE {lo}-{hi}')
for lo, hi in [(13, 37), (37, 87), (99, 133)]: eff((run >= lo) & (run < hi + 1), f'runs {lo}-{hi}')
