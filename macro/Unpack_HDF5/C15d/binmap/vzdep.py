#!/usr/bin/env python3
"""Recoil test: does the mesh pulse grow with the vertex distance from the pad plane (vz)?  The beam travels from z=1000 to 0;
a scattered heavy recoil leaves the beam hole and ionises along the rest of its path (~vz). Runs 37-133, g.s. and excited.
Median s/g_run (gain-normalised raw pulse) in vz bands, recorded unsaturated events (truncation at threshold noted by the
pile-up fraction) and the unbiased beam sample. NOTHING APPLIED."""
import numpy as np
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T; B = np.load('../trig/resp/rawjoin.npy'); gr = np.load('../trig/gainrun.npy')
bl = np.where((B[:, 1] > 2150) & (B[:, 1] < 2320), B[:, 1], np.nan); s = B[:, 0] - bl; x = s / (2718 - bl); y = s / gr
R = (run >= 37) & (run <= 133) & (run != 39) & np.isfinite(y) & (B[:, 0] < 4090)
rec = R & ((w == 1) | (w == 3)) & (x >= 1); ds = R & ((w == 2) | (w == 3)) & (s >= 100)
VB = [(300, 400), (400, 500), (500, 600), (600, 700), (700, 800), (800, 900)]
print('# median s/g_run [frac s/t<1.2] per vz band (mm from the pad plane)')
print('region                     ' + ''.join(f'{a}-{b}          ' for a, b in VB))
for nm, m in (('g.s. thcm 15-20 (KE~1.8)', (np.abs(ex) < 1) & (thc >= 15) & (thc < 20)),
              ('g.s. thcm 20-25 (KE~2.8)', (np.abs(ex) < 1) & (thc >= 20) & (thc < 25)),
              ('g.s. thcm 25-30 (KE~4.1)', (np.abs(ex) < 1) & (thc >= 25) & (thc < 30)),
              ('Ex1-3.5 thcm 15-25', (ex >= 1) & (ex < 3.5) & (thc >= 15) & (thc < 25)),
              ('P1 thcm 15-25', (ex >= 3.5) & (ex < 5.5) & (thc >= 15) & (thc < 25)),
              ('P2 thcm 15-25', (ex >= 5.5) & (ex < 7.5) & (thc >= 15) & (thc < 25))):
    row = f'{nm:26} '
    for a, b in VB:
        k = rec & m & (vz >= a) & (vz < b)
        row += f'{np.median(y[k]):6.3f}[{np.mean(x[k] < 1.2):.2f}] ' if k.sum() >= 15 else '      -       '
    print(row)
print('\n# beam sample g.s. |Ex|<1 KE 1.5-3.5: median s/g_run per vz band [n]')
m = ds & (np.abs(ex) < 1) & (ke >= 1.5) & (ke < 3.5)
print('   ' + '  '.join(f'{a}-{b}: {np.median(y[m & (vz >= a) & (vz < b)]):.3f} [{(m & (vz >= a) & (vz < b)).sum()}]' if (m & (vz >= a) & (vz < b)).sum() else f'{a}-{b}: -' for a, b in VB))
k = rec & (np.abs(ex) < 1) & (thc >= 15) & (thc < 25)
print('\ncorr(ln s/g, vz) g.s. 15-25 recorded: %.2f   corr(ln s/g, ke): %.2f   (N %d)' % (np.corrcoef(np.log(y[k]), vz[k])[0, 1], np.corrcoef(np.log(y[k]), ke[k])[0, 1], k.sum()))
