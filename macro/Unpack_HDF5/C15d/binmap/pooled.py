#!/usr/bin/env python3
"""Direct-count efficiency (no pulse model) pooled by theta_lab, runs 37-133, relative to the g.s. KE 1-4 reference (eps0).
eps = N_recorded(mesh) / sum_run D_run N_ds ; D = ic_sca/ic_ds. Also the fired fraction of the beam sample with a Clopper-Pearson
68 % interval. NOTHING APPLIED."""
import numpy as np
from scipy.stats import chi2, beta
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T
D = {int(l.split()[0]): float(l.split()[3]) for l in open('../norm/norm_runs.txt') if l[0] != '#'}
Dv = np.array([D.get(int(r), np.nan) for r in run])
R = (run >= 37) & (run <= 133) & (run != 39) & np.isfinite(Dv) & (ex > -1) & (ex < 12)
rec = (w == 1) | (w == 3); ds = (w == 2) | (w == 3)
def direct(m):
    nr = (m & rec).sum(); nd = (m & ds).sum(); Dm = Dv[m & ds].mean() if nd else np.nan
    lo = chi2.ppf(.16, 2 * nd) / 2 if nd else 0; hi = chi2.ppf(.84, 2 * nd + 2) / 2
    return nr, nd, nr / (nd * Dm), nr / (hi * Dm), (nr / (lo * Dm) if lo else np.inf)
def cp(k, n): return (beta.ppf(.16, k, n - k + 1) if k else 0, beta.ppf(.84, k + 1, n - k) if k < n else 1)
e0 = direct(R & (np.abs(ex) < 1) & (ke >= 1) & (ke < 4))[2]
print(f'# eps0 (g.s. KE 1-4) = {e0:.3f}')
print('# region | N rec | N ds | eps/eps0 [68%] | beam fired/all [68%]')
for nm, m in (('g.s. KE1-4 thlab>=72 (ref)', (np.abs(ex) < 1) & (ke >= 1) & (ke < 4) & (thl >= 72)),
              ('all KE1-4 thlab>=72', (ke >= 1) & (ke < 4) & (thl >= 72)),
              ('excited KE1-4 thlab>=72', (ex >= 1) & (ke >= 1) & (ke < 4) & (thl >= 72)),
              ('all KE1-4 thlab 65-72', (ke >= 1) & (ke < 4) & (thl >= 65) & (thl < 72)),
              ('all KE1-4 thlab 55-65', (ke >= 1) & (ke < 4) & (thl >= 55) & (thl < 65)),
              ('all KE1-4 thlab 45-55', (ke >= 1) & (ke < 4) & (thl >= 45) & (thl < 55)),
              ('all KE1-4 thlab <45', (ke >= 1) & (ke < 4) & (thl < 45)),
              ('all KE1-4 thlab <72', (ke >= 1) & (ke < 4) & (thl < 72)),
              ('all KE>=5', ke >= 5),
              ('P1 3.5-5.5 thcm 10-30', (ex >= 3.5) & (ex < 5.5) & (thc >= 10) & (thc < 30)),
              ('P2 5.5-7.5 thcm 10-30', (ex >= 5.5) & (ex < 7.5) & (thc >= 10) & (thc < 30)),
              ('P1+P2 thcm 10-30', (ex >= 3.5) & (ex < 7.5) & (thc >= 10) & (thc < 30)),
              ('Ex 1-3.5 thcm 15-25', (ex >= 1) & (ex < 3.5) & (thc >= 15) & (thc < 25))):
    nr, nd, e, lo, hi = direct(R & m); k = (R & m & (w == 3)).sum(); a, b = cp(k, nd) if nd else (np.nan, np.nan)
    print(f'{nm:28} | {nr:6d} | {nd:3d} | {e/e0:.2f} [{lo/e0:.2f}, {hi/e0:.2f}] | {k}/{nd} [{a:.2f}, {b:.2f}]')
