#!/usr/bin/env python3
"""Trigger exposure of every (state window x theta_cm bin) of the runs 37-133 angular distribution. MEASURED QUANTITIES ONLY,
NOTHING APPLIED.  Input: ../trig/joined.npy (adopted selection, dumpev.C: run ev ke thlab thcm ex vz amp word),
../trig/tbres.npy (in-time residual), ../norm/norm_runs.txt (D = ic_sca/ic_ds).
Per bin:
  KE of the recorded deuterons (median, fractions 2-4, >=4, >=5 MeV)
  beam (downscaled-IC) sample: n, fired (word 3), in-time real-signal subset (jfit dsok without the raw cut)
  direct eps = N_recorded(mesh) / sum_run D_run N_ds(run), and relative to the g.s. KE 1-4 reference (common scale ~0.6 unexplained)
  KE-only indicative depletion factor <1/eps_rel(KE)> using the g.s. direct eps in KE bands (state-independence NOT shown)"""
import numpy as np
from scipy.stats import chi2
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T; res = np.load('../trig/tbres.npy')
R = (run >= 37) & (run <= 133) & (run != 39)
D = {int(l.split()[0]): float(l.split()[3]) for l in open('../norm/norm_runs.txt') if l[0] != '#'}
Dv = np.array([D.get(int(r), np.nan) for r in run]); R &= np.isfinite(Dv)
rec = (w == 1) | (w == 3); ds = (w == 2) | (w == 3); intime = ds & np.isfinite(res) & (np.abs(res) < 120)

def gci(k, n):   # Garwood 68 % on a Poisson count
    return (chi2.ppf(.16, 2 * k) / 2 if k else 0.), chi2.ppf(.84, 2 * k + 2) / 2

def direct(m):
    nr = (m & rec).sum(); nd = (m & ds).sum(); exp = (Dv[m & ds]).sum()
    if nd == 0: return nr, 0, np.nan, (np.nan, np.nan)
    lo, hi = gci(nd, 0); Dm = exp / nd
    return nr, nd, nr / exp, (nr / (hi * Dm), nr / (lo * Dm) if lo > 0 else np.inf)

GS = R & (np.abs(ex) < 1)
_, _, e0, _ = direct(GS & (ke >= 1) & (ke < 4))
KB = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 7), (7, 99)]; ER = []
print('# direct eps of g.s. (|Ex|<1) in KE bands, runs 37-133; reference KE 1-4: eps0 = %.3f' % e0)
print('# KE band | N rec | N ds (fired, in-time) | eps | eps/eps0 [68%]')
for a, b in KB:
    m = GS & (ke >= a) & (ke < b); nr, nd, e, (lo, hi) = direct(m); ER.append(e / e0 if nd else np.nan)
    print(f'KE {a:3}-{b:<3} | {nr:6d} | {nd:3d} ({(m & (w == 3)).sum():3d}, {(m & intime).sum():3d}) | {e:.3f} | {e / e0:.2f} [{lo / e0:.2f}, {hi / e0:.2f}]')
ER = np.array(ER); ER[0] = ER[1] if not np.isfinite(ER[0]) else ER[0]
ki = np.clip(np.searchsorted([b for a, b in KB], ke, side='right'), 0, len(KB) - 1)
erel = np.clip(ER[ki], 0.05, 1.0)   # >1 clipped: the reference is the best case

ST = [('g.s.', -1, 1), ('Ex 1-3.5', 1, 3.5), ('P1 3.5-5.5', 3.5, 5.5), ('P2 5.5-7.5', 5.5, 7.5), ('Ex 7.5-12', 7.5, 12)]
print('\n# state window | thcm | N rec | KE median [p10 p90] | frac KE 2-4, >=4, >=5 | beam: n ds (fired) | eps/eps0 [68%] | '
      'KE-only factor <1/eps_rel> | flag')
for nm, a, b in ST:
    for t0 in range(10, 45, 5):
        m = R & (ex >= a) & (ex < b) & (thc >= t0) & (thc < t0 + 5); mr = m & rec
        if mr.sum() < 20: continue
        k = ke[mr]; f24 = np.mean((k >= 2) & (k < 4)); f4 = np.mean(k >= 4); f5 = np.mean(k >= 5)
        nr, nd, e, (lo, hi) = direct(m); F = np.mean(1 / erel[mr])
        flag = 'DEPLETED' if f4 > .3 else ('partly' if f4 > .1 else ('2-4 MeV' if f24 > .5 else 'clean'))
        dtxt = f'{e / e0:5.2f} [{lo / e0:.2f}, {hi / e0:.2f}]' if nd else '   -  [no beam events]'
        print(f'{nm:11} {t0}-{t0 + 5} | {nr:6d} | {np.median(k):5.2f} [{np.percentile(k, 10):5.2f} {np.percentile(k, 90):5.2f}] | '
              f'{f24:.2f} {f4:.2f} {f5:.2f} | {nd:3d} ({(m & (w == 3)).sum():3d}) | {dtxt} | {F:5.2f} | {flag}')
