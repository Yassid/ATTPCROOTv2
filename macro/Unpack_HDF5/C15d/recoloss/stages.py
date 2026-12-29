#!/usr/bin/env python3
"""Where are fast deuterons lost in late runs?  Stage counts per beam ion, runs 98-133 vs 37-87, for tracks on g.s. kinematics
estimated at PATTERN level (KE from Brho as a deuteron, pattern polar angle, Ebeam 191.25, |Ex|<1.5).
S0 valid pattern track (IC [1074,1201] single pulse, vtxz 300-900)   S1 + inside the deuteron gate (gain-matched plane)
S2 + fitted (in dd ntuple)   S3 + chi2/ndf<5, fitted KE 0.5-18, fitted vz 300-900  (adopted cuts except the transforms)"""
import numpy as np, json
from matplotlib.path import Path
P = np.fromfile('pts.bin', np.float32).reshape(-1, 11); D = np.fromfile('dd.bin', np.float32).reshape(-1, 9)
run, ev, tid, sq, br, pol, ic, npl, vz, vr, ncl = P.T
G = Path(np.array(json.load(open('../pid/deuteron_C15d.json'))['vertices'])); ing = G.contains_points(np.c_[sq, br])
key = lambda r, e, t: (r.astype(np.int64) * 10**7 + e.astype(np.int64)) * 100 + t.astype(np.int64)
kp = key(run, ev, tid); kd = key(D[:, 0], D[:, 1], D[:, 2]); o = np.argsort(kd); kd = kd[o]; D = D[o]
j = np.clip(np.searchsorted(kd, kp), 0, len(kd) - 1); fit = kd[j] == kp; Dj = D[j]
adop = fit & (Dj[:, 6] < 5) & (Dj[:, 3] > .5) & (Dj[:, 3] < 18) & (Dj[:, 5] > 300) & (Dj[:, 5] < 900)
md, u = 1875.613, 931.494; mC = 15 * u + 9.8732 - 6 * .511; Tb = 191.25; Eb = Tb + mC; pb = np.sqrt(Eb**2 - mC**2)
th = pol.astype(float); th = np.where(th > 90, 180 - th, th); p = br * 299.792458; T = np.sqrt(p**2 + md**2) - md
Ed = T + md; c = np.cos(np.radians(th)); M2 = (Eb + md - Ed)**2 - (pb**2 + p**2 - 2 * pb * p * c); ex = np.sqrt(np.clip(M2, 0, None)) - mC
N = {int(l.split()[0]): float(l.split()[9]) for l in open('../norm/norm_runs.txt') if l[0] != '#'}
base = (ic >= 1074) & (ic <= 1201) & (npl == 1) & (vz > 300) & (vz < 900) & (np.abs(ex) < 1.5) & (br > 0)
GR = [(37, 87), (98, 133)]; B = [sum(N.get(r, 0) for r in set(run[base & (run >= a) & (run <= b)].astype(int)) if r not in (39,)) for a, b in GR]
print('beam (N_eff)', ['%.3e' % x for x in B])
print('KE(Brho) band | thlab median | per 1e8 beam, early: S0 S1 S2 S3 | late/early ratio: S0 S1 S2 S3 | conditional late/early: gate|S0 fit|gate cuts|fit')
for a, b in ((1, 1.5), (1.5, 2), (2, 2.5), (2.5, 3), (3, 4), (4, 5), (5, 7), (7, 10)):
    m = base & (T >= a) & (T < b); st = [m, m & ing, m & ing & fit, m & ing & adop]; R = []
    for g, (lo, hi) in enumerate(GR):
        k = (run >= lo) & (run <= hi) & (run != 39); R.append([(s & k).sum() for s in st])
    R = np.array(R, float); y = R / np.array(B)[:, None] * 1e8; rat = y[1] / y[0]
    cond = lambda i: (R[1, i] / R[1, i - 1]) / (R[0, i] / R[0, i - 1])
    print(f'KE {a:4}-{b:<4} | {np.median(th[m]):5.1f} | ' + ' '.join(f'{x:7.0f}' for x in y[0]) + ' | ' + ' '.join(f'{x:.3f}' for x in rat) + ' | ' + ' '.join(f'{cond(i):.3f}' for i in (1, 2, 3)))
print('\n--- track size of S1 tracks (in gate, g.s. kinematics): nclusters and arclen percentiles, early vs late')
for a, b in ((1.5, 2), (3, 4), (4, 5), (5, 7)):
    m = base & ing & (T >= a) & (T < b)
    for lo, hi in GR:
        k = m & (run >= lo) & (run <= hi); print(f'KE {a}-{b} runs {lo}-{hi}: n {k.sum():6d}  nclusters p5/25/50 {np.percentile(ncl[k],[5,25,50]).round(0)}  frac<=40 {np.mean(ncl[k]<=40):.3f}  sqrt dEdx median {np.median(sq[k]):.2f}')
print('minimum nclusters in the whole points file:', ncl.min(), ' fraction at <=32:', np.mean(ncl <= 32).round(4))
