#!/usr/bin/env python3
"""Can the kinematic deuteron-deposit model (../trig/resp/kinmesh.py: SRIM D in D2 x2, drift-time spread, integrating response
exp(-t/TD)-exp(-t/TR)) explain the LAB-ANGLE dependence across states?  Test on the UNBIASED beam sample (word 2/3, in-time,
s>=100 or fired) of runs 37-133: correlation of ln(s/g_run) with ln(prediction), scanning TD; and residual vs state.
NOTHING APPLIED."""
import numpy as np, sys
sys.path.insert(0, '../trig/resp'); from kinmesh import predict
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T; B = np.load('../trig/resp/rawjoin.npy')
res = np.load('../trig/tbres.npy'); gr = np.load('../trig/gainrun.npy')
bl = np.where((B[:, 1] > 2150) & (B[:, 1] < 2320), B[:, 1], np.nan); s = B[:, 0] - bl
m = (run >= 37) & (run <= 133) & (run != 39) & ((w == 2) | (w == 3)) & np.isfinite(s) & (s >= 100) & np.isfinite(gr) & \
    np.isfinite(res) & (np.abs(res) < 120) & (ke >= .8) & (ke < 6) & (ex > -1) & (ex < 12) & (B[:, 0] < 4090)
i = np.where(m)[0]; y = np.log(s[i] / gr[i]); exc = ex[i] >= 1
print(f'# N = {len(i)} beam-sample events (g.s. {(~exc).sum()}, excited {exc.sum()})')
print('# TR TD | corr all | corr g.s. | corr excited | mean residual excited - g.s. (ln) | corr(ln s, thlab) for reference')
for TR in (10., 30.):
    for TD in (60., 120., 250., 400., 1000.):
        p, _ = predict(ke[i], thl[i], vz[i], TR, TD); lp = np.log(p); ok = np.isfinite(lp)
        a, b = np.polyfit(lp[ok], y[ok], 1); r = y - (a * lp + b)
        print(f'{TR:4.0f} {TD:5.0f} | {np.corrcoef(lp[ok], y[ok])[0,1]:.2f} | {np.corrcoef(lp[ok&~exc], y[ok&~exc])[0,1]:.2f} | '
              f'{np.corrcoef(lp[ok&exc], y[ok&exc])[0,1]:.2f} | {r[ok&exc].mean()-r[ok&~exc].mean():+.2f} (slope {a:.2f}) | {np.corrcoef(thl[i], y)[0,1]:.2f}')
