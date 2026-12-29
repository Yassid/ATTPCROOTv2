#!/usr/bin/env python3
"""Drift-time-spread test on the RAW mesh traces (../trig/resp/tr/, ~400 selected deuterons per run + beam-sample events).
Per trace: baseline (median 0-50), peak in [1150,2048), 10 % and 90 % crossings before the peak (rise = t90 - t10, samples).
Prediction: charge arrival spread dt = L |cos thlab| / 3.6364 mm/TB x 3.95 samples/TB with L = min(range, path) (kinmesh geometry).
Joined to the adopted selection by run/event. Runs 37-133. NOTHING APPLIED."""
import numpy as np, glob, sys
sys.path.insert(0, '../trig/resp'); from kinmesh import rng_of
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T
key = run.astype(np.int64) * 10**7 + ev.astype(np.int64); o = np.argsort(key); ks = key[o]
rows = []
for f in sorted(glob.glob('../trig/resp/tr/run_*.npz')):
    r = int(f[-8:-4])
    if r < 37 or r > 133 or r == 39: continue
    z = np.load(f); E, T = z['evt'], z['raw'].astype(float)
    if not len(E): continue
    b = np.median(T[:, :50], 1); y = T - b[:, None]; seg = y[:, 1150:2048]; ip = seg.argmax(1); pk = seg[np.arange(len(E)), ip]
    for i in range(len(E)):
        s = seg[i, :ip[i] + 1]; p = pk[i]
        if p < 100: continue
        a10 = np.nonzero(s < .1 * p)[0]; a90 = np.nonzero(s < .9 * p)[0]
        if not len(a10) or not len(a90): continue
        rows.append((r, E[i], p, b[i], a90[-1] - a10[-1], 1150 + ip[i]))
A = np.array(rows, float); k = A[:, 0].astype(np.int64) * 10**7 + A[:, 1].astype(np.int64)
j = np.clip(np.searchsorted(ks, k), 0, len(ks) - 1); ok = ks[j] == k; A = A[ok]; J = o[j[ok]]
KE, TL, EX, VZ, TC = ke[J], thl[J], ex[J], vz[J], thc[J]; pk, base, rise = A[:, 2], A[:, 3], A[:, 4]
c, s = np.cos(np.radians(TL)), np.sin(np.radians(TL))
with np.errstate(divide='ignore', invalid='ignore'):
    path = np.minimum(np.where(c > 1e-6, VZ / c, np.inf), np.where(s > 1e-6, 250 / s, np.inf))
L = np.minimum(rng_of(KE), path); dtp = L * np.abs(c) / 3.6364 * 3.95
sat = pk + base >= 4090
np.save('risetime.npy', np.c_[A[:, 0], A[:, 1], KE, TL, EX, TC, pk, rise, dtp, sat])
print(f'# {len(A)} traces joined (runs 37-133). rise = t90-t10 (samples); dt_pred = drift spread (samples); peak above baseline (ADC)')
print('# KE band | thlab | N | median rise | median dt_pred | median peak | frac saturated')
for ka, kb in ((1, 2), (2, 3), (3, 4.5)):
    for ta, tb in ((30, 45), (45, 55), (55, 65), (65, 72), (72, 78), (78, 90)):
        m = (KE >= ka) & (KE < kb) & (TL >= ta) & (TL < tb)
        if m.sum() < 8: continue
        print(f'KE {ka}-{kb} | {ta}-{tb} | {m.sum():5d} | {np.median(rise[m]):6.1f} | {np.median(dtp[m]):6.1f} | {np.median(pk[m]):6.0f} | {sat[m].mean():.2f}')
u = ~sat & (KE >= 1) & (KE < 4.5)
print('corr(rise, dt_pred) KE 1-4.5 unsaturated: %.2f  (N %d)' % (np.corrcoef(rise[u], dtp[u])[0, 1], u.sum()))
print('corr(log peak, log dt_pred+1): %.2f' % np.corrcoef(np.log(pk[u]), np.log(dtp[u] + 1))[0, 1])
