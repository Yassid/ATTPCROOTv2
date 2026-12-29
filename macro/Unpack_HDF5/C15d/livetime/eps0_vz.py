#!/usr/bin/env python3
"""Where does the common direct-count scale eps0 ~ 0.6 (g.s. KE 1-4, thlab >= 72, trigger ~1 by the model) come from?
Direct count eps0 = N_rec(mesh) / sum D_run N_ds in bands of vz, run group and KE, and the vz distributions of mesh vs
beam-sample g.s. events (KS). Runs 37-133. NOTHING APPLIED."""
import numpy as np
from scipy.stats import chi2, ks_2samp
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T
D = {int(l.split()[0]): float(l.split()[3]) for l in open('../norm/norm_runs.txt') if l[0] != '#'}; Dv = np.array([D.get(int(r), np.nan) for r in run])
R = (run >= 37) & (run <= 133) & (run != 39) & np.isfinite(Dv) & (np.abs(ex) < 1) & (ke >= 1) & (ke < 4) & (thl >= 72)
rec = R & ((w == 1) | (w == 3)); ds = R & ((w == 2) | (w == 3))
def d(m):
    nr = (rec & m).sum(); nd = (ds & m).sum(); Dm = Dv[ds & m].mean() if nd else np.nan
    lo = chi2.ppf(.16, 2 * nd) / 2; hi = chi2.ppf(.84, 2 * nd + 2) / 2
    return f'{nr:6d} {nd:3d}  eps0 {nr/(nd*Dm):.3f} [{nr/(hi*Dm):.3f}, {nr/(lo*Dm) if lo else np.inf:.3f}]'
print('all          ', d(np.ones(len(run), bool)))
for a, b in ((300, 500), (500, 700), (700, 900)): print(f'vz {a}-{b}   ', d((vz >= a) & (vz < b)))
for a, b in ((37, 60), (61, 87), (98, 115), (116, 133)): print(f'runs {a}-{b} ', d((run >= a) & (run <= b)))
for a, b in ((1, 2), (2, 4)): print(f'KE {a}-{b}      ', d((ke >= a) & (ke < b)))
print('vz KS mesh vs beam sample: p = %.3f ; medians %.0f %.0f' % (ks_2samp(vz[rec], vz[ds]).pvalue, np.median(vz[rec]), np.median(vz[ds])))
print('vz distribution outside 300-900 not in joined.npy (adopted cut) -> check the fraction of ds g.s. per vz 100-mm band:')
print(np.histogram(vz[ds], bins=range(300, 901, 100))[0], ' mesh (scaled):', (np.histogram(vz[rec], bins=range(300, 901, 100))[0] * ds.sum() / rec.sum()).round(1))

# rate dependence (out-of-time reactions inside downscaled events would scale with the beam rate)
rp = {}
for x in np.unique(run[R]).astype(int):
    try: S = np.load(f'../norm/out/run_{x:04d}_trig.npz')['scalers'].astype(float); rp[x] = S[4] / S[0]
    except Exception: pass
rv = np.array([rp.get(int(x), np.nan) for x in run]); q = np.nanpercentile([rp[x] for x in rp], [33.3, 66.7])
print('\nrate proxy (ic_sca/ch0) tertiles', q.round(3))
for nm, m in (('low rate ', rv < q[0]), ('mid rate ', (rv >= q[0]) & (rv < q[1])), ('high rate', rv >= q[1])):
    print(nm, d(m), ' median proxy %.3f' % np.nanmedian(rv[ds & m]))
