#!/usr/bin/env python3
"""Closure test of the trigger model: yield per 1e8 beam (N_eff, ../norm/norm_runs.txt) per run block, raw and
trigger-corrected (sum 1/eps). A correct model makes the corrected yield flat across blocks with different mesh gains."""
import numpy as np
X = np.load('joined.npy'); import sys
SUF = sys.argv[1] if len(sys.argv) > 1 else ''
E = np.load(f'eps_events{SUF}.npy'); gr = np.load('gainrun.npy')
run, ke, thl, thc, ex, w = X[:, 0], X[:, 2], X[:, 3], X[:, 4], X[:, 5], X[:, 8]; eps = E[:, 2]
ne = {int(l.split()[0]): float(l.split()[9]) for l in open('../norm/norm_runs.txt') if not l.startswith('#')}
ok = np.isfinite(eps) & (w != 2)
blocks = [(13, 25), (32, 48), (49, 70), (71, 87), (98, 115), (116, 133)]
def tab(lab, m):
    out = []
    for lo, hi in blocks:
        rs = [r for r in np.unique(run[ok & (run >= lo) & (run <= hi)]).astype(int) if r in ne]
        N = sum(ne[r] for r in rs) / 1e8
        mm = m & ok & (run >= lo) & (run <= hi) & np.isin(run, rs)
        out.append((mm.sum() / N, np.sum(1 / eps[mm]) / N, np.median(gr[mm]) if mm.sum() else np.nan))
    raw = np.array([o[0] for o in out]); cor = np.array([o[1] for o in out])
    late = slice(1, None); raw = np.where(np.isfinite(raw), raw, np.nan)   # spread over runs >= 32 (PID gate flat from 37; 32-36 slightly low)
    print(f'{lab:36s} raw ' + ' '.join(f'{x:7.1f}' for x in raw) + '   corr ' + ' '.join(f'{x:7.1f}' for x in cor) +
          f'   rms(>=32) raw {np.nanstd(raw[late])/np.nanmean(raw[late]):.2f} corr {np.nanstd(cor[late])/np.nanmean(cor[late]):.2f}')
print('blocks', blocks, ' mesh gain', [f'{np.median(gr[ok&(run>=lo)&(run<=hi)]):.2f}' for lo, hi in blocks])
tab('EXCESS thlab 40-60 KE 0.5-4', (thl >= 40) & (thl < 60) & (ke >= 0.5) & (ke < 4))
for lo in range(10, 35, 5):
    tab(f'g.s. thcm {lo}-{lo+5}', (ex > -1) & (ex < 1) & (thc >= lo) & (thc < lo + 5))
for lo in range(10, 30, 5):
    tab(f'Ex 3.5-5.5 thcm {lo}-{lo+5}', (ex > 3.5) & (ex < 5.5) & (thc >= lo) & (thc < lo + 5))
    tab(f'Ex 5.5-7.5 thcm {lo}-{lo+5}', (ex > 5.5) & (ex < 7.5) & (thc >= lo) & (thc < lo + 5))
tab('Ex 8-12 all', (ex > 8) & (ex < 12))
