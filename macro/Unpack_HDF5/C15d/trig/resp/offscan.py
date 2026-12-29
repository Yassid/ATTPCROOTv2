#!/usr/bin/env python3
"""FRIB<->GET event alignment: mesh raw max (window 1150-2048) of FRIB event e+o vs pad charge of GET event e
(prof/, listed events), Spearman vs offset o.   usage: offscan.py run [omax]"""
import h5py, numpy as np, sys
from scipy.stats import spearmanr
run = int(sys.argv[1]); OM = int(sys.argv[2]) if len(sys.argv) > 2 else 12
a = np.fromfile(f'prof/run_{run:04d}.bin', np.float32).reshape(-1, 67); ev = a[:, 0].astype(int); q = a[:, 2]
k = q > 0; ev, q = ev[k], q[k]; ev, q = ev[::max(1, len(ev) // 1500)], q[::max(1, len(ev) // 1500)]
fe = h5py.File(f'/media/yassid/Seagate Hub/ATTPC/Data/a2091/run_{run:04d}.h5', 'r')['frib/evt']; mx = {}
for e in sorted({int(x) + o for x in ev for o in range(-OM, OM + 1)}):
    try: mx[e] = float(fe[f'evt{e}_1903'][()][1150:2048, 1].max())
    except Exception: pass
res = []
for o in range(-OM, OM + 1):
    pr = [(qq, mx[e + o]) for e, qq in zip(ev, q) if e + o in mx]
    if len(pr) > 50: x = np.array(pr); res.append((o, spearmanr(x[:, 0], x[:, 1])[0], len(x)))
b = max(res, key=lambda t: t[1]); print(run, 'best offset', b[0], 'rho %.2f' % b[1], '| rho at 0: %.2f' % dict((t[0], t[1]) for t in res).get(0, np.nan), '| all', ' '.join(f'{o}:{r:.2f}' for o, r, n in res), flush=True)
