#!/usr/bin/env python3
"""Summary: extra IC pulses, random word-1 (mesh, no cut) vs random downscaled (no cut) vs mesh-selected g.s., same runs."""
import numpy as np, glob
L = lambda d: {int(f[-8:-4]): np.load(f) for f in glob.glob(d + '/*.npy') if np.load(f).ndim == 2 and np.load(f).size}
W, R, M = L('icpile_w1all'), L('icpile'), L('icpile_mesh')
runs = sorted(r for r in W if r in R and r in M)
w = np.vstack([W[r] for r in runs]); q = np.vstack([R[r][R[r][:, 2] == 0] for r in runs]); m = np.vstack([M[r] for r in runs])
print(f'# {len(runs)} runs')
for nm, a, tpc, b, c in (('random word-1 (no cut)', w, 2, 3, 4), ('random ds (no cut)', q, 3, 4, 5), ('mesh selected g.s.', m, 2, 3, 4)):
    k = a[:, tpc] > 800
    print(f'{nm:24} n {len(a):5d} | before {a[:,b].mean():.3f} after {a[:,c].mean():.3f} | IC trig pulse>800 {k.mean():.3f} | with pulse: before {a[k,b].mean():.3f} after {a[k,c].mean():.3f}')
