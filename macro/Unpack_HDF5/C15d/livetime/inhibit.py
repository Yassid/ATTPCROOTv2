#!/usr/bin/env python3
"""Run-matched comparison of extra IC pulses: mesh-recorded selected g.s. deuterons (icpile_mesh/) vs random downscaled events
(icpile/, same runs). If mesh triggers are lost when another ion is near, events WITH an extra pulse are under-represented.
Surviving fraction of 'with' events s = odds_mesh/odds_random; implied pile-up efficiency eps_pu = (1-f) + f*s, f = random
fraction with a pulse. Per category: before, after, either. Bootstrap over runs. NOTHING APPLIED."""
import numpy as np, glob
M = {int(f[-8:-4]): np.load(f) for f in glob.glob('icpile_mesh/*.npy')}; R = {int(f[-8:-4]): np.load(f) for f in glob.glob('icpile/*.npy')}
runs = sorted(r for r in M if r in R and M[r].size and R[r].size)
def stats(rs):
    m = np.vstack([M[r] for r in rs]); q = np.vstack([R[r][R[r][:, 2] == 0] for r in rs])
    out = {}
    for nm, im, iq in (('before', m[:, 3], q[:, 4]), ('after', m[:, 4], q[:, 5]), ('either', np.maximum(m[:, 3], m[:, 4]), np.maximum(q[:, 4], q[:, 5]))):
        fm, f = im.mean(), iq.mean(); s = (fm / (1 - fm)) / (f / (1 - f)); out[nm] = (fm, f, s, (1 - f) + f * s)
    return out, len(m), len(q)
o, nm_, nq = stats(runs); print(f'# {len(runs)} runs, mesh n {nm_}, random ds n {nq}')
rng = np.random.default_rng(1); B = [stats(list(rng.choice(runs, len(runs))))[0] for _ in range(300)]
for k in ('before', 'after', 'either'):
    e = np.std([b[k][3] for b in B]); print(f'{k:7} mesh {o[k][0]:.3f}  random {o[k][1]:.3f}  surviving s {o[k][2]:.2f}  eps_pu {o[k][3]:.3f} +- {e:.3f}')
