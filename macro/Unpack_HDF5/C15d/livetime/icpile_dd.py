#!/usr/bin/env python3
"""15C+d version of icpile_pp.py for one run (raw on the Seagate, read-only, small datasets only): IC trace (SIS3300 col 0) of
downscaled events with a SELECTED deuteron (adopted selection, ../trig/joined.npy) and of 150 random downscaled events.
-> icpile/run_XXXX.npy rows: run evt selected trigpulse extra_before extra_after n_before n_after ex ke   usage: icpile_dd.py <run>"""
import h5py, numpy as np, sys, os
r = int(sys.argv[1]); H = os.path.dirname(os.path.abspath(__file__))
X = np.load(f'{H}/../trig/joined.npy'); m = (X[:, 0] == r) & ((X[:, 8] == 2) | (X[:, 8] == 3))
S = {int(e): (ex, ke) for e, ex, ke in zip(X[m, 1], X[m, 5], X[m, 2])}
z = np.load(f'{H}/../norm/out/run_{r:04d}_trig.npz'); ds = z['evt'][(z['word'] == 2) | (z['word'] == 3)]
rand = set(np.random.default_rng(r).choice(ds, min(150, len(ds)), replace=False).tolist()) if len(ds) else set()
f = h5py.File(f'/media/yassid/Seagate Hub/ATTPC/Data/a2091/run_{r:04d}.h5', 'r'); fe = f['frib/evt']; rows = []
for e in sorted(rand | set(S)):
    try: y = fe[f'evt{e}_1903'][()][:, 0].astype(float)
    except Exception: continue
    b = np.median(y[:100]); q = y - b; pre = q[:1100] > 300; post = q[1200:] > 300
    ex, ke = S.get(e, (np.nan, np.nan))
    rows.append((r, e, int(e in S), q[1100:1200].max(), pre.any(), post.any(), (np.diff(pre.astype(int)) == 1).sum() + pre[0],
                 (np.diff(post.astype(int)) == 1).sum() + post[0], ex, ke))
os.makedirs(f'{H}/icpile', exist_ok=True); np.save(f'{H}/icpile/run_{r:04d}.npy', np.array(rows, float)); print(r, len(rows), flush=True)
