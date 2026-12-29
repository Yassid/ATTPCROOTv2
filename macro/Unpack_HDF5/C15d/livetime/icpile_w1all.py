#!/usr/bin/env python3
"""No-analysis-cut version: IC trace extra pulses for 150 RANDOM word-1 (mesh-only) events per run, any content.
Compare with random downscaled events (icpile/, selected==0, also no cut).  -> icpile_w1all/run_XXXX.npy  usage: <run>"""
import h5py, numpy as np, sys, os
r = int(sys.argv[1]); H = os.path.dirname(os.path.abspath(__file__)); z = np.load(f'{H}/../norm/out/run_{r:04d}_trig.npz')
ev = z['evt'][z['word'] == 1]; ev = np.random.default_rng(r + 7).choice(ev, min(150, len(ev)), replace=False)
f = h5py.File(f'/media/yassid/Seagate Hub/ATTPC/Data/a2091/run_{r:04d}.h5', 'r'); fe = f['frib/evt']; rows = []
for e in sorted(ev):
    try: y = fe[f'evt{e}_1903'][()][:, 0].astype(float)
    except Exception: continue
    q = y - np.median(y[:100]); rows.append((r, e, q[1100:1200].max(), (q[:1100] > 300).any(), (q[1200:] > 300).any()))
os.makedirs(f'{H}/icpile_w1all', exist_ok=True); np.save(f'{H}/icpile_w1all/run_{r:04d}.npy', np.array(rows, float)); print(r, len(rows), flush=True)
