#!/usr/bin/env python3
"""Hardware pile-up inhibit test: IC trace extra pulses for MESH-recorded (word 1) selected deuterons, g.s. KE 1-4 thlab>=72,
up to 150 per run, runs 37-133 every 4th run (Seagate, read-only). Compare with icpile_dd.txt (random / selected downscaled).
-> icpile_mesh/run_XXXX.npy rows: run evt trigpulse before after      usage: icpile_mesh.py <run>"""
import h5py, numpy as np, sys, os
r = int(sys.argv[1]); H = os.path.dirname(os.path.abspath(__file__)); X = np.load(f'{H}/../trig/joined.npy')
m = (X[:, 0] == r) & (X[:, 8] == 1) & (np.abs(X[:, 5]) < 1) & (X[:, 2] >= 1) & (X[:, 2] < 4) & (X[:, 3] >= 72)
ev = X[m, 1].astype(int); ev = np.random.default_rng(r).choice(ev, min(150, len(ev)), replace=False) if len(ev) else ev
f = h5py.File(f'/media/yassid/Seagate Hub/ATTPC/Data/a2091/run_{r:04d}.h5', 'r'); fe = f['frib/evt']; rows = []
for e in sorted(ev):
    try: y = fe[f'evt{e}_1903'][()][:, 0].astype(float)
    except Exception: continue
    q = y - np.median(y[:100]); rows.append((r, e, q[1100:1200].max(), (q[:1100] > 300).any(), (q[1200:] > 300).any()))
os.makedirs(f'{H}/icpile_mesh', exist_ok=True); np.save(f'{H}/icpile_mesh/run_{r:04d}.npy', np.array(rows, float)); print(r, len(rows), flush=True)
