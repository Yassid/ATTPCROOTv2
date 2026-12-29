#!/usr/bin/env python3
"""Is the 15C+d mesh trigger an exact step on the RAW mesh sample (as found for a1954 12Be)?
For one run: all downscaled events (word 2 and 3) and 3000 mesh-only events (word 1) spread over the run.
Stores per event: evt word rawmax(TB>=1000) argmax baseline50 baseline300 rawmax_all ic_max(1050-1250, baseline-sub)
-> raw/run_XXXX.npy      usage: rawthr.py <run>"""
import h5py, numpy as np, sys, os
run = int(sys.argv[1]); H = os.path.dirname(os.path.abspath(__file__))
tr = np.load(f'{H}/../../norm/out/run_{run:04d}_trig.npz'); ev, wd = tr['evt'], tr['word']
w1 = ev[wd == 1]; w1 = w1[np.unique(np.linspace(0, len(w1) - 1, 3000).astype(int))] if len(w1) else w1
sel = np.r_[ev[(wd == 2) | (wd == 3)], w1]
f = h5py.File(f'/media/yassid/Seagate Hub/ATTPC/Data/a2091/run_{run:04d}.h5', 'r'); fe = f['frib/evt']; O = []
for e in sel:
    try: t = fe[f'evt{int(e)}_1903'][()]; w = int(fe[f'evt{int(e)}_977'][()].ravel()[0])
    except Exception: continue
    x = t[:, 1].astype(np.float32); y = t[:, 0].astype(np.float32); y -= np.median(y[:300])
    O.append((e, w, x[1000:].max(), 1000 + x[1000:].argmax(), np.median(x[:50]), np.median(x[:300]), x.max(), y[1050:1250].max()))
os.makedirs(f'{H}/raw', exist_ok=True); np.save(f'{H}/raw/run_{run:04d}.npy', np.array(O, np.float64)); print(run, len(sel), len(O), flush=True)
