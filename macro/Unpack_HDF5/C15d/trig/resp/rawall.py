#!/usr/bin/env python3
"""Exact-threshold quantities for one run, RAW mesh samples (no baseline subtraction; the trigger is a step at raw ~2718):
events = selected deuterons (../dd_events.txt) + all downscaled events (word 2,3).
per event: evt word rawmax[1150,2048) argmax firstcross(>=2718, -1) rawmax_all base50 ic_intime(max 1050-1250 - median 0-300)
-> rawall/run_XXXX.npy      usage: rawall.py <run>"""
import h5py, numpy as np, sys, os
run = int(sys.argv[1]); H = os.path.dirname(os.path.abspath(__file__))
tr = np.load(f'{H}/../../norm/out/run_{run:04d}_trig.npz')
dd = {int(l.split()[1]) for l in open(f'{H}/../dd_events.txt') if l[0] != '#' and int(l.split()[0]) == run}
sel = sorted(dd | set(tr['evt'][(tr['word'] == 2) | (tr['word'] == 3)].tolist()))
f = h5py.File(f'/media/yassid/Seagate Hub/ATTPC/Data/a2091/run_{run:04d}.h5', 'r'); fe = f['frib/evt']; O = []
for e in sel:
    try: t = fe[f'evt{e}_1903'][()]; w = int(fe[f'evt{e}_977'][()].ravel()[0])
    except Exception: continue
    x = t[:, 1].astype(np.float32); y = t[:, 0].astype(np.float32); s = x[1150:2048]; c = np.nonzero(x >= 2718)[0]
    O.append((e, w, s.max(), 1150 + s.argmax(), c[0] if len(c) else -1, x.max(), np.median(x[:50]), y[1050:1250].max() - np.median(y[:300])))
os.makedirs(f'{H}/rawall', exist_ok=True); np.save(f'{H}/rawall/run_{run:04d}.npy', np.array(O, np.float64)); print(run, len(sel), len(O), flush=True)
