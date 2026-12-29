#!/usr/bin/env python3
"""RAW mesh traces (SIS3300 col 1, samples 0-2047, int16) for the kernel training set of one run:
all downscaled events with a selected deuteron (../ds_events.txt) + up to 400 selected deuteron events (../dd_events.txt)
spread over the run.  -> tr/run_XXXX.npz (evt word raw[n,2048])      usage: traces.py <run>"""
import h5py, numpy as np, sys, os
run = int(sys.argv[1]); H = os.path.dirname(os.path.abspath(__file__))
dd = sorted({int(l.split()[1]) for l in open(f'{H}/../dd_events.txt') if l[0] != '#' and int(l.split()[0]) == run})
ds = sorted({int(l.split()[1]) for l in open(f'{H}/../ds_events.txt') if l[0] != '#' and int(l.split()[0]) == run})
dd = [dd[i] for i in np.unique(np.linspace(0, len(dd) - 1, 400).astype(int))] if len(dd) else []
f = h5py.File(f'/media/yassid/Seagate Hub/ATTPC/Data/a2091/run_{run:04d}.h5', 'r'); fe = f['frib/evt']; E, W, T = [], [], []
for e in sorted(set(dd) | set(ds)):
    try: t = fe[f'evt{e}_1903'][()]; w = int(fe[f'evt{e}_977'][()].ravel()[0])
    except Exception: continue
    E.append(e); W.append(w); T.append(t[:2048, 1].astype(np.int16))
os.makedirs(f'{H}/tr', exist_ok=True); np.savez(f'{H}/tr/run_{run:04d}.npz', evt=np.array(E), word=np.array(W, np.int8), raw=np.array(T)); print(run, len(E), flush=True)
