#!/usr/bin/env python3
"""Mesh amplitude (SIS3300 column 1, frib/evt/evt<N>_1903) for the SELECTED deuteron events of one run (dd_events.txt),
read straight from the raw a2091 HDF5 (h5py; same definition as a2091-15Cpp-analysis/trigger/mesh_extract.py):
amp = max of (trace - median TB 0-300) over TB 1000-2047, tb = its position; also the IC trace (column 0) max in TB 1050-1250
as an alignment check against ATTPCROOT's IC summary.  -> mesh/run_XXXX.npz      usage: mesh_dd.py <run>"""
import h5py, numpy as np, sys, os
run = int(sys.argv[1]); H = os.path.dirname(os.path.abspath(__file__))
ev = sorted({int(l.split()[1]) for l in open(f'{H}/dd_events.txt') if not l.startswith('#') and int(l.split()[0]) == run})
f = h5py.File(f'/media/yassid/Seagate Hub/ATTPC/Data/a2091/run_{run:04d}.h5', 'r'); fe = f['frib/evt']
E, W, A, T, I = [], [], [], [], []
for e in ev:
    try: t = fe[f'evt{e}_1903'][()]; w = int(fe[f'evt{e}_977'][()].ravel()[0])
    except Exception: continue
    x = t[:, 1].astype(np.float32); x -= np.median(x[:300]); s = x[1000:]
    y = t[:, 0].astype(np.float32); y -= np.median(y[:300])
    E.append(e); W.append(w); A.append(s.max()); T.append(1000 + s.argmax()); I.append(y[1050:1250].max())
os.makedirs(f'{H}/mesh', exist_ok=True)
np.savez(f'{H}/mesh/run_{run:04d}.npz', evt=np.array(E), word=np.array(W, np.int8), amp=np.array(A, np.float32),
         tb=np.array(T, np.int16), ic=np.array(I, np.float32))
print(run, len(ev), len(E))
