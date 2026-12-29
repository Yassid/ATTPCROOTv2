#!/usr/bin/env python3
"""event lists for hitprof.C: selected deuteron events (../dd_events.txt) + all downscaled events (word 2,3)"""
import numpy as np, os, glob
os.makedirs('lists', exist_ok=True); os.makedirs('prof', exist_ok=True)
D = np.loadtxt('../dd_events.txt', usecols=(0, 1)).astype(int)
for f in sorted(glob.glob('../../norm/out/run_*_trig.npz')):
    r = int(f[-13:-9]); t = np.load(f)
    if not len(t['evt']): continue
    e = np.union1d(D[D[:, 0] == r, 1], t['evt'][(t['word'] == 2) | (t['word'] == 3)])
    if os.path.exists(f'/home/yassid/Data/C15d_reco_mfi/run_{r:04d}_reco.root'): np.savetxt(f'lists/run_{r:04d}.txt', e, fmt='%d')
print(len(glob.glob('lists/*.txt')), 'runs')
