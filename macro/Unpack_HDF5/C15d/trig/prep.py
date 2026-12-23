#!/usr/bin/env python3
"""Join dd_events.txt (adopted selection) with the mesh amplitude + trigger word (mesh/run_XXXX.npz); runs 26-30 dropped
(FRIBDAQ/GET event numbers misaligned). Per-run mesh gain g_run = median amp of triggered g.s. deuterons KE 1.7-3.0 /
global median (runs with < 30 such events: no gain -> excluded). -> joined.npy, gainrun.npy, mesh_gain_runs.txt"""
import numpy as np, glob
M = {}
for fn in glob.glob('mesh/run_*.npz'):
    d = np.load(fn); r = int(fn[-8:-4])
    for e, a, w in zip(d['evt'], d['amp'], d['word']): M[(r, int(e))] = (a, w)
rows = []
for l in open('dd_events.txt'):
    if l.startswith('#'): continue
    f = l.split(); r, e = int(f[0]), int(f[1])
    if 26 <= r <= 30 or (r, e) not in M: continue
    a, w = M[(r, e)]; rows.append((r, e, float(f[2]), float(f[3]), float(f[4]), float(f[5]), float(f[6]), a, w))
X = np.array(rows); np.save('joined.npy', X)
run, ke, ex, amp, w = X[:, 0], X[:, 2], X[:, 5], X[:, 7], X[:, 8]
ref = (ex > -1) & (ex < 1) & (w != 2) & (ke >= 1.7) & (ke < 3.0); G0 = np.median(amp[ref]); g = {}
for r in np.unique(run):
    m = ref & (run == r)
    if m.sum() >= 30: g[int(r)] = np.median(amp[m]) / G0
np.save('gainrun.npy', np.array([g.get(int(r), np.nan) for r in run]))
with open('mesh_gain_runs.txt', 'w') as o:
    o.write(f'# run mesh_gain (median g.s. KE 1.7-3 amplitude / {G0:.1f})\n')
    for r in sorted(g): o.write(f'{r} {g[r]:.4f}\n')
print(f'joined {len(X)} events, {len(g)} runs with a mesh gain, range {min(g.values()):.2f}-{max(g.values()):.2f}')
