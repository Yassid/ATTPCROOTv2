#!/usr/bin/env python3
"""Live time per trigger type from the FRIBDAQ scalers (../norm/out/run_XXXX_trig.npz; ch2 = all triggers, ch3 = accepted =
recorded events, verified equal to the event count; ch4 = ic_sca, ch9 = ic_ds) and the recorded trigger words.
  live_all  = ch3 / ch2
  live_ds   = recorded downscaled (word 2|3) / ch9          (what N_eff already contains: N_eff = ic_sca x live_ds x f_cut)
  live_mesh = recorded mesh (word 1|3) / (ch2 - ch9)         ASSUMES ch2 = raw OR of mesh and ds, ch9 = raw ds (to be confirmed)
Test: is the per-run g.s. yield per N_eff (../norm/norm_runs.txt Ngs/Neff) flatter after x live_ds/live_mesh? NOTHING APPLIED."""
import numpy as np, glob
NR = {}
for l in open('../norm/norm_runs.txt'):
    if l[0] == '#': continue
    v = l.split(); NR[int(v[0])] = dict(neff=float(v[9]), ngs=float(v[10]))
rows = []
for f in sorted(glob.glob('../norm/out/run_*_trig.npz')):
    z = np.load(f); r = int(z['run']); S = z['scalers'].astype(float); wd = z['word']
    if S[2] <= 0 or S[9] <= 0: continue
    nm = np.sum((wd == 1) | (wd == 3)); nd = np.sum((wd == 2) | (wd == 3)); n3 = np.sum(wd == 3)
    rows.append((r, S[3] / S[2], len(wd) / S[3], nd / S[9], nm / (S[2] - S[9]), S[4] / S[0] if S[0] else np.nan, S[0], S[1] / S[0] if S[0] else np.nan, S[5] / S[2], n3))
A = np.array(rows); np.savetxt('live_runs.txt', A, fmt='%d %.4f %.4f %.4f %.4f %.4f %.0f %.4f %.3f %d',
          header='run live_all(ch3/ch2) nevt/ch3 live_ds live_mesh ch4/ch0 ch0 ch1/ch0 ch5/ch2 n_word3')
print('run live_all nevt/ch3 live_ds live_mesh  ch1/ch0  ch5/ch2')
for a in A[::6]: print('%3d %.3f %.3f %.3f %.3f %.3f %.2f' % (a[0], a[1], a[2], a[3], a[4], a[7], a[8]))
r = A[:, 0].astype(int); sel = np.array([(x in NR) and 37 <= x <= 133 and NR[x]['ngs'] > 50 and x not in (59, 32) for x in r])
y = np.array([NR[x]['ngs'] / NR[x]['neff'] if x in NR else np.nan for x in r]); k = A[:, 3] / A[:, 4]
for nm, v in (('Ngs/Neff', y), ('Ngs/Neff x live_ds/live_mesh', y * k)):
    u = v[sel]; e = u / np.sqrt(np.array([NR[x]['ngs'] for x in r[sel]]))
    m = np.sum(u / e**2) / np.sum(1 / e**2); c2 = np.sum(((u - m) / e)**2) / (len(u) - 1)
    print(f'{nm:32} runs 37-133 (N={len(u)}): rms {np.std(u)/np.mean(u)*100:.1f} %  chi2/ndf {c2:.1f}  corr with live_mesh {np.corrcoef(u, A[sel,4])[0,1]:+.2f}')
print('mean live_ds %.3f  live_mesh %.3f  live_all %.3f (runs 37-133, beam-weighted by ic_sca approx.)' % tuple(np.average(A[sel][:, i], weights=[NR[x]['neff'] for x in r[sel]]) for i in (3, 4, 1)))
