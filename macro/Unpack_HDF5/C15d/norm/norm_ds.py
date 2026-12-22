#!/usr/bin/env python3
"""C15d normalisation, step 4. Per run: N_eff = ic_sca * (downscaled events recorded / ic_ds) * f_cut, with f_cut the
fraction of downscaled-IC events (trigger word bit 2) passing ATTPCROOT's beam cut on its own IC summary
(npulse == 1 and icLo <= icmax <= icHi). Then the flatness of the g.s. yield per N_eff (yields_gs_*.txt) and
L = sum N_eff * n_d * dz, D2 300 torr 293.15 K (2 d per molecule), dz = vz window.  -> norm_runs.txt, norm_summary.txt"""
import numpy as np, os, sys
ICLO, ICHI = 1074., 1201.          # user's saved explorer window (inside the 1045-1225 pre-fit gate)
DZ = 0.60                           # adopted vz window 300-900 mm
ND = 2 * 39996.7 / (1.380649e-23 * 293.15)      # deuterons / m^3
NDDZ = ND * DZ * 1e-31                           # per mb
ych = sys.argv[1] if len(sys.argv) > 1 else 'yields_gs_chi0.2.txt'
Y = {int(l.split()[0]): (int(l.split()[1]), int(l.split()[2])) for l in open(ych) if l[0] != '#'}
rows, R = [], {}
# reco covers events 0..maxevt only (runs 19, 59, 118 stopped early): count the beam over the same range
MX = {int(a): int(b) for a, b in (l.split() for l in open('maxevt_reco.txt'))}
BADSC = {32}   # scaler broken (ic_sca == ic_ds)
hdr = "# run ic_sca ic_ds sca/ds N_ds_rec rec/ic_ds N_mesh f_np1 f_cut N_eff Ngs Ngs/Neff*1e6"
for r in sorted(Y):
    fn = f'out/run_{r:04d}_trig.npz'; ic = f'ic_txt/run_{r:04d}.txt'
    if not (os.path.exists(fn) and os.path.exists(ic)): continue
    d = np.load(fn); S = d['scalers']; w = dict(zip(d['evt'].tolist(), d['word'].tolist()))
    a = np.loadtxt(ic)
    if a.ndim < 2 or S[9] == 0 or r in BADSC: continue
    mx = MX.get(r, 10**9); a = a[a[:, 0] <= mx]
    ds = np.array([(w.get(int(e), 0) & 2) > 0 for e in a[:, 0]])
    nrec = int((((d['word'] & 2) > 0) & (d['evt'] <= mx)).sum()); nmesh = int(((d['word'] & 1) > 0).sum())
    np1 = ds & (a[:, 2] == 1); cut = np1 & (a[:, 1] >= ICLO) & (a[:, 1] <= ICHI)
    fn1 = np1.sum() / max(ds.sum(), 1); fc = cut.sum() / max(ds.sum(), 1)
    Neff = S[4] * nrec / S[9] * fc; R[r] = Neff
    rows.append(f"{r:4d} {S[4]:10d} {S[9]:7d} {S[4]/S[9]:7.1f} {nrec:6d} {nrec/S[9]:6.3f} {nmesh:7d} {fn1:6.3f} {fc:6.4f} {Neff:.4e} {Y[r][0]:6d} {Y[r][0]/max(Neff,1)*1e6:7.2f}")
open('norm_runs.txt', 'w').write('\n'.join([hdr] + rows) + '\n')
have = [r for r in R if Y[r][0] > 100]
y = np.array([Y[r][0] / R[r] for r in have]); e = np.array([np.sqrt(Y[r][0]) / R[r] for r in have])
wt = 1 / e**2; k = (y * wt).sum() / wt.sum(); chi = ((y - k)**2 * wt).sum()
miss = sorted(r for r in Y if r not in R)
Nm = sum(Y[r][0] / k for r in miss); N = sum(R.values()) + Nm; L = N * NDDZ
# same flatness test per raw live IC count (no composition correction), for contrast
y2 = []; 
for r in have:
    d = np.load(f'out/run_{r:04d}_trig.npz'); S = d['scalers']; nrec = int((((d['word'] & 2) > 0) & (d['evt'] <= MX.get(r, 10**9))).sum())
    y2.append(Y[r][0] / (S[4] * nrec / S[9]))
y2 = np.array(y2); e2 = y2 / np.sqrt([Y[r][0] for r in have]); w2 = 1 / e2**2; k2 = (y2 * w2).sum() / w2.sum(); chi2 = ((y2 - k2)**2 * w2).sum()
out = [f"# yields: {ych}; IC cut npulse==1 & {ICLO:.0f}<=icmax<={ICHI:.0f}; vz window {DZ} m; n_d dz = {NDDZ:.4e} mb^-1 per ion",
       f"# runs with yields {len(Y)}, with scalers+IC {len(R)}, estimated from yield {miss}  ({Nm/N*100:.1f}% of beam)",
       f"# Ngs/N_eff flatness   : chi2/ndf {chi:.1f}/{len(y)-1}, rms {y.std()/k*100:.1f}%   (runs with Ngs>100)",
       f"# Ngs/live-IC flatness : chi2/ndf {chi2:.1f}/{len(y)-1}, rms {y2.std()/k2*100:.1f}%   (no composition correction)",
       f"N_eff measured  = {sum(R.values()):.4e}", f"N_eff total     = {N:.4e}",
       f"L_scal          = {L:.2f} mb^-1   (counts per mb of cross section, before efficiency)"]
open('norm_summary.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
