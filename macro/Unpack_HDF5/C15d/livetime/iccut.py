#!/usr/bin/env python3
"""IC-cut pass fraction for g.s.-kinematics deuteron tracks, mesh-triggered vs downscaled events (pattern level, before the
IC cut; ../recoloss/pts.bin from dumpstages.C: run ev tid sqrtdedx brho polar ic npulse vtxz vr ncl). Runs 37-133.
g.s. kinematics: KE from Brho as a deuteron, folded polar 72-88 deg, |Ex|<1.5, vtxz 300-900, inside the deuteron gate.
NOTHING APPLIED."""
import numpy as np, json
from matplotlib.path import Path
P = np.fromfile('../recoloss/pts.bin', np.float32).reshape(-1, 11); run, ev, tid, sq, br, pol, ic, npl, vz, vr, ncl = P.T
G = Path(np.array(json.load(open('../pid/deuteron_C15d.json'))['vertices'])); ing = G.contains_points(np.c_[sq, br])
md, u = 1875.613, 931.494; mC = 15 * u + 9.8732 - 6 * .511; Eb = 191.25 + mC; pb = np.sqrt(Eb**2 - mC**2)
th = np.where(pol > 90, 180 - pol, pol).astype(float); p = br * 299.792458; T = np.sqrt(p**2 + md**2) - md
M2 = (Eb + md - T - md)**2 - (pb**2 + p**2 - 2 * pb * p * np.cos(np.radians(th))); exx = np.sqrt(np.clip(M2, 0, None)) - mC
sel = (run >= 37) & (run <= 133) & (run != 39) & ing & (th >= 72) & (th < 88) & (np.abs(exx) < 1.5) & (vz > 300) & (vz < 900) & (br > 0) & (T > 1) & (T < 4)
W = np.zeros(len(run), np.int8)
for r in np.unique(run[sel]).astype(int):
    try: z = np.load(f'../norm/out/run_{r:04d}_trig.npz')
    except Exception: continue
    k = run == r; j = np.clip(np.searchsorted(z['evt'], ev[k].astype(np.int64)), 0, len(z['evt']) - 1); hit = z['evt'][j] == ev[k]
    ww = np.where(hit, z['word'][j], 0); W[k] = ww
icok = (ic >= 1074) & (ic <= 1201); one = npl == 1
print('# g.s.-kinematics pattern tracks (KE 1-4, polar 72-88): word | N | pass IC amp | pass npulse==1 | pass both')
for nm, m in (('mesh only (1)', W == 1), ('mesh+ds (3)', W == 3), ('ds only (2)', W == 2), ('ds any (2|3)', (W == 2) | (W == 3))):
    k = sel & m
    if k.sum(): print(f'{nm:14} | {k.sum():6d} | {icok[k].mean():.3f} | {one[k].mean():.3f} | {(icok & one)[k].mean():.3f}')
k = sel & (W == 1); print('\nmesh events failing the IC cut: ic percentiles', np.percentile(ic[k & ~icok], [5, 25, 50, 75, 95]).round(0), ' npulse counts', np.bincount(npl[k].astype(int).clip(0, 5)))
k2 = sel & ((W == 2) | (W == 3)); print('ds   events failing: ic percentiles', np.percentile(ic[k2 & ~icok], [5, 25, 50, 75, 95]).round(0) if (k2 & ~icok).sum() else '-', ' npulse counts', np.bincount(npl[k2].astype(int).clip(0, 5)))
