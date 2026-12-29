#!/usr/bin/env python3
"""(p,p') runs (NVMe raw ~/Data/a2091): IC trace (SIS3300 col 0) of downscaled events. Extra ion pulses (> 300 ADC above the
median-100 baseline, separated from the trigger pulse at ~1137) before [0,1100) and after (1200,2048].
Groups: downscaled events with a SELECTED reaction proton (../../../../../../../a2091-15Cpp-analysis/trigger/kin.txt, production
selection) vs random downscaled events passing the analysis IC amplitude window (900-1250 at the trigger). Prediction of the
pile-up hypothesis: selected events carry MORE extra pulses than random ones. NOTHING APPLIED."""
import h5py, numpy as np, sys
K = np.loadtxt('/home/yassid/a2091-15Cpp-analysis/trigger/kin.txt'); kr, ke_, kw = K[:, 0].astype(int), K[:, 1].astype(int), K[:, 2].astype(int)
sel = {}
for r, e, w_ in zip(kr, ke_, kw):
    if w_ in (2, 3): sel.setdefault(r, set()).add(e)
def pulses(y):
    b = np.median(y[:100]); z = y - b; tp = z[1100:1200].max()
    pre = z[:1100] > 300; post = z[1200:] > 300
    return tp, pre.any(), post.any(), (np.diff(pre.astype(int)) == 1).sum() + pre[0], (np.diff(post.astype(int)) == 1).sum() + post[0]
rows = []
for r in sorted(sel):
    try: f = h5py.File(f'/home/yassid/Data/a2091/run_{r:04d}.h5', 'r')
    except Exception: continue
    fe = f['frib/evt']; evs = [int(k[3:-4]) for k in fe.keys() if k.endswith('_977')]; rng = np.random.default_rng(r)
    ds = [e for e in evs if int(fe[f'evt{e}_977'][()].ravel()[0]) in (2, 3)]
    rand = set(rng.choice(ds, min(400, len(ds)), replace=False).tolist())
    for e in sorted(set(ds) & (rand | sel[r])):
        try: y = fe[f'evt{e}_1903'][()][:, 0].astype(float)
        except Exception: continue
        tp, a, b, na, nb = pulses(y); rows.append((r, e, int(e in sel[r]), tp, a, b, na, nb))
    print(r, len(ds), flush=True)
A = np.array(rows, float); np.save('icpile_pp.npy', A)
icok = (A[:, 3] > 900) & (A[:, 3] < 1250)
for nm, m in (('random ds, IC ok', (A[:, 2] == 0) & icok), ('selected ds (all)', A[:, 2] == 1), ('selected ds, IC ok', (A[:, 2] == 1) & icok)):
    print(f'{nm:20} n {m.sum():5d} | extra pulse before {A[m,4].mean():.3f} after {A[m,5].mean():.3f} either {np.mean(A[m,4].astype(bool)|A[m,5].astype(bool)):.3f}')
