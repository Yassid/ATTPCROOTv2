#!/usr/bin/env python3
"""Mesh-trigger efficiency of 15C(d,d') per event, EMPIRICAL (no amplitude model).
The highest-gain runs (mesh gain >= GREF: normalised threshold 488/g <= ~350) record the normalised amplitude
amp/g_run of each (KE, theta_lab) cell down to far below the later thresholds. For an event of run r in that cell,
eps_i = mean over the reference events j of the cell of t(a_j; T/g_r, W/g_r)   [fraction that would have triggered in run r]
divided by the same quantity at the reference runs' own thresholds (so eps is RELATIVE to the reference runs, which are
assumed complete: their own loss is estimated separately from the Gaussian model, trig_model.py).
-> eps_events_ref.npy (run, event, eps, nref), trig_ref_cells.txt"""
import numpy as np, sys
from scipy.special import erf
T, W = 488.0, 10.5
GREF = float(sys.argv[1]) if len(sys.argv) > 1 else 1.40
X = np.load('joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = [X[:, i] for i in range(9)]
gr = np.load('gainrun.npy'); ok = np.isfinite(gr) & (w != 2); an = amp / gr
GMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 9.0
ref = ok & (gr >= GREF) & (gr < GMAX)
KE = np.array([0.5, 0.85, 1.15, 1.5, 2.0, 3.0, 5.0, 8.0, 18.0]); TH = np.arange(0, 95, 5.0)
ik = np.digitize(ke, KE) - 1; it = np.digitize(thl, TH) - 1
t = lambda a, thr, wd: 0.5 * (1 + erf((a - thr) / (np.sqrt(2) * wd)))
eps = np.full(len(X), np.nan); nref = np.zeros(len(X), int); rows = []
for a in range(len(KE) - 1):
    for b in range(len(TH) - 1):
        cm = ok & (ik == a) & (it == b); rm = ref & (ik == a) & (it == b)
        if cm.sum() == 0: continue
        if rm.sum() < 15: nref[cm] = rm.sum(); continue
        A = an[rm]; gref = gr[rm]
        base = np.mean(t(A, T / gref, W / gref))          # reference events at their own thresholds (~1)
        for g in np.unique(gr[cm]):
            sel = cm & (gr == g)
            eps[sel] = np.mean(t(A, T / g, W / g)) / base
        nref[cm] = rm.sum()
        e = eps[cm]; rows.append((KE[a], KE[a + 1], TH[b], TH[b + 1], cm.sum(), rm.sum(), np.nanmin(e), np.nanmax(e)))
np.savetxt('trig_ref_cells.txt', np.array(rows), fmt='%.2f %.2f %.0f %.0f %d %d %.3f %.3f',
           header=f'KElo KEhi thlo thhi N Nref eps_min eps_max (over runs); reference = runs with mesh gain >= {GREF}')
SUF = sys.argv[3] if len(sys.argv) > 3 else ''
np.save(f'eps_events_ref{SUF}.npy', np.c_[run, ev, eps, nref])
print(f'GREF {GREF}: reference events {ref.sum()} in runs {sorted(set(run[ref].astype(int)))}; events with eps {np.isfinite(eps).sum()} of {ok.sum()}')
