#!/usr/bin/env python3
"""g.s. (|Ex|<1) trigger model in deuteron-KE bands (exact threshold), same likelihood as jfit.py; NOT APPLIED.
Downscaled check per band, and recorded per-beam yield runs 98-133 / 37-87 raw and after the trigger correction."""
import sys; sys.argv = ['jfit.py', 'raw']; exec(open('jfit.py').read().split("if __name__")[0])
G2 = [(37, 87), (98, 133)]; BG = [sum(N.get(r, 0) for r in set(run[good & (run >= lo) & (run <= hi)].astype(int))) for lo, hi in G2]
print('KE band | N rec N ds | mu sigma | ds fired obs/pred (n, all runs>=32) | eps 37-87 98-133 | yield late/early raw -> trigger-corrected')
for a, b in ((1, 1.5), (1.5, 2), (2, 2.5), (2.5, 3), (3, 4), (4, 5), (5, 7), (7, 10), (10, 18)):
    m = good & (np.abs(ex) < 1) & (ke >= a) & (ke < b); f = fit(m & (run >= 32))
    if f is None: print(a, b, 'too few'); continue
    v = f[0]; U = np.where(m & dsok & (run >= 32))[0]; obs = int((w[U] == 3).sum()); pred = eps_ev(v, U).sum()
    Y = []; E = []
    for g_, (lo, hi) in enumerate(G2):
        i = np.where(m & rec & (run >= lo) & (run <= hi))[0]; e = eps_ev(v, i).clip(1e-3); Y.append((len(i) / BG[g_], (1 / e).sum() / BG[g_])); E.append(len(i) / (1 / e).sum())
    print(f'KE {a:4}-{b:<4} | {f[2]:6d} {f[3]:3d} | {v[0]:.3f} {np.exp(v[1]):.3f} | {obs:2d} / {pred:5.1f} ({len(U):2d}) | {E[0]:.2f} {E[1]:.2f} | {Y[1][0]/Y[0][0]:.3f} -> {Y[1][1]/Y[0][1]:.3f}')
