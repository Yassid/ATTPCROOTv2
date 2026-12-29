#!/usr/bin/env python3
"""Trigger model in STATE-INDEPENDENT cells (deuteron KE x theta_lab), same likelihood as ../trig/resp/jfit.py (exact raw
threshold, recorded events truncated, in-time beam-sample events untruncated, ln s = ln g_run + mu + sigma N(0,1)); fit runs 32-133.
Then: (a) beam-sample check per cell and per STATE (fired obs vs predicted), (b) per adopted (state x theta_cm) bin the model
eps = N_rec / sum(1/eps_i), runs 37-133, and the fraction of events with eps_i < 0.2 (deep tail = unreliable).
KE >= 4.5 is not modelled (two populations, see ../trig/resp/README). NOT APPLIED."""
import os, sys, numpy as np
os.chdir('../trig/resp'); sys.argv = ['jfit.py', 'raw']; exec(open('jfit.py').read().split("if __name__")[0]); os.chdir('../../binmap')
TB = [(25, 45), (45, 55), (55, 62), (62, 68), (68, 72), (72, 76), (76, 80), (80, 90)]; KB = [(0.8, 1.5), (1.5, 2.5), (2.5, 3.5), (3.5, 4.5)]
E = np.full(len(run), np.nan); cell = np.full(len(run), -1); base = (ex > -1) & (ex < 12); out = open('cellfit.txt', 'w')
def P(x): print(x); out.write(x + '\n')
P('# cell KE x thlab | N rec | N ds-in-time | mu sigma | beam fired obs / pred | eps runs 37-133 (recorded-weighted)')
for ia, (ka, kb) in enumerate(KB):
    for it, (ta, tb) in enumerate(TB):
        m = base & (ke >= ka) & (ke < kb) & (thl >= ta) & (thl < tb); f = fit(m & (run >= 32))
        if f is None: continue
        v = f[0]; idx = np.where(m & good)[0]; E[idx] = eps_ev(v, idx); cell[idx] = ia * 10 + it
        U = np.where(m & dsok & good & (run >= 32))[0]; r37 = np.where(m & rec & (run >= 37) & (run != 39))[0]
        er = len(r37) / (1 / np.clip(E[r37], 1e-3, 1)).sum() if len(r37) else np.nan
        P(f'KE {ka}-{kb} th {ta}-{tb} | {f[2]:6d} | {f[3]:3d} | {v[0]:.2f} {np.exp(v[1]):.2f} | {(w[U]==3).sum():3d} / {E[U].sum():5.1f} | {er:.2f}')
P('\n# beam-sample check by STATE (in-time, s>=100, runs 32-133, modelled cells only): fired obs / pred (n)')
for nm, sel in (('g.s. |Ex|<1', np.abs(ex) < 1), ('Ex 1-3.5', (ex >= 1) & (ex < 3.5)), ('Ex 3.5-7.5', (ex >= 3.5) & (ex < 7.5)), ('Ex 7.5-12', (ex >= 7.5) & (ex < 12))):
    U = np.where(sel & dsok & good & (run >= 32) & np.isfinite(E))[0]; o_, p_ = (w[U] == 3).sum(), E[U].sum()
    P(f'{nm:12} | {o_:3d} / {p_:5.1f} ({len(U)})   Poisson P(obs<=o | pred) = {__import__("scipy.stats").stats.poisson.cdf(o_, p_):.3f}')
P('\n# adopted bins, runs 37-133: N rec | modelled fraction | model eps = N/sum(1/eps) | frac eps_i<0.2 | compare: direct (binmap.txt / pooled.txt)')
R37 = rec & (run >= 37) & (run <= 133) & (run != 39)
for nm, a, b in (('g.s.', -1, 1), ('Ex 1-3.5', 1, 3.5), ('P1 3.5-5.5', 3.5, 5.5), ('P2 5.5-7.5', 5.5, 7.5), ('Ex 7.5-12', 7.5, 12)):
    for t0 in (10, 15, 20, 25, 30):
        m = R37 & (ex >= a) & (ex < b) & (thc >= t0) & (thc < t0 + 5); i = np.where(m)[0]
        if len(i) < 20: continue
        ok = np.isfinite(E[i]); e = np.clip(E[i][ok], .02, 1)
        P(f'{nm:11} {t0}-{t0+5} | {len(i):6d} | {ok.mean():.2f} | {len(e)/(1/e).sum() if ok.any() else np.nan:.2f} | {np.mean(e < .2) if ok.any() else np.nan:.2f}')
