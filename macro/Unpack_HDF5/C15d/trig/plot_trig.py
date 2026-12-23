#!/usr/bin/env python3
"""trigger.png: (a) per-run mesh gain; (b) normalised mesh amplitude of the theta_lab 40-60 / KE 0.5-4 region, high-gain
runs 14-24 vs late runs 116-133, with each block's normalised threshold; (c) same for g.s. deuterons."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
X = np.load('joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = [X[:, i] for i in range(9)]; gr = np.load('gainrun.npy')
ok = np.isfinite(gr) & (w != 2); an = amp / gr
G = np.loadtxt('mesh_gain_runs.txt')
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
ax[0].plot(G[:, 0], G[:, 1], 'o', ms=4, color='#2a62c9'); ax[0].set_xlabel('run'); ax[0].set_ylabel('mesh gain (relative)')
ax[0].set_title('mesh gain per run (g.s. deuterons KE 1.7-3)', loc='left', fontsize=10)
ax2 = ax[0].twinx(); ax2.plot(G[:, 0], 488 / G[:, 1], '-', color='#c0504d', lw=1); ax2.set_ylabel('threshold, normalised ADC', color='#c0504d')
bins = np.arange(0, 2000, 40)
for k, (lab, m) in enumerate([('theta_lab 40-60, KE 0.5-4 MeV', (thl >= 40) & (thl < 60) & (ke >= 0.5) & (ke < 4)), ('g.s. |Ex|<1', (ex > -1) & (ex < 1))]):
    a = ax[k + 1]
    for (lo, hi), col in [((14, 24), '#2a62c9'), ((116, 133), '#c0504d')]:
        mm = ok & m & (run >= lo) & (run <= hi)
        a.hist(an[mm], bins=bins, density=True, histtype='step', lw=1.6, color=col, label=f'runs {lo}-{hi} (N {mm.sum()})')
        a.axvline(488 / np.median(gr[mm]), color=col, ls='--', lw=1)
    a.set_xlabel('mesh amplitude / run gain'); a.set_title(lab, loc='left', fontsize=10); a.legend(fontsize=8, frameon=False)
for a in ax: a.spines[['top']].set_visible(False)
fig.suptitle("15C+d: mesh trigger threshold (dashed) vs normalised amplitude - fixed 488 ADC threshold, gain drifts x2", fontsize=10)
fig.tight_layout(); fig.savefig('trigger.png', dpi=130)
