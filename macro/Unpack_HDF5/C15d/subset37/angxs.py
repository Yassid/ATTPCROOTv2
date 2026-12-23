#!/usr/bin/env python3
"""Cross sections from angsub_<tag>.txt (pass 0 = vz 300-900, the window of the luminosity).
sigma = N / (L * eps_gate * dOmega_cm); L = N_eff(runs) * 1.1859e-6 mb^-1 (norm/norm_summary.txt), eps_gate = beam-weighted
deuteron-gate pass (contam/gatepass_perrun.txt). NOT applied: track/fit efficiency (sim 0.93-1.00), trigger efficiency
(not measured for 15C+d). A bin is quoted only if the minimiser converged (status 0, cov 3) and the two passes agree
within a factor 2 (as angfinal's own flag). Syst column = |pass1/0.94 - pass0| (vz window change)."""
import sys, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
tag = sys.argv[1] if len(sys.argv) > 1 else '37_133'
L, EPS = {'37_133': (705.3, 0.914), '49_133': (661.4, 0.914)}[tag]
cols = {'g.s.': (2, 3, 17), '5/2+ (0.74)': (4, 5, 18), 'P1 (4.5+5.0 pair)': (6, 7, 19), 'P2 (5.98+6.68 pair)': (8, 9, 20)}
rows = []
for l in open(f'angsub_{tag}.txt'):
    if l.startswith('#'): continue
    rows.append([float(x) for x in l.replace('|', ' ').split()])
out = open(f'angxs_{tag}.txt', 'w')
out.write(f'# 15C(d,d\') ATTPCROOT, runs {tag.replace("_","-")}, L = {L} mb^-1, eps_gate = {EPS}; theta_cm projectile convention\n'
          '# state  cmLo cmHi  N  dN(stat)  dsdo(mb/sr)  stat  syst(vz)   [only converged, pass-stable bins]\n')
res = {}
for st, (i0, i1, ie) in cols.items():
    res[st] = []
    for r in rows:
        lo, hi, n0, n1, en = r[0], r[1], r[i0], r[i1], r[ie]
        ok = r[14] == 0 and r[15] == 3 and n0 > 0.5 and n1 > 0 and 0.5 <= n1 / 0.94 / n0 <= 2.0
        if not ok: continue
        dom = 2 * math.pi * (math.cos(math.radians(lo)) - math.cos(math.radians(hi)))
        k = 1.0 / (L * EPS * dom)
        res[st].append((lo, hi, n0 * k, en * k, abs(n1 / 0.94 - n0) * k))
        out.write(f'{st:22s} {lo:4.0f} {hi:4.0f} {n0:8.1f} {en:7.1f}  {n0*k:9.4g} {en*k:8.3g} {abs(n1/0.94-n0)*k:8.3g}\n')
out.close(); print(open(f'angxs_{tag}.txt').read())
fig, axs = plt.subplots(1, 4, figsize=(15, 3.8))
for ax, (st, pts) in zip(axs, res.items()):
    for lo, hi, s, e, sy in pts:
        x = 0.5 * (lo + hi)
        ax.errorbar(x, s, xerr=[[x - lo], [hi - x]], yerr=math.hypot(e, sy), fmt='none', ecolor='#9db8e8', elinewidth=3, capsize=0)
        ax.errorbar(x, s, yerr=e, fmt='o', ms=4.5, color='#2a62c9', ecolor='#2a62c9', elinewidth=1.2, capsize=0)
    ax.set_title(st, loc='left', fontsize=11); ax.set_xlim(5, 45); ax.set_xlabel(r'$\theta_\mathrm{cm}$ (deg)')
    ax.set_yscale('log' if st == 'g.s.' else 'linear');
    if st != 'g.s.': ax.set_ylim(bottom=0)
    ax.grid(True, color='#e3e3e3', lw=0.6); ax.spines[['top', 'right']].set_visible(False)
axs[0].set_ylabel(r'd$\sigma$/d$\Omega$ (mb/sr)')
fig.suptitle(f"15C(d,d') ATTPCROOT runs {tag.replace('_','-')} - PRELIMINARY; dark = stat, light = stat+vz syst; no track/trigger eff.", fontsize=10)
fig.tight_layout(); fig.savefig(f'angxs_{tag}.png', dpi=140)
