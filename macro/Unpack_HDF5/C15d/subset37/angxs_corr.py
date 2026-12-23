#!/usr/bin/env python3
"""g.s. and 5/2+ cross sections, runs 37-133, with ALL measured efficiencies:
  angxs_37_133.txt (fit yields / (L x eps_gate)) / eps_track(sim, ../simfit/eff, eff_true) / eps_trigger(direct, ../trig).
eps_trigger is measured only at theta_cm 10-25 (downscaled sample: 38/55/19 events); at 25-35 it is NOT measured
(3 downscaled g.s. events at 25-30, none triggered) -> quoted uncorrected and flagged.
Errors: stat (fit) (+) vz-window syst (+) trigger (binomial, symmetrised) (+) track (|eff_reco - eff_true|)."""
import math
TRK = {}   # Ex -> {thlo: (eff_true, eff_reco)}
import glob
for fn in glob.glob('../simfit/eff/ex*.txt'):
    for l in open(fn):
        if l.startswith('#'): continue
        f = l.split(); TRK.setdefault(float(f[0]), {})[float(f[1].split('-')[0])] = (float(f[5]), float(f[3]))
def trk(ex, lo):
    a, b = TRK[0.0][lo], TRK[2.0][lo]; x = ex / 2.0
    return tuple(a[i] + x * (b[i] - a[i]) for i in range(2))
TRG = {10: (0.74, 0.66, 0.80), 15: (0.95, 0.91, 0.97), 20: (0.95, 0.87, 0.98)}
rows = [l.split() for l in open('angxs_37_133.txt') if not l.startswith('#')]
out = open('angxs_corr_37_133.txt', 'w')
out.write("# 15C(d,d') ATTPCROOT runs 37-133, g.s. and 5/2+ (0.74), dsigma/dOmega (mb/sr, theta_cm projectile convention)\n"
          "# corrected for: gate (0.914), track/fit/selection (simulation), mesh trigger (direct, 10-25 deg only)\n"
          "# state thlo thhi  dsdo  err_tot | stat vz trig trk | eps_trk eps_trig  flag\n")
for r in rows:
    if r[0] == 'g.s.': st, ex, i = 'g.s.', 0.0, 1
    elif r[0] == '5/2+': st, ex, i = '5/2+', 0.74, 2
    else: continue
    lo, hi, s, e, sy = float(r[i]), float(r[i + 1]), float(r[i + 4]), float(r[i + 5]), float(r[i + 6])
    et, er = trk(ex, lo); flag = ''
    if int(lo) in TRG: p, a, b = TRG[int(lo)]; etr = 0.5 * (b - a) / p
    else: p, etr, flag = 1.0, 0.0, 'TRIGGER NOT MEASURED'
    c = s / et / p
    parts = (e / s, sy / s, etr, abs(er - et) / et)
    tot = c * math.sqrt(sum(x * x for x in parts))
    out.write(f'{st:5s} {lo:4.0f} {hi:4.0f} {c:9.4g} {tot:8.3g} | ' + ' '.join(f'{x*100:4.1f}%' for x in parts) + f' | {et:.3f} {p:.2f}  {flag}\n')
out.close(); print(open('angxs_corr_37_133.txt').read())
