#!/usr/bin/env python3
"""Mesh-trigger efficiency of 15C(d,d') per EVENT, data-driven.
amp_n = mesh amplitude / g_run   (g_run = per-run mesh gain: median amp of g.s. deuterons KE 1.7-3 / global median;
                                   tracks the dE/dx gain-match factor, corr 0.99, 1.66 -> 0.83 over the experiment)
In a cell of (KE, theta_lab) amp_n ~ Gaussian(mu, REL*mu). The trigger: t(a) = 0.5(1+erf((a-T)/(sqrt2 W))), T=488, W=10.5 ADC
(fitted on the downscaled sample), i.e. threshold T/g_run in normalised units -- DIFFERENT per run, which is what lets
the fit see below the late-run threshold. mu per cell from the truncated likelihood over all aligned runs; REL fitted
globally on well-populated cells. eps_i = Phi((mu - T/g_i)/hypot(REL mu, W/g_i)).  -> eps_events.npy (run,event,eps,flag)"""
import numpy as np, sys
LOG = len(sys.argv) > 1 and sys.argv[1] == 'log'   # log-normal amplitude shape instead of Gaussian
from scipy.stats import norm
from scipy.optimize import minimize, minimize_scalar
T, W = 488.0, 10.5
X = np.load('joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = [X[:, i] for i in range(9)]
gr = np.load('gainrun.npy')
ok = np.isfinite(gr) & (w != 2)                       # triggered events of aligned runs with a measured gain
an = amp / gr; thr = T / gr; wid = W / gr
if LOG:   # work in log(amp_n): the turn-on width becomes W/T (relative), the Gaussian width REL is absolute in log
    pos = an > 0; an = np.where(pos, np.log(np.maximum(an, 1e-3)), -10); thr = np.log(thr); wid = np.full_like(thr, W / T)
KE = np.array([0.5, 0.7, 0.85, 1.0, 1.15, 1.3, 1.5, 1.7, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 13.0, 18.0])
TH = np.arange(0, 92.5, 2.5)
ik = np.digitize(ke, KE) - 1; it = np.digitize(thl, TH) - 1
def nll(mu, rel, x, th_, wd):
    sg = rel * (1.0 if LOG else mu)
    e = norm.cdf((mu - th_) / np.hypot(sg, wd))
    return -np.sum(norm.logpdf(x, mu, sg) + norm.logcdf((x - th_) / wd) - np.log(np.maximum(e, 1e-300)))
BND = (np.log(50), np.log(4000)) if LOG else (50, 4000)
cells = {}
for a in range(len(KE) - 1):
    for b in range(len(TH) - 1):
        m = ok & (ik == a) & (it == b)
        if m.sum() >= 30: cells[(a, b)] = np.where(m)[0]
# global REL from big cells
big = [c for c in cells if len(cells[c]) >= 400]
def tot(rel):
    s = 0
    for c in big:
        i = cells[c]; r = minimize_scalar(lambda mu: nll(mu, rel, an[i], thr[i], wid[i]), bounds=BND, method='bounded'); s += r.fun
    return s
REL = minimize_scalar(tot, bounds=(0.05, 0.6), method='bounded').x
print(f'cells {len(cells)}, big {len(big)}, REL = {REL:.3f}')
eps = np.full(len(X), np.nan); flag = np.zeros(len(X), int); rows = []
for c, i in cells.items():
    r = minimize_scalar(lambda mu: nll(mu, REL, an[i], thr[i], wid[i]), bounds=BND, method='bounded'); mu = r.x
    e = norm.cdf((mu - thr[i]) / np.hypot(REL * (1.0 if LOG else mu), wid[i])); eps[i] = e
    # flag: the cell's mean sits below the LOWEST threshold seen in it -> eps is an extrapolation
    flag[i] = int(mu < thr[i].min())
    rows.append((KE[c[0]], KE[c[0] + 1], TH[c[1]], TH[c[1] + 1], len(i), mu, e.min(), e.max(), flag[i][0]))
SUF = '_log' if LOG else ''
np.savetxt(f'trig_cells{SUF}.txt', np.array(rows), fmt='%.2f %.2f %.1f %.1f %d %.1f %.3f %.3f %d',
           header=f'KElo KEhi thlo thhi N mu(normalised ADC) eps_min eps_max(over runs) extrapolated; REL={REL:.3f} T={T} W={W}')
np.save(f'eps_events{SUF}.npy', np.c_[run, ev, eps, flag])
print('events with eps:', np.isfinite(eps).sum(), 'of', ok.sum(), ' flagged', flag.sum())
