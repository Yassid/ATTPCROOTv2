#!/usr/bin/env python3
"""Kinematic mesh-pulse predictor (no pad charge): a deuteron of lab energy KE, polar angle thl (deg, beam axis) and vertex
vz (mm from the pad plane) deposits energy along its path (SRIM deuteron in D2, ranges x2 for 300 torr); the path is cut at
the pad plane (z=0), the entrance (z=1000) and r=250 mm.  Deposit vs drift time TB = 25 + z/3.6364, mesh sample = S0 + RT*TB,
convolved with an integrating response R(t) = exp(-t/TD) - exp(-t/TR) (t in samples).  Returns the peak (MeV units x R-norm)."""
import numpy as np
T = np.genfromtxt('/home/yassid/fair_install/ATTPCROOTv2-OpenKF/resources/energy_loss/deuteron_D2_600torr.txt', skip_header=3, dtype=str, invalid_raise=False)
def _num(v, u, k): return float(v) * {'keV': 1e-3, 'MeV': 1., 'GeV': 1e3, 'um': 1e-3, 'mm': 1., 'm': 1e3, 'A': 1e-7, 'cm': 10.}[u] if k else 0
E_tab = np.array([_num(r[0], r[1], 1) for r in T]); R_tab = np.array([_num(r[4], r[5], 1) for r in T]) * 2.0   # mm at 300 torr
lnE, lnR = np.log(E_tab), np.log(R_tab)
rng_of = lambda e: np.exp(np.interp(np.log(np.clip(e, E_tab[0], E_tab[-1])), lnE, lnR))
e_of = lambda r: np.exp(np.interp(np.log(np.clip(r, R_tab[0], R_tab[-1])), lnR, lnE))
S0, RT, NS, NSTEP = 1072., 3.95, 2048, 120
def response(TR, TD, n=1200):
    t = np.arange(n, dtype=float); r = np.exp(-t / TD) - np.exp(-t / TR); return r / r.max()
def deposits(ke, thl, vz):
    """per event: sample positions (NSTEP) and energy deposited per step"""
    ke, thl, vz = map(np.atleast_1d, (ke, thl, vz)); R0 = rng_of(ke); c, s = np.cos(np.radians(thl)), np.sin(np.radians(thl))
    smax = R0.copy()
    with np.errstate(divide='ignore', invalid='ignore'):
        smax = np.minimum(smax, np.where(c > 1e-6, vz / c, np.where(c < -1e-6, (vz - 1000) / c, np.inf)))
        smax = np.minimum(smax, np.where(s > 1e-6, 250 / s, np.inf))
    f = (np.arange(NSTEP + 1) / NSTEP)[None, :]; S = smax[:, None] * f
    E = e_of(np.clip(R0[:, None] - S, 0, None)); E[(R0[:, None] - S) <= R_tab[0]] = 0
    dE = -np.diff(E, axis=1); sm = .5 * (S[:, 1:] + S[:, :-1]); z = vz[:, None] - sm * c[:, None]
    samp = S0 + RT * (25 + z / 3.6364); return samp, dE
def predict(ke, thl, vz, TR=10., TD=400., chunk=20000):
    out = np.zeros(len(np.atleast_1d(ke))); arg = np.zeros_like(out); r = response(TR, TD)
    for i in range(0, len(out), chunk):
        samp, dE = deposits(ke[i:i + chunk], thl[i:i + chunk], vz[i:i + chunk]); n = len(dE); G = np.zeros((n, NS))
        ix = np.clip(samp.astype(int), 0, NS - 1); np.add.at(G, (np.repeat(np.arange(n), ix.shape[1]), ix.ravel()), dE.ravel())
        F = np.fft.irfft(np.fft.rfft(G, 4096) * np.fft.rfft(r, 4096), 4096)[:, :NS]; w = F[:, 1150:2048]
        out[i:i + chunk] = w.max(1); arg[i:i + chunk] = 1150 + w.argmax(1)
    return out, arg
