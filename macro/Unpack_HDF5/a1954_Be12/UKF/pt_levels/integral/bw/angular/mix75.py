"""Breit-Wigner and penetrability version (2026-12-24): the 7.5 and 9.5 templates are folded with the line shapes of gfit6.py. ZEROW=1 in the environment: no width (closure).
(integral reconstruction copy of a1954_Be12_globalfit/angfit10.py, 2026-12-21: paths only) Simultaneous Ex fit in theta_cm bins. Shared: 3 positions + extra width. Per bin: yields, 9Be+n (+others), flat, one common energy shift (prior 0.15 MeV).
 python angfit.py DATACHAIN SIMCHAIN CONT OUT"""
import sys, json, glob, re, numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize
dc, sc, cont, out = sys.argv[1:5]; ED = np.array([12, 20, 26, 32, 39, 46, 53, 61, 75.]); NBI = len(ED)-1
U = 931.494; mb, mp, mt = 12.0247267*U, 1.0072765*U, 3.0155007*U
def tc(th, ke, eb=155.):
    pb = np.sqrt(eb**2+2*eb*mb); bt = pb/(eb+mb+mp); g = 1/np.sqrt(1-bt*bt); p = np.sqrt(ke**2+2*ke*mt); c = np.cos(np.radians(th)); return 180-np.degrees(np.arctan2(p*np.sin(np.radians(th)), g*(p*c-bt*(ke+mt))))
LO, HI, W = -2., 12., .2; DX = .02; X0, X1 = -8., 22.; NF = 1500; RB = 10; i0 = 300; NB = 70; xf = X0+(np.arange(NF)+.5)*DX
def load(f, k):
    d = np.loadtxt(f, delimiter=",", skiprows=k, ndmin=2); d = d[(d[:,1] > 10)&(d[:,1] < 42)&(d[:,2] > 10)&(d[:,2] < 30)]; return d[:,0], np.digitize(tc(d[:,1], d[:,2]), ED)-1
fine = lambda x: np.histogram(x, NF, (X0, X1))[0].astype(float)
reb = lambda f: f[i0:i0+NB*RB].reshape(NB, RB).sum(1)
S = {}
for f in sorted(glob.glob(f"csv/sim_*_{sc}.csv")): S[int(re.search(r"sim_(\d+)_", f)[1])/1000] = (*load(f, 2), int(open(f).readline().split()[-1]))
x, b = load(f"csv/data_{dc}.csv", 1); D = [np.histogram(x[b == i], NB, (LO, HI))[0].astype(float) for i in range(NBI)]; lost = int(((b < 0)|(b >= NBI)).sum())
G = np.array(sorted(e for e in S if e >= 5.9)); ST = [("gs", 0.), ("3.37", 3.368), ("6.0", 6.1), ("7.5", 7.542), ("9.5", 9.56)]
def templ(E, i):        # simulated points within 1.05 MeV are pooled (shifted to E) to beat the simulation statistics; g.s. and 3.37 stand alone
    g = [e for e in S if abs(e-E) < (1.05 if E > 5 else .1)]; n = sum(S[e][2] for e in g); return sum(fine(S[e][0][S[e][1] == i]+E-e) for e in g)/n
NAC = [[sum((S[z][1] == i).sum() for z in S if abs(z-E) < (1.05 if E > 5 else .1)) for _, E in ST] for i in range(NBI)]
T = [[templ(E, i) if NAC[i][k] >= 15 else np.zeros(NF) for k, (_, E) in enumerate(ST)] for i in range(NBI)]   # a state without acceptance in a bin is not fitted there
def pooled(g, i): z = [e for e in S if e > 5.9 and abs(e-g) < 1.05]; return sum(fine(S[e][0][S[e][1] == i]+g-e) for e in z)/sum(S[e][2] for e in z)
u = 931.49401; M = dict(t=3.016049*u, s=(12.026921+1.007825)*u, r=10.013534*u)
def ps(E, thr, n):
    rs = np.sqrt((M["s"]+155)**2-((155+12.026921*u)**2-(12.026921*u)**2)); m4 = M["r"]+E; p = np.sqrt(np.clip((rs**2-(M["t"]+m4)**2)*(rs**2-(M["t"]-m4)**2), 0, None))/2/rs; return p*np.clip(E-thr, 0, None)**n
def continuum(i, thr, n):
    ed = np.r_[G[0], (G[1:]+G[:-1])/2, 14.25]; o = np.zeros(NF); nm = 0.
    for j, g in enumerate(G):
        if g < 6.5: continue
        pg = pooled(g, i)
        es = np.linspace(ed[j], ed[j+1], 26); es = (es[1:]+es[:-1])/2; w = ps(es, thr, n)*(ed[j+1]-ed[j])/25; nm += w.sum()
        for e, ww in zip(es, w):
            if ww > 0: o += ww*np.roll(pg, int(round((e-g)/DX)))
    return gaussian_filter1d(o/nm, .25/DX)
import os; from pen import P as PEN; ZW = os.environ.get("ZEROW", "0") == "1"
def bwline(i, E0, gn, ln, ga, la):      # true Ex on a grid centred on E0, simulated response pooled as in templ, yield = reactions
    e = E0+np.arange(-7.5, 7.5001, DX); e = e[(e > 6.812)&(e < 14.24)]; GT = gn*PEN("n", ln, e)/PEN("n", ln, E0)+(ga*PEN("a", la, e)/PEN("a", la, E0) if ga > 0 else 0.); GT = np.maximum(GT if not ZW else 1e-6, 1e-6)
    w = (np.arctan(2*(e+DX/2-E0)/GT)-np.arctan(2*(e-DX/2-E0)/GT))*ps(e, 0, 0); w /= w.sum(); o = np.zeros(NF)
    c0 = templ(E0, i)       # core with the pooled response at E0, tails with the response at their own energy
    for x, ww in zip(e, w):
        if ww < 1e-5: continue
        o += ww*(np.roll(c0, int(round((x-E0)/DX))) if abs(x-E0) < .3 else pooled(x, i))
    return o/w[w >= 1e-5].sum()
for i in range(NBI):
    if NAC[i][3] >= 15: T[i][3] = bwline(i, 7.542, .0063, 1, 0., 2)
    if NAC[i][4] >= 15: T[i][4] = bwline(i, 9.56, .118, 1, .023, 2)
CH = {"n": (6.812, .5), "a": (7.409, .5), "2n": (8.476, 2.)}; K = [[continuum(i, *CH[c]) for c in cont.split(",")] for i in range(NBI)]; NS = 5; NC = len(K[0])
def comps(i, sh, dl): # sh = pos6, pos7.5, pos9.5, sigma
    pos = [0., 3.368, *sh[:3]]; r = [reb(gaussian_filter1d(np.interp(xf-(p-E)-dl, xf, t), sh[3]/DX)) for p, (_, E), t in zip(pos, ST, T[i])]; return np.array(r+[reb(k) for k in K[i]]+[np.ones(NB)/NB])
def inner(C, d, fix=None, y0=None):       # convex Poisson fit of the yields; fix = (component, value)
    e = np.maximum(C.sum(1), 1e-6); A = C/e[:,None]; fr = [k for k in range(len(C)) if fix is None or k != fix[0]]; off = fix[1]*C[fix[0]] if fix else 0.; B = A[fr]
    def f(y): m = y@B+off+1e-6; return (m-d*np.log(m)).sum(), B@(1-d/m)
    dead = C.sum(1)[fr] < 1e-5
    r = minimize(f, np.full(len(fr), max(d.sum(), 1)/len(fr)) if y0 is None else y0, jac=True, bounds=[(0, 0) if z else (0, None) for z in dead], method="L-BFGS-B", options=dict(maxiter=300, ftol=1e-11)); y = np.zeros(len(C)); y[fr] = r.x/e[fr]
    if fix: y[fix[0]] = fix[1]
    return r.fun, y
DL = np.arange(-.45, .46, .075)
def binfit(i, sh, fix=None, d=None, grid=DL):
    d = D[i] if d is None else d; return min(((inner(comps(i, sh, q), d, fix)[0]+q*q/2/.15**2, q) for q in grid), key=lambda z: z[0])
def total(sh):
    if not (5.8 < sh[0] < 6.6 and 7.1 < sh[1] < 8.1 and 9. < sh[2] < 10. and .05 < sh[3] < .6): return 1e9
    return sum(binfit(i, sh)[0] for i in range(NBI))
best = min((minimize(total, s, method="Nelder-Mead", options=dict(xatol=.008, fatol=.03, maxfev=160, initial_simplex=np.array(s)+np.vstack([np.zeros(4), np.diag([.1, .15, .2, .08])]))) for s in ([6.2, 7.6, 9.5, .33],)), key=lambda r: r.fun); sh = best.x
fg = lambda q: np.clip(q+np.arange(-.06, .061, .02), -.5, .5); R = []; rng = np.random.default_rng(3)
dev = lambda m, d: 2*(m-d+np.where(d > 0, d*np.log(np.maximum(d, 1)/m), 0)).sum()
CC = []
print(f"=== {dc} cont {cont}: {sum(map(sum, D)):.0f} counts, outside the angle bins {lost}; 6: {sh[0]:.2f}  7.5: {sh[1]:.2f}  9.5: {sh[2]:.2f}  extra sigma {sh[3]:.2f}  nll {best.fun:.1f}")
for i in range(NBI):
    q = binfit(i, sh)[1]; f, q = binfit(i, sh, grid=fg(q)); C = comps(i, sh, q); _, y = inner(C, D[i]); m = y@C+1e-6; dv = dev(m, D[i]); f0 = f-q*q/2/.15**2
    tv = [];
    for _ in range(2): t = rng.poisson(m).astype(float); _, yt = inner(C, t, y0=None); tv.append(dev(yt@C+1e-6, t))
    pv = np.mean(np.array(tv) >= dv); CC.append((C, y, q)); iv = []
    for k in range(NS):
        if NAC[i][k] < 15: iv.append((0., 0., 0., 0., 0., int(NAC[i][k]))); continue
        g = lambda v: inner(C, D[i], (k, v))[0]-f0-.5; e = max(C[k].sum(), 1e-6); w = max(y[k], 3/e)
        hi = y[k]; st = max(np.sqrt(max(y[k]*e, 1))/e, 1/e)
        while g(hi) < 0 and hi < y[k]+50*st: hi += st/4
        lo = y[k]
        while lo > 0 and g(lo) < 0: lo -= st/4
        h9 = hi
        while g(h9) < .85 and h9 < y[k]+90*st: h9 += st/4      # one-sided 95 % limit (delta nll 1.35)
        nacc = sum((S[z][1] == i).sum() for z in S if abs(z-ST[k][1]) < (1.05 if ST[k][1] > 5 else .1)); iv.append((y[k], max(lo, 0), hi, C[k].sum(), h9, int(nacc)))
    R.append(dict(lo=ED[i], hi=ED[i+1], n=D[i].sum(), shift=q, dev=dv, p=pv, y=iv, data=D[i].tolist(), comps=(y[:,None]*C).tolist()))
    print(f"  {ED[i]:.0f}-{ED[i+1]:.0f} deg: {D[i].sum():4.0f} counts, shift {q:+.2f}, deviance {dv:5.1f}, p {pv:.2f} | counts "+"  ".join(f"{n} {v*e:.1f} (+{(h-v)*e:.1f} -{(v-l)*e:.1f})" for (n, _), (v, l, h, e, _, na) in zip(ST, iv) if na >= 15))
# spin shapes: yield(bin) = s * folded DWBA, everything else profiled
fd = "tc" if sc.startswith("tc") else "hdb"; H = [("gs", 0, "gs", [("L0", "g_gs_p_nominal"), ("L0 sd", "g_gs_sd_nominal")]), ("3.37", 1, "ex3368", [("2+", "g_3.37_p_nominal"), ("2+ sd", "g_3.37_sd_nominal"), ("2+ CH89", "g_3.37_p_CH89")]), ("7.5", 3, "EX07542", [("2+", "g_7.54_2+_p_nominal"), ("2+ sd", "g_7.54_2+_sd_nominal"), ("2+ CH89", "g_7.54_2+_p_CH89"), ("3-", "g_7.37_3-_p_nominal"), ("3- CH89", "g_7.37_3-_p_CH89")]), ("9.5", 4, "EX09560", [("2+", "g_9.56_2+_p_nominal"), ("2+ sd", "g_9.56_2+_sd_nominal")])]

# ---- 7.5 MeV peak as 7.371 3- + 7.542 2+ (or + isotropic); q = 2 dNLL to free yields, calibrated with toys from the best fit
def shape(tag, acc):
    q = np.loadtxt(f"acc/acc_{acc}_hdb.txt"); bb = np.digitize(tc(q[:,1], q[:,2]), ED)-1
    if tag: a = np.array([list(map(float, l.split()[:2])) for l in open(f"/home/yassid/a1954_Be12_dwba/runs/{tag}/fort.202") if re.match(r"\s*[\d.]", l)]); s = np.interp(q[:,0], a[:,0], a[:,1])
    else: s = np.ones(len(q))
    return np.array([s[bb == i].mean() if (bb == i).sum() > 0 else 0. for i in range(NBI)])
k = 3; ok = [i for i in range(NBI) if R[i]["y"][k][5] >= 15]; tot = sum(R[i]["y"][k][0]*R[i]["y"][k][3] for i in ok); eff = np.array([R[i]["y"][k][3] for i in range(NBI)])
nrm = lambda w: w*tot/sum(w[i]*eff[i] for i in ok)       # unit = all the free-fit counts
ntoy = int(sys.argv[5]); rng = np.random.default_rng(int(sys.argv[7]) if len(sys.argv) > 7 else 11)
def fitw(W, data, free=None):
    if free is None: free = sum(inner(CC[i][0], data[i])[0] for i in ok)
    F = lambda p: sum(inner(CC[i][0], data[i], (k, max(float(np.dot(np.abs(p), [w[i] for w in W])), 1e-9)))[0] for i in ok)
    b = min((minimize(F, s, method="Nelder-Mead", options=dict(xatol=.01, fatol=.02, maxfev=90)) for s in ([np.full(len(W), 1./len(W))] if len(W) == 1 else [[.8, .2], [.2, .8]])), key=lambda r: r.fun); return 2*(b.fun-free), np.abs(b.x)
P = {"3-": ("g_7.37_3-_p_nominal", "EX07371"), "3- sd": ("g_7.37_3-_sd_nominal", "EX07371"), "2+": ("g_7.54_2+_p_nominal", "EX07542"), "2+ sd": ("g_7.54_2+_sd_nominal", "EX07542"), "3- rb1.15": ("g_7.37_3-_p_rb_1.15", "EX07371"), "3- rb1.40": ("g_7.37_3-_p_rb_1.40", "EX07371"), "3- CH89": ("g_7.37_3-_p_CH89", "EX07371"), "iso": (None, "EX07542")}
SH = {n: nrm(shape(*v)) for n, v in P.items()}
SEL = [x+"+" if x == "2" else x for x in (sys.argv[6].replace("2+", "2p").split("&"))] if len(sys.argv) > 6 else None; SEL = [x.replace("2p", "2+") for x in SEL] if SEL else None
for c in ([SEL] if SEL else []) or (["3-"], ["2+"], ["iso"], ["3- sd"], ["3- rb1.15"], ["3- rb1.40"], ["3- CH89"], ["3-", "2+"], ["3-", "2+ sd"], ["3-", "iso"], ["2+", "iso"]):
    W = [SH[n] for n in c]; q, p = fitw(W, D); line = f"MIX {'+'.join(c):12s} q {q:5.1f} dof {len(ok)-len(c)} share "+" ".join(f"{v:.2f}" for v in p/p.sum())
    if c in (["3-"], ["2+"], ["iso"], ["3-", "2+"]) and ntoy:
        w = sum(a*b for a, b in zip(p, W)); mu = [(lambda y, C: y@C+1e-6)(inner(CC[i][0], D[i], (k, w[i]))[1], CC[i][0]) if i in ok else D[i] for i in range(NBI)]
        T0 = [fitw(W, [rng.poisson(m).astype(float) for m in mu])[0] for _ in range(ntoy)]; line += f" | toys {ntoy}: median {np.median(T0):.1f}, {np.sum(np.array(T0) >= q)} above -> p {np.mean(np.array(T0) >= q):.3f}"
    print(line, flush=True)
