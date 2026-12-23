"""Breit-Wigner + penetrability version of gfit3.py (2026-12-24). Unbound states: Gamma(E) = Gn P_n,l(E)/P_n,l(E0) + Ga P_a,l(E)/P_a,l(E0), BW ~ Gamma(E)/((E-E0)^2+Gamma(E)^2/4) x triton cm momentum,
folded with the simulated response interpolated between the generated energies. --w95: width of the 9.5 (MeV or free), --d: data Ex minus true Ex above threshold.
Global fit of the 12Be(p,t)10Be Ex spectrum: simulated state shapes + breakup phase spaces (9Be+n, 6He+a, 8Be+2n).
 python gfit.py CHAIN [--th 15 --klo 10 --khi 30 --hi 12 --toys 0]   ; yields = reactions (isotropic cm) and detected counts"""
import argparse, glob, json, re, numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize
P = argparse.ArgumentParser(); P.add_argument("chain"); P.add_argument("--th", type=float, default=15); P.add_argument("--klo", type=float, default=10)
P.add_argument("--khi", type=float, default=30); P.add_argument("--lo", type=float, default=-2); P.add_argument("--hi", type=float, default=12); P.add_argument("--toys", type=int, default=0); P.add_argument("--out", default=""); P.add_argument("--bg", default="", help="csv (ex,th,ke) of the helium-side gate, used as a background shape"); P.add_argument("--bgs", type=float, default=.4); P.add_argument("--extra", default="", help="extra free states, e.g. 10.57,11.76 (+-0.3 MeV)"); P.add_argument("--seed", type=int, default=1); P.add_argument("--only", default="7.5,9.5"); P.add_argument("--cont", default="n,a,2n", help="n=9Be+n a=6He+a 2n=8Be+2n a2=6He(2+)+a n2=9Be(5/2-)+n")
P.add_argument("--w95", default="0.141"); P.add_argument("--l95", type=int, default=1); P.add_argument("--fa", type=float, default=23/141, help="alpha share of the 9.5 width"); P.add_argument("--w75", type=float, default=.0063); P.add_argument("--l75", type=int, default=1); P.add_argument("--d", type=float, default=0.); P.add_argument("--dbl", action="store_true", help="7.371 3- + 7.542 2+ at their known spacing"); P.add_argument("--wx", type=float, default=.2, help="width of the extra states"); P.add_argument("--fix95", type=float, default=0); P.add_argument("--scan", action="store_true"); P.add_argument("--ftol", type=float, default=2e-9); P.add_argument("--check", action="store_true"); P.add_argument("--pn", default="gs,3.37,6.0,7.5,9.5"); P.add_argument("--prof", action="store_true"); P.add_argument("--nobw", action="store_true", help="widths to zero: closure against gfit3"); a = P.parse_args(); from pen import P as PEN; a.w95 = -1. if a.w95 == "free" else float(a.w95); DX = .02; X0, X1 = -8., 22.; NF = int(round((X1-X0)/DX)); W = .2; RB = int(round(W/DX)); i0 = int(round((a.lo-X0)/DX)); NB = int(round((a.hi-a.lo)/W))
def load(f, skip):
    d = np.loadtxt(f, delimiter=",", skiprows=skip, ndmin=2); return d[(d[:,1] > a.th)&(d[:,1] < 42)&(d[:,2] > a.klo)&(d[:,2] < a.khi), 0]
fine = lambda x: np.histogram(x, NF, (X0, X1))[0].astype(float)
reb = lambda f: f[i0:i0+NB*RB].reshape(NB, RB).sum(1)
S = {}
for f in sorted(glob.glob(f"csv/sim_*_{a.chain}.csv")):
    E = int(re.search(r"sim_(\d+)_", f)[1])/1000; n = int(open(f).readline().split()[-1]); S[E] = (load(f, 2), n)
G = np.array(sorted(e for e in S if e >= 5.9)); u = 931.49401
M = dict(t=3.016049*u, s=(12.026921+1.007825)*u, r=10.013534*u)
def ps(E, thr, n):      # triton cm momentum x internal phase space (2 fragments: sqrt, 3 fragments: squared)
    rs = np.sqrt((M["s"]+155)**2-((155+12.026921*u)**2-(12.026921*u)**2)); m4 = M["r"]+E
    p = np.sqrt(np.clip((rs**2-(M["t"]+m4)**2)*(rs**2-(M["t"]-m4)**2), 0, None))/2/rs; return p*np.clip(E-thr, 0, None)**n
def continuum(thr, n):
    ed = np.r_[G[0], (G[1:]+G[:-1])/2, 14.25]; out = np.zeros(NF); norm = 0.
    for j, g in enumerate(G):
        if g < 6.5: continue
        es = np.linspace(ed[j], ed[j+1], 26); es = (es[1:]+es[:-1])/2; w = ps(es, thr, n)*(ed[j+1]-ed[j])/25; norm += w.sum()
        for e, ww in zip(es, w):
            if ww > 0: out += ww*fine(S[g][0]+e-g)/S[g][1]
    return out/norm     # per reaction with Ex<14.25
ALLC = dict(n=("9Be+n", 6.812, .5), a=("6He+a", 7.409, .5), a2=("6He*+a", 9.206, .5), n2=("9Be*+n", 9.241, .5)); ALLC["2n"] = ("8Be+2n", 8.476, 2.)
# response matrix T[k]: detected spectrum per reaction with true Ex EG[k]
DE = .02; EG = np.arange(6.5, 14.2501, DE); xf = X0+(np.arange(NF)+.5)*DX; GU = G[G >= 6.5]
def resp(e):
    j = int(np.clip(np.searchsorted(GU, e)-1, 0, len(GU)-2)); g0, g1 = GU[j], GU[j+1]; f = np.clip((e-g0)/(g1-g0), 0, 1); r = 0.
    for g, w in ((g0, 1-f), (g1, f)):
        if w > 0: r = r+w*np.interp(xf-(e-g), xf, HG[g])
    return r
HG = {g: gaussian_filter1d(fine(S[g][0]), .05/DX)/S[g][1] for g in GU}; TM = np.array([resp(e) for e in EG]); XJ = np.arange(-7.5, 7.5001, DE)
_g = np.arange(6.0, 14.3, .002); _pn = {l: PEN("n", l, _g) for l in range(3)}; _pa = {l: PEN("a", l, _g) for l in (0, 2)}; _pt = ps(_g, 0, 0); _pz = PEN
def PEN(c, l, x): return np.interp(x, _g, (_pn if c == "n" else _pa)[l])
def line(E0, gam, ln, fa=0., la=2, raw=False):      # yield = reactions with true Ex < 14.25; E0 true energy
    e = E0+XJ; e = e[(e > 6.812-.0 if E0 > 6.812 else e > 0)&(e < 14.24)]; GT = gam*(1-fa)*PEN("n", ln, e)/PEN("n", ln, E0)+(gam*fa*PEN("a", la, e)/PEN("a", la, E0) if fa > 0 else 0.); GT = np.maximum(GT, 1e-6)
    w = (np.arctan(2*(e+DE/2-E0)/GT)-np.arctan(2*(e-DE/2-E0)/GT))*np.interp(e, _g, _pt); w /= w.sum(); x = (e-EG[0])/DE; k = np.clip(x.astype(int), 0, len(EG)-2); f = x-k
    W_ = np.bincount(k, w*(1-f), len(EG))+np.bincount(k+1, w*f, len(EG)); return W_@TM if not raw else W_
CONT = {ALLC[k][0]: continuum(*ALLC[k][1:]) for k in a.cont.split(",")}
if a.bg:    # measured background shape, smoothed so that its own statistics cannot make a peak; yield = counts in the window
    xb = load(a.bg, 1); CONT["He-side"] = gaussian_filter1d(fine(xb), a.bgs/DX)/len(xb); print("He-side tracks in the cuts:", len(xb))
def near(E): return min(S, key=lambda g: abs(g-E))
ST = [("gs", 0., 0), ("3.37", 3.368, 0), ("6.0", 6.1, .4), ("7.5", 7.55, .4), ("9.5", 9.5, .4)]+[(x, float(x), .3) for x in a.extra.split(",") if x]     # name, start, free half-range
base = {n: (near(E), fine(S[near(E)][0])/S[near(E)][1]) for n, E, _ in ST}; xf = X0+(np.arange(NF)+.5)*DX
data = np.histogram(load(f"csv/data_{a.chain}.csv", 1), NB, (a.lo, a.hi))[0].astype(float)
NS, NC = len(ST), len(CONT); NF_ = NS-2; flat = np.ones(NB)/NB
WF = a.w95 < 0; sft = lambda c, d: np.interp(xf-d, xf, c)
if a.d: CONT = {k: (v if k == "He-side" else sft(v, a.d)) for k, v in CONT.items()}
FR = [.5]   # share of the 3- in the doublet
def comps_slow(p):           # p = yields[NS], cont[NC], flat, positions[3+], width of the 9.5, share of the 7.371, sigma_extra, common shift. Positions are OBSERVED, true = position - d
    pos = [0., 3.368, *p[NS+NC+1:NS+NC+1+NF_]]; sg, sh = p[-2], p[-1]; r = []
    for (n, _, _), e in zip(ST, pos):
        if n in ("gs", "3.37", "6.0"): c = np.interp(xf-(e-base[n][0])-(sh if n != "6.0" else 0), xf, base[n][1])
        elif n == "7.5":
            t = e-a.d
            if a.dbl: c = p[-3]*line(t-.0855, 1e-4 if a.nobw else .0157, 2)+(1-p[-3])*line(t+.0855, 1e-4 if a.nobw else .0063, 1)   # e = middle of the doublet, 7.4565
            else: c = line(t, 1e-4 if a.nobw else a.w75, a.l75)
            c = sft(c, a.d)
        elif n == "9.5": c = sft(line(e-a.d, 1e-4 if a.nobw else p[-4], a.l95, a.fa), a.d)
        else: c = sft(line(e-a.d, 1e-4 if a.nobw else a.wx, 2), a.d)
        r.append(reb(gaussian_filter1d(c, sg/DX)))
    for c in CONT.values(): r.append(reb(gaussian_filter1d(c, sg/DX)))
    return np.array(r+[flat])
def mu(p): return p[:NS+NC+1]@comps(p)+1e-9
SC = 100.
def nll(q, d): p = q.copy(); p[:NS+NC+1] *= SC; m = mu(p); return (m-d*np.log(m)).sum()
NL = NS+NC+1
# tables in the extra smearing (and, for the bound peaks, in the position): the fit then only interpolates
SG = np.arange(.05, .6201, .057); smear = lambda A, g: np.array([reb(gaussian_filter1d(v, g/DX)) for v in A])
SD = np.arange(-.5, .5001, .02); S6 = np.arange(5.68, 6.5201, .02)
TT = np.array([smear([sft(t, a.d) for t in TM], g) for g in SG]); TC = np.array([smear(CONT.values(), g) for g in SG])
TP = [np.array([smear([np.interp(xf-x, xf, base[n][1]) for x in SD], g) for g in SG]) for n in ("gs", "3.37")]; TP[1] = np.array([smear([np.interp(xf-(3.368-base["3.37"][0])-x, xf, base["3.37"][1]) for x in SD], g) for g in SG])
T6 = np.array([smear([np.interp(xf-(x-base["6.0"][0]), xf, base["6.0"][1]) for x in S6], g) for g in SG])
TTk = TT.transpose(1, 0, 2).copy()
def lin(T, ax, x): k = min(max(int((x-ax[0])/(ax[1]-ax[0])), 0), len(ax)-2); f = (x-ax[k])/(ax[1]-ax[0]); return (1-f)*T[k]+f*T[k+1]
def quad(T, x):         # quadratic in the smearing
    h = SG[1]-SG[0]; k = min(max(int(round((x-SG[0])/h)), 1), len(SG)-2); f = (x-SG[k])/h; return T[k-1]*f*(f-1)/2+T[k]*(1-f*f)+T[k+1]*f*(f+1)/2
_L = {}
def one(i, p):          # component i only
    sg, sh = p[-2], p[-1]
    if i >= NS+NC: return flat
    if i >= NS: return quad(TC[:, i-NS], sg)
    if i < 2: k = min(max(int((sh-SD[0])/.02), 0), len(SD)-2); f = (sh-SD[k])/.02; return quad((1-f)*TP[i][:, k]+f*TP[i][:, k+1], sg)
    e = p[NL+i-2]
    if i == 2: k = min(max(int((e-S6[0])/.02), 0), len(S6)-2); f = (e-S6[k])/.02; return quad((1-f)*T6[:, k]+f*T6[:, k+1], sg)
    t = e-a.d; nb = 1e-4
    key = (i, e, p[-4], p[-3])
    if key not in _L:
        if len(_L) > 3000: _L.clear()
        if i == 3 and a.dbl: w = p[-3]*line(t-.0855, nb if a.nobw else .0157, 2, raw=True)+(1-p[-3])*line(t+.0855, nb if a.nobw else .0063, 1, raw=True)
        elif i == 3: w = line(t, nb if a.nobw else a.w75, a.l75, raw=True)
        elif i == 4: w = line(t, nb if a.nobw else p[-4], a.l95, a.fa, raw=True)
        else: w = line(t, nb if a.nobw else a.wx, 2, raw=True)
        z = np.nonzero(w > 1e-9)[0]; _L[key] = np.tensordot(w[z[0]:z[-1]+1], TTk[z[0]:z[-1]+1], 1)
    return quad(_L[key], sg)
comps = lambda p: np.array([one(i, p) for i in range(NL)])
def fg(q, d):           # exact gradient for the yields, central differences for the shape parameters
    C = comps(np.r_[q[:NL]*SC, q[NL:]]); m = SC*q[:NL]@C+1e-9; g = np.zeros(len(q)); r = 1-d/m; g[:NL] = SC*C@r
    for i in range(NL, len(q)):
        if FREE[i]:
            h = 2e-3; a1, a2 = q.copy(), q.copy(); a1[i] += h; a2[i] -= h; v = i-NL; who = [v+2] if v < NF_ else [4] if i == len(q)-4 else [3] if i == len(q)-3 else range(NL-1) if i == len(q)-2 else (0, 1)
            g[i] = sum(SC*q[c]*(r@(one(c, a1)-one(c, a2))) for c in who if q[c] > 0)/2/h
    return (m-d*np.log(m)).sum(), g
FREE = None
def fit(d, off=(), start=None, fixw=None, fixy=None, full=False):
    b = [(0, None)]*(NS+NC+1)+[(5.7, 6.5), (7.15, 7.95), (9.1, 9.9)]+[(x[1]-x[2], x[1]+x[2]) for x in ST[5:]]+[(.005, 2.) if WF else (max(a.w95, 1e-4),)*2, (0, 1) if a.dbl else (.5, .5), (.05, .6), (-.5, .5)]
    if a.fix95: b[NS+NC+1+2] = (a.fix95+a.d,)*2
    if fixw is not None: b[-4] = (fixw, fixw)
    for n in off: b[[s[0] for s in ST].index(n)] = (0, 0)
    if fixy is not None: b[fixy[0]] = (fixy[1]/SC,)*2
    global FREE; FREE = [h is None or h > l for l, h in b]; best = None; k9 = NL+2; k7 = NL+1
    base0 = np.r_[np.full(NL, 1.), 6.4, 7.7, 9.6, *[x[1] for x in ST[5:]], .15, .5, .3, 0.]
    if start is not None: Q = [start.copy()]
    else: Q = []
    if start is None or full:
        for x7, x9, cc in ((7.7, 9.6, 1.), (7.4, 9.2, .3), (7.8, 9.8, 3.)): z = base0.copy(); z[k7], z[k9] = x7, x9; z[NS:NL-1] = cc; Q.append(z)
    for q in Q:
        for k, (l, h) in enumerate(b): q[k] = np.clip(q[k], l, h if h is not None else np.inf)
        for n in off: q[[z[0] for z in ST].index(n)] = 0
        r = minimize(fg, q, args=(d,), jac=True, bounds=b, method="L-BFGS-B", options=dict(maxiter=600, ftol=a.ftol, gtol=1e-5))
        if best is None or r.fun < best.fun: best = r
    return best
def errs(q, d):         # observed information on the parameters away from bounds
    fr = [i for i in range(len(q)) if not (i < NS+NC+1 and q[i] < 1e-3) and not (i == len(q)-4 and (not WF or q[i] < .02)) and not (i == len(q)-3 and (not a.dbl or not .02 < q[i] < .98))]; h = np.array([.02 if i < NS+NC+1 else .01 for i in fr]); H = np.zeros((len(fr),)*2)
    f = lambda v: nll(v, d)
    for i in range(len(fr)):
        for j in range(i, len(fr)):
            s = 0
            for x, y in ((1, 1), (1, -1), (-1, 1), (-1, -1)): v = q.copy(); v[fr[i]] += x*h[i]; v[fr[j]] += y*h[j]; s += x*y*f(v)
            H[i, j] = H[j, i] = s/4/h[i]/h[j]
    e = np.zeros(len(q)); c = np.diag(np.linalg.pinv(H)); e[fr] = np.sqrt(np.clip(c, 0, None)); return e
if a.check:
    q = np.r_[np.full(NL, 1.), 6.4, 7.72, 9.63, *[x[1] for x in ST[5:]], .141, .5, .31, -.07]; import time; A, B = comps_slow(q), comps(q); print("table check: max relative difference", np.round([abs(x-y).max()/x.max() for x, y in zip(A, B)], 4)); t0 = time.time(); [comps(q+1e-6*z) for z in range(200)]; print("ms per call", 5*(time.time()-t0))
F = fit(data); p = F.x.copy(); p[:NS+NC+1] *= SC; e = errs(F.x, data); e[:NS+NC+1] *= SC; C = comps(p); m = mu(p); eff = C.sum(1)
chi = 2*(m-data+np.where(data > 0, data*np.log(np.maximum(data, 1)/m), 0)).sum()
print(f"\n=== {a.chain} th>{a.th:g} KE {a.klo:g}-{a.khi:g} Ex {a.lo:g}..{a.hi:g}: {data.sum():.0f} counts, deviance {chi:.1f}/{NB} bins; extra sigma {p[-2]:.2f}({e[-2]:.2f}), gs/3.37 shift {p[-1]:+.2f}({e[-1]:.2f}); -lnL {F.fun:.2f}; width 9.5 {p[-4]:.3f}({e[-4]:.3f}){" FREE" if WF else " fixed"}, d {a.d:g}"+(f", 7.371 share {p[-3]:.2f}({e[-3]:.2f})" if a.dbl else ""))
for i, n in enumerate([s[0] for s in ST]+list(CONT)+["flat"]):
    t = f" Ex {p[NS+NC+1+i-2]:.2f}({e[NS+NC+1+i-2]:.2f})" if 2 <= i < NS else ""; print(f"  {n:7s} reactions {p[i]:6.0f}({e[i]:4.0f})  counts {p[i]*eff[i]:6.1f}({e[i]*eff[i]:4.1f}){t}")
if a.prof:      # profile likelihood of each yield on a grid (all starts, lower envelope), 1 sigma from interpolation; the Hessian errors are inflated by the degenerate continua
    for n in a.pn.split(","):
        k = [z[0] for z in ST].index(n); y0 = F.x[k]*SC; E = dict(gs=52, **{"3.37": 44, "6.0": 110, "7.5": 90, "9.5": 110}).get(n, 100); Y = np.array([max(y0+x*E, 0.) for x in np.arange(-2, 2.01, .25)]); V = np.zeros(len(Y)); prev = F.x
        order = list(range(8, len(Y)))+list(range(7, -1, -1))
        for i_ in order:
            if i_ in (8, 7): prev = F.x
            r = min((fit(data, (), prev, fixy=(k, Y[i_])), fit(data, (), None, fixy=(k, Y[i_]))), key=lambda r: r.fun); V[i_] = 2*r.fun; prev = r.x
        V -= min(V.min(), 2*F.fun); b_ = int(V.argmin()); up = np.interp(1, V[b_:], Y[b_:]) if V[-1] > 1 else np.nan; lo = np.interp(1, V[:b_+1][::-1], Y[:b_+1][::-1]) if V[0] > 1 else np.nan
        print(f"  profile {n:5s} {y0:6.0f}  interval {lo:.0f} .. {up:.0f}  (+{up-y0:.0f} -{y0-lo:.0f})  curve", V.round(1), flush=True)
if a.scan:
    print("  width scan of the 9.5 (MeV: 2 dlnL, yield, counts, Ex):"); f0 = min(F.fun, *[(r := fit(data, fixw=w)).fun for w in ()] or [F.fun])
    for w in (.001, .05, .1, .141, .2, .3, .4, .5, .7, 1., 1.5): r = fit(data, fixw=w); pp = r.x.copy(); pp[:NS+NC+1] *= SC; cc = comps(pp); print(f"   {w:5.3f}: {2*(r.fun-F.fun):6.2f}  {pp[4]:6.0f} {pp[4]*cc[4].sum():6.1f} {pp[NS+NC+3]:.2f}  sigma {pp[-2]:.2f}", flush=True)
rng = np.random.default_rng(a.seed); res = {}; bnd9 = (9.1, 9.9)
for n in a.only.split(","):
    F0 = fit(data, (n,), F.x, full=True); q = 2*(F0.fun-F.fun); s = f"  without {n}: q = {q:.1f} (2 params)"
    if a.toys:
        p0 = F0.x.copy(); p0[:NS+NC+1] *= SC; m0 = mu(p0); k = 0
        for _ in range(a.toys):
            d = rng.poisson(m0).astype(float); f1 = min(fit(d, (), F.x, full=True).fun, fit(d, (), F0.x+np.r_[np.where(np.arange(NS+NC+1) == [z[0] for z in ST].index(n), .3, 0), np.zeros(NF_+4)]).fun); fn = fit(d, (n,), F0.x, full=True); kk = [z[0] for z in ST].index(n)
            for x9 in np.linspace(bnd9[0]+.1, bnd9[1]-.1, 4) if n == '9.5' else (7.6,): z_ = fn.x.copy(); z_[kk] = .5; z_[NL+kk-2] = x9; f1 = min(f1, fit(d, (), z_).fun)
            qt = 2*(fn.fun-f1); k += qt >= q; print(f'TOY {n} {qt:.2f}', flush=True)
        s += f", toys p = {k}/{a.toys}"
    print(s, flush=True); res[n] = q
if a.out: json.dump(dict(chain=a.chain, lo=a.lo, w=W, data=data.tolist(), names=[s[0] for s in ST]+list(CONT)+["flat"], comps=(p[:NS+NC+1, None]*C).tolist(), p=p.tolist(), e=e.tolist(), chi=chi), open(a.out, "w"))
