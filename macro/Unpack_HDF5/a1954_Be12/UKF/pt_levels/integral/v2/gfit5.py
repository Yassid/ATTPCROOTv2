"""gfit5 = gfit4 + a LINEAR energy scale: measured = E + shift + slope*E, slope fixed by the g.s. and 3.37 (2026-12-22).
The free peaks are reported both as fitted and corrected to the scale: E = (E_fit - shift)/(1 + slope).
Global fit of the 12Be(p,t)10Be Ex spectrum: simulated state shapes + breakup phase spaces (9Be+n, 6He+a, 8Be+2n).
 python gfit.py CHAIN [--th 15 --klo 10 --khi 30 --hi 12 --toys 0]   ; yields = reactions (isotropic cm) and detected counts"""
import argparse, glob, json, re, numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize
P = argparse.ArgumentParser(); P.add_argument("chain"); P.add_argument("--th", type=float, default=15); P.add_argument("--klo", type=float, default=10)
P.add_argument("--khi", type=float, default=30); P.add_argument("--lo", type=float, default=-2); P.add_argument("--hi", type=float, default=12); P.add_argument("--toys", type=int, default=0); P.add_argument("--out", default=""); P.add_argument("--bg", default="", help="csv (ex,th,ke) of the helium-side gate, used as a background shape"); P.add_argument("--bgs", type=float, default=.4); P.add_argument("--extra", default="", help="extra free states, e.g. 10.57,11.76 (+-0.3 MeV)"); P.add_argument("--seed", type=int, default=1); P.add_argument("--only", default="7.5,9.5"); P.add_argument("--fix95", type=float, default=0, help="fix the 9.5 position (MeV), e.g. 9.56 = known 2+"); P.add_argument("--cont", default="n,a,2n", help="n=9Be+n a=6He+a 2n=8Be+2n a2=6He(2+)+a n2=9Be(5/2-)+n")
a = P.parse_args(); DX = .02; X0, X1 = -8., 22.; NF = int(round((X1-X0)/DX)); W = .2; RB = int(round(W/DX)); i0 = int(round((a.lo-X0)/DX)); NB = int(round((a.hi-a.lo)/W))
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
CONT = {ALLC[k][0]: continuum(*ALLC[k][1:]) for k in a.cont.split(",")}
if a.bg:    # measured background shape, smoothed so that its own statistics cannot make a peak; yield = counts in the window
    xb = load(a.bg, 1); CONT["He-side"] = gaussian_filter1d(fine(xb), a.bgs/DX)/len(xb); print("He-side tracks in the cuts:", len(xb))
def near(E): return min(S, key=lambda g: abs(g-E))
ST = [("gs", 0., 0), ("3.37", 3.368, 0), ("6.0", 6.1, .4), ("7.5", 7.55, .4), ("9.5", 9.5, .4)]+[(x, float(x), .3) for x in a.extra.split(",") if x]     # name, start, free half-range
base = {n: (near(E), fine(S[near(E)][0])/S[near(E)][1]) for n, E, _ in ST}; xf = X0+(np.arange(NF)+.5)*DX
data = np.histogram(load(f"csv/data_{a.chain}.csv", 1), NB, (a.lo, a.hi))[0].astype(float)
NS, NC = len(ST), len(CONT); NF_ = NS-2; flat = np.ones(NB)/NB
def comps(p):           # p = yields[NS], cont[NC], flat, positions[3], sigma_extra, common shift, slope
    pos = [0., 3.368, *p[NS+NC+1:NS+NC+1+NF_]]; sg, sh, sl = p[-3], p[-2], p[-1]; r = []
    for (n, _, _), e in zip(ST, pos): r.append(reb(gaussian_filter1d(np.interp(xf-(e-base[n][0])-((sh+sl*e) if n in ("gs", "3.37") else 0), xf, base[n][1]), sg/DX)))
    for c in CONT.values(): r.append(reb(gaussian_filter1d(c, sg/DX)))
    return np.array(r+[flat])
def mu(p): return p[:NS+NC+1]@comps(p)+1e-9
SC = 100.
def nll(q, d): p = q.copy(); p[:NS+NC+1] *= SC; m = np.maximum(mu(p), 1e-9); return (m-d*np.log(m)).sum()
def fit(d, off=(), start=None):
    b = [(0, None)]*(NS+NC+1)+[(5.7, 6.5), (7.15, 7.95), (9.1, 9.9)]+[(x[1]-x[2], x[1]+x[2]) for x in ST[5:]]+[(.05, .6), (-.5, .5), (-.1, .1)]
    for n in off: b[[s[0] for s in ST].index(n)] = (0, 0)
    if a.fix95: b[NS+NC+1+2] = (a.fix95, a.fix95)
    best = None
    for s0 in ([start] if start is not None else [.25, .45]):
        q = np.r_[np.full(NS+NC+1, 1.), 6.15, 7.6, 9.5, *[x[1] for x in ST[5:]], s0, 0., 0.] if start is None else start.copy()
        for k, (l, h) in enumerate(b): q[k] = np.clip(q[k], l, h if h is not None else np.inf)
        r = minimize(nll, q, args=(d,), bounds=b, method="L-BFGS-B", options=dict(maxiter=400))
        if best is None or r.fun < best.fun: best = r
    return best
def errs(q, d):         # observed information on the parameters away from bounds
    fr = [i for i in range(len(q)) if not (i < NS+NC+1 and q[i] < 1e-3)]; h = np.array([.02 if i < NS+NC+1 else .01 for i in fr]); H = np.zeros((len(fr),)*2)
    f = lambda v: nll(v, d)
    for i in range(len(fr)):
        for j in range(i, len(fr)):
            s = 0
            for x, y in ((1, 1), (1, -1), (-1, 1), (-1, -1)): v = q.copy(); v[fr[i]] += x*h[i]; v[fr[j]] += y*h[j]; s += x*y*f(v)
            H[i, j] = H[j, i] = s/4/h[i]/h[j]
    e = np.zeros(len(q)); Ci = np.linalg.pinv(H); c = np.diag(Ci); e[fr] = np.sqrt(np.clip(c, 0, None)); CV = np.zeros((len(q),)*2); CV[np.ix_(fr, fr)] = Ci; return e, CV
F = fit(data); p = F.x.copy(); p[:NS+NC+1] *= SC; e, CV = errs(F.x, data); e[:NS+NC+1] *= SC; C = comps(p); m = mu(p); eff = C.sum(1)
chi = 2*(m-data+np.where(data > 0, data*np.log(np.maximum(data, 1)/m), 0)).sum()
print(f"\n=== {a.chain} th>{a.th:g} KE {a.klo:g}-{a.khi:g} Ex {a.lo:g}..{a.hi:g}: {data.sum():.0f} counts, deviance {chi:.1f}/{NB} bins; extra sigma {p[-3]:.2f}({e[-3]:.2f}), gs/3.37 shift {p[-2]:+.3f}({e[-2]:.3f}), slope {100*p[-1]:+.2f}({100*e[-1]:.2f}) %")
for i, n in enumerate([s[0] for s in ST]+list(CONT)+["flat"]):
    t = f" Ex {p[NS+NC+1+i-2]:.2f}({e[NS+NC+1+i-2]:.2f})" if 2 <= i < NS else ""; print(f"  {n:7s} reactions {p[i]:6.0f}({e[i]:4.0f})  counts {p[i]*eff[i]:6.1f}({e[i]*eff[i]:4.1f}){t}")
sh, sl = p[-2], p[-1]
for i, n in enumerate([s_[0] for s_ in ST][2:]):
    k = NS+NC+1+i; E = p[k]; Et = (E-sh)/(1+sl); g = np.zeros(len(p)); g[k] = 1/(1+sl); g[-2] = -1/(1+sl); g[-1] = -(E-sh)/(1+sl)**2
    print(f"  {n:5s} fitted {E:.3f}({e[k]:.3f})  scale-corrected {Et:.3f}({np.sqrt(max(g@CV@g, 0)):.3f})")
rng = np.random.default_rng(a.seed); res = {}
for n in a.only.split(","):
    F0 = fit(data, (n,)); q = 2*(F0.fun-F.fun); s = f"  without {n}: q = {q:.1f} (2 params)"
    if a.toys:
        p0 = F0.x.copy(); p0[:NS+NC+1] *= SC; m0 = mu(p0); k = 0
        for _ in range(a.toys):
            d = rng.poisson(m0).astype(float); f1 = min(fit(d).fun, fit(d, (), F0.x+np.r_[np.where(np.arange(NS+NC+1) == [z[0] for z in ST].index(n), .3, 0), np.zeros(NF_+3)]).fun); qt = 2*(fit(d, (n,)).fun-f1); k += qt >= q; print(f'TOY {n} {qt:.2f}', flush=True)
        s += f", toys p = {k}/{a.toys}"
    print(s, flush=True); res[n] = q
if a.out: json.dump(dict(chain=a.chain, lo=a.lo, w=W, data=data.tolist(), names=[s[0] for s in ST]+list(CONT)+["flat"], comps=(p[:NS+NC+1, None]*C).tolist(), p=p.tolist(), e=e.tolist(), chi=chi), open(a.out, "w"))
