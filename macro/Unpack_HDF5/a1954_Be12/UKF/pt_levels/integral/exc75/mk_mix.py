s=open('../ang_emb/mix75.py').read()
def R(a,b,n=1):
    global s; assert s.count(a)==n,(s.count(a),a[:60]); s=s.replace(a,b)
R('"""(integral','"""Breit-Wigner and penetrability version (2026-12-24): the 7.5 and 9.5 templates are folded with the line shapes of gfit6.py. ZEROW=1 in the environment: no width (closure).\n(integral')
R('("7.5", 7.55), ("9.5", 9.5)]','("7.5", 7.542), ("9.5", 9.56)]')
R('CH = {"n": (6.812','''import os; from pen import P as PEN; ZW = os.environ.get("ZEROW", "0") == "1"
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
CH = {"n": (6.812''')
open('mix75.py','w').write(s)
