exec(open('sug.py').read().split("print('tracks'")[0]); from scipy.optimize import minimize
F=np.loadtxt('pidfate.txt'); fb,fr=F[:,1],F[:,0]/y(np.maximum(F[:,1],.3))/.8923
# valley: deuteron gauss + triton gauss (position and width free near the line) + flat, binned Poisson likelihood, ratio .54-1.45
e=np.arange(.54,1.4501,.04); c=(e[1:]+e[:-1])/2
def mod(p): g=lambda a,m,s:abs(a)*np.exp(-.5*((c-m)/s)**2); return g(*p[:3])+g(*p[3:6])+abs(p[6])+1e-6
rng=np.random.default_rng(1)
for lo,hi in ((.9,1.05),(1.05,1.2),(1.2,1.35),(1.35,1.5)):
    h=np.histogram(r[(b>lo)&(b<hi)],e)[0]
    def fit(h):
        n=lambda p:(mod(p)-h*np.log(mod(p))).sum()+.5*((p[4]-1.02)/.03)**2+.5*((p[5]-.08)/.015)**2
        q=minimize(n,[h.max(),.73,.08,h[11],1.02,.08,h[-3:].mean()],method='Nelder-Mead',options=dict(maxiter=8000,maxfev=8000)).x; x=np.arange(.75,1.0,.002); d=abs(q[0])*np.exp(-.5*((x-q[1])/q[2])**2); t=abs(q[3])*np.exp(-.5*((x-q[4])/q[5])**2); return q,x[np.argmin(abs(d-t))],np.interp(.86,x,d/(d+t+abs(q[6])))
    q,x,fd=fit(h); T=[fit(rng.poisson(h))[1] for _ in range(20)]
    print(f'Brho {lo}-{hi}: d at {q[1]:.2f} sig {abs(q[2]):.3f}, t at {q[4]:.2f} sig {abs(q[5]):.3f} amp {abs(q[3]):.0f} flat {abs(q[6]):.0f}, d = t at {x:.3f} +- {np.std(T):.3f}, d share at .86: {fd:.2f}')
V=json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices']; W=np.array(V); g=lambda k,b:[k*y(b)*.8923,b]
def make(k):   # v2 everywhere except the left edge between Brho 1.0 and 1.55
    i=[j for j,v in enumerate(V) if v[1]==1.0 and abs(v[0]-18.0379)<.01][0]; L=[list(map(float,g(min(k,.86+.4*(x-1.0)),x))) for x in np.arange(1.05,1.451,.05)]; return V[:i]+[list(map(float,g(min(k,.86),1.0)))]+L+V[i+3:]
strip=lambda P,x,yy:P.contains_points(np.c_[x,yy])
sx,sy=D[:,0],D[:,1]; K=(sy>.8)&(sy<1.5)
print('gate  data tracks(Brho .8-1.5)  sim emb eff  sim plain eff | Spyral tags inside: Ex<6.9, 7-12.5')
for n,vv in [('v2',V)]+[(f'{k:.2f}',make(k)) for k in (.90,.88,.86,.84,.82)]:
    P=Path(vv); ef=[]
    for s in S: m=(s[:,0]>.8)&(s[:,0]<1.45); ef.append(strip(P,s[m,1]*y(s[m,0])*.8923,s[m,0]).mean())
    a=strip(P,F[:,0],F[:,1]); print(f'{n:5s} {strip(P,sx,sy)[K].sum():5d}  {ef[0]:.3f} {ef[1]:.3f} | {a[F[:,2]<6.9].sum()}/{(F[:,2]<6.9).sum()}  {a[(F[:,2]>7)&(F[:,2]<12.5)].sum()}/{((F[:,2]>7)&(F[:,2]<12.5)).sum()}')
