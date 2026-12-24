"""mesh efficiency for 12Be-beam tracks: fired = recorded mesh events (all) / downscale, missed = tracks in beam-only triggers. eff = N1/(N1 + 1081*missed)"""
import numpy as np; src=open('trig3.py').read(); src=src[:src.index("print('runs'")]; exec(src); G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices']); from scipy.stats import chi2
D=1081.5; skip={142,212}; Q=[]
for f in glob.glob('trg/*.ok'):
    r0=int(os.path.basename(f)[:-3]); p='/home/yassid/a1954_Be12_reco_s1/pid_mult/run_%04d.csv'%r0
    if r0 not in skip: Q.append(np.loadtxt(p,delimiter=',',skiprows=1,ndmin=2))
Q=np.concatenate(Q); Q=Q[(Q[:,6]>500)&(Q[:,6]<800)]
def sel(sd,b,th):
    p=b*299.79; ke=np.sqrt(p*p+mp*mp)-mp; kel=44*np.cos(np.radians(th))**2; r=sd/y(b,1.00728); el=(r>.5)&(r<1.55)&(b>.1)&(b<1.1)&(abs(ke-kel)<.2*kel+.6)&(th>40)&(th<87); mt=3.0155*931.494; kt=np.sqrt((b*299.79)**2+mt*mt)-mt; g=G.contains_points(np.c_[sd,b])&(th>10)&(th<42)&(kt>10)&(kt<30)
    return {'elastic p all':el,**{f'elastic p KE {u}-{v}':el&(ke>=u)&(ke<v) for u,v in ((.7,2),(2,3),(3,4.5),(4.5,6),(6,15))},'triton gate KE 10-30':g,'triton KE 10-18':g&(kt<18),'triton KE 18-30':g&(kt>=18)}
A=sel(Q[:,0],Q[:,1],180-Q[:,3]); i=(ic>=500)&(ic<=800)&~np.isin(B[:,0],list(skip)); M=sel(sd,b,th)
for k in A:
    N=A[k].sum(); m=(M[k]&i&(ty==2)).sum(); f=(M[k]&i&(ty==3)).sum(); lo=chi2.ppf(.16,2*m)/2 if m else 0; hi=chi2.ppf(.84,2*(m+1))/2; e=lambda x:N/(N+D*x)
    print(f'{k:22s} recorded {N:6d} -> {N/D:5.1f} expected in beam triggers (seen {f}), missed {m} | eff {e(m):.2f} ({e(hi):.2f}-{e(lo):.2f})')
