exec(open('mm2.py').read().split("dphi=wrap")[0])
toy=open('mm2.py').read().split("# toy")[1].split("g=rng.standard_normal")[0].split("\n",1)[1]; exec(toy)
g=rng.standard_normal; S=1/1.0206
s_=np.load('mm_R.npy'); 
import collections
sq=np.array([float(l.split()[3]) for l in open('p_trk.txt') if l.split()[5]=='1'])  # sqrtdEdx, matched by brho below
bq=np.array([float(l.split()[2]) for l in open('p_trk.txt') if l.split()[5]=='1']); de=np.array([sq[np.argmin(abs(bq-b))] for b in br])
for lab,f in (("raw Brho",1.),("Brho/1.0206",S)):
    A_=mm(tht,ke,pht,vz,br*f,tha,pha,ma)-m6; B_=mm(tht,ke,pht,vz,br*f,tha,pha,m6)-ma
    print("\n",lab); print("  MM(a)-m6He  -30..14 by 2:",np.histogram(A_,22,(-30,14))[0]); print("  MM(6He)-ma  -30..14 by 2:",np.histogram(B_,22,(-30,14))[0])
    for lo,hi in ((.7,1.),(1.,1.1),(1.1,1.2),(1.2,1.3),(1.3,1.4),(1.4,1.9)):
        k=(br>=lo)&(br<hi); print(f"  Brho {lo}-{hi}: n {k.sum():3d}  med MM(a)-m6He {np.median(A_[k]):6.1f}  MM(6He)-ma {np.median(B_[k]):6.1f}  sqrtdEdx {np.median(de[k]):.1f}")
def res(p,m,st,n): return None
for nm,is6 in (("toy true a",0),("toy true 6He",1)):
    v=A if not is6 else boost(-iso(qq),np.hypot(qq,m6),H/EH)[0]; pp,tt,ff=an(v); k=(kT>10)&(kT<30)&(tT>10)&(tT<42)&(tt>4)&(tt<15); b=pp/2/C*(1+.03*g(N)); a_=(tT+.5*g(N),kT*(1+.02*g(N)),fT+2*g(N),z,b,tt+.5*g(N),ff+5*g(N))
    X=mm(*a_,ma)-m6; Y=mm(*a_,m6)-ma
    print(f"\n {nm}: Brho 5/50/95% {np.round(np.percentile(b[k],[5,50,95]),2)} theta {np.round(np.percentile(tt[k],[5,50,95]),1)} MM(a)-m6He {np.round(np.percentile(X[k],[16,50,84]),1)} MM(6He)-ma {np.round(np.percentile(Y[k],[16,50,84]),1)}")
    for lo,hi in ((1.,1.1),(1.1,1.2),(1.2,1.3),(1.3,1.4),(1.4,1.9)):
        q_=k&(b>=lo)&(b<hi); print(f"   Brho {lo}-{hi}: frac {q_.sum()/k.sum():.2f} med MM(a)-m6He {np.median(X[q_]):6.1f} MM(6He)-ma {np.median(Y[q_]):6.1f}")
A_=mm(tht,ke,pht,vz,br*S,tha,pha,ma)-m6; B_=mm(tht,ke,pht,vz,br*S,tha,pha,m6)-ma
np.savetxt('mm_out.txt',np.c_[A_,B_,br,de,ex,tha])
