"""12Be(p,t)10Be one-step 2n-cluster pickup in FRESCO, finite range. Unit amplitudes, one state per deck.
Elab(p) = 155/12.026921*1.007825 = 12.99 MeV, Q(g.s.) = 4.809 MeV, S2n(12Be) = 3.673, S2n(t) = 8.482."""
import os,subprocess,re,sys,numpy as np
EL=155/12.026921*1.007825; U=931.494; Q=(12.026921+1.007825-3.016049-10.013534)*U; S2T=8.4818; S2B=S2T-Q; ECM=EL*12.026921/13.034746
def protons(k):
    A,Z,e=12.,4.,4/12.
    if k=='perey': return [(53.3-.55*EL+.4*Z/A**(1/3)+27*e,1.25,.65),(13.5,1.25,.47),(7.5,1.25,.65),0.]
    if k=='ch89':
        rc=1.238+.116/A**(1/3); ec=6*Z*1.44/(5*rc*A**(1/3)); d=EL-ec; r=lambda a,b:a+b/A**(1/3)
        return [(52.9+13.1*e-.299*d,r(1.25,-.225),.69),((10+18*e)/(1+np.exp((d-36)/37)),r(1.33,-.42),.69),(5.9,r(1.34,-1.2),.63),7.8/(1+np.exp((35-d)/16))]
def deck(ex,J,par,L,nn,p='perey',vt=1.,wt=1.,rt=1.2,rb=1.25):
    et=(ECM+Q-ex)*13.029583/10.013534; e=.2; V=(165-.17*et-6.4*e)*vt; W=(46-.33*et-110*e)*wt; R,D,SO,WV=protons(p)
    return f"""12Be(p,t)10Be Ex={ex} L={L} nn={nn}
NAMELIST
 &FRESCO hcm=0.05 rmatch=40.0 rintp=0.25 hnl=0.1 rnl=12.0 centre=0.0 jtmin=0.0 jtmax=25.0 absend=-1.0
  thmin=1.0 thmax=179.0 thinc=1.0 ips=0.0 it0=0 iter=1 iblock=0 chans=1 smats=2 xstabl=1 elab(1)={EL:.4f} /
 &PARTITION namep='PROTON' massp=1.007825 zp=1 nex=1 pwf=T namet='BE-12' masst=12.026921 zt=4 qval=0.0 /
 &STATES jp=0.5 ptyp=1 ep=0.0 cpot=1 jt=0.0 ptyt=1 et=0.0 /
 &PARTITION namep='TRITON' massp=3.016049 zp=1 nex=1 pwf=T namet='BE-10' masst=10.013534 zt=4 qval={Q:.4f} /
 &STATES jp=0.5 ptyp=1 ep=0.0 cpot=2 jt={J:.1f} ptyt={par} et={ex} /
 &partition /
 &pot kp=1 type=0 p(1:3)=12.0 0.0 1.25 /
 &pot kp=1 type=1 p(1:6)={R[0]:.3f} {R[1]:.4f} {R[2]} {WV:.3f} {R[1]:.4f} {R[2]} /
 &pot kp=1 type=2 p(1:6)=0 0 0 {D[0]:.3f} {D[1]:.4f} {D[2]} /
 &pot kp=1 type=3 p(1:3)={SO[0]} {SO[1]:.4f} {SO[2]} /
 &pot kp=2 type=0 p(1:3)=10.0 0.0 1.30 /
 &pot kp=2 type=1 p(1:6)={V:.3f} {rt} 0.72 {W:.3f} 1.40 0.84 /
 &pot kp=2 type=3 p(1:3)=2.5 1.2 0.72 /
 &pot kp=3 type=0 p(1:3)=10.0 0.0 1.25 /
 &pot kp=3 type=1 p(1:3)=60.0 {rb} 0.65 /
 &pot kp=4 type=0 p(1:3)=1.0 0.0 1.25 /
 &pot kp=4 type=1 p(1:3)=60.0 1.25 0.65 /
 &pot /
 &OVERLAP kn1=1 kn2=0 ic1=1 ic2=2 in=1 kind=0 nn=1 l=0 sn=0.0 j=0.0 kbpot=4 be={S2T} isc=1 ipc=1 /
 &OVERLAP kn1=2 kn2=0 ic1=1 ic2=2 in=-2 kind=0 nn={nn} l={L} sn=0.0 j={L:.1f} kbpot=3 be={S2B+ex:.4f} isc=1 ipc=1 /
 &overlap /
 &COUPLING icto=2 icfrom=1 kind=7 ip1=0 ip2=0 ip3=0 /
  &cfp in=1 ib=1 ia=1 kn=1 a=1.0 /
  &cfp in=2 ib=1 ia=1 kn=2 a=1.0 /
  &cfp /
 &COUPLING /
"""
def run(tag,**k):
    d=f"runs/{tag}"; os.makedirs(d,exist_ok=True); open(d+"/in","w").write(deck(**k))
    subprocess.run("fresco < in > out 2>&1",shell=True,cwd=d); f=d+"/fort.202"
    if not os.path.exists(f): return None
    a=np.array([list(map(float,l.split()[:2])) for l in open(f) if re.match(r"\s*[\d.]",l)]); return a
