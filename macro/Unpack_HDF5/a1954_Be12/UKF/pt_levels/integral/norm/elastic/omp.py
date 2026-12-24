"""p + 12Be elastic, Elab(p) 12.99 MeV (= 155 MeV 12Be at mid volume), FRESCO with the potentials expanded by PtolemyCpp. Writes cm angle, mb/sr, ratio to Rutherford"""
import re,subprocess,os,sys,numpy as np
A=12.026921; EL=12.99
def par(P):
    s=open(f"el_{P}.in").read().split("0+")[-1]; d={}
    for m in re.finditer(r'(\w+)\s*=\s*([-+0-9.eE]+)',s): d.setdefault(m[1].lower(),float(m[2]))
    return d
def deck(d,E=EL):
    g=lambda k,x=0.: d.get(k,x); a13=A**(1/3)
    return f"""p+12Be elastic
NAMELIST
 &FRESCO hcm=0.05 rmatch=30.0 jtmin=0.0 jtmax=60.0 absend=0.00001 thmin=1.0 thmax=179.0 thinc=1.0 iblock=1 chans=1 smats=2 xstabl=1 elab(1)={E:.4f} /
 &PARTITION namep='PROTON' massp=1.00728 zp=1 nex=1 namet='BE-12' masst=12.02473 zt=4 qval=0.0 /
 &STATES jp=0.5 ptyp=1 ep=0.0 cpot=1 jt=0.0 ptyt=1 et=0.0 /
 &partition /
 &pot kp=1 type=0 p(1:3)=12.0 0.0 {g('rc0',1.25):.4f} /
 &pot kp=1 type=1 p(1:6)={g('v'):.4f} {g('r0'):.4f} {g('a'):.4f} {g('vi'):.4f} {g('ri0',1.2):.4f} {g('ai',.6):.4f} /
 &pot kp=1 type=2 p(1:6)=0 0 0 {g('vsi'):.4f} {g('rsi0',1.2):.4f} {g('asi',.6):.4f} /
 &pot kp=1 type=3 p(1:3)={g('vso'):.4f} {g('rso0',1.):.4f} {g('aso',.6):.4f} /
 &pot /
 &overlap /
 &coupling /
"""
def run(tag,d,E=EL):
    os.makedirs('f_'+tag,exist_ok=True); open(f'f_{tag}/in','w').write(deck(d,E)); subprocess.run('fresco < in > out 2>&1',shell=True,cwd='f_'+tag)
    f=f'f_{tag}/fort.201'; f=f if os.path.exists(f) else f'f_{tag}/fort.16'
    return np.array([list(map(float,l.split()[:2])) for l in open(f) if re.match(r"\s*[\d.]",l) and len(l.split())>1])
if __name__=='__main__':
    ecm=EL*12.02473/(13.03201); O={}
    for P,n in zip('KVGPM',('KD03','CH89','BecGre','Perey','Menet')):
        d=par(P); a=run(n,d); a[:,1]*=(4*1.43996/4/ecm)**2/np.sin(np.radians(a[:,0]/2))**4*10; O[n]=a   # fort.201 is the ratio to Rutherford
        np.savetxt(f'{n}.txt',a); print(n,{k:v for k,v in d.items() if k in('v','r0','a','vi','vsi','rsi0','asi','vso','rc0')})
    t=np.arange(10,101,5); print('cm   Ruth ',*O)
    for x in t: r=(4*1.43996/4/ecm)**2/np.sin(np.radians(x/2))**4*10; print(f'{x:3d} {r:9.2f}',' '.join(f'{np.interp(x,a[:,0],a[:,1]):8.2f}' for a in O.values()))
