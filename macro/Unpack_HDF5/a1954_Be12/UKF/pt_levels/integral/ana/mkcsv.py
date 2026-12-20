"""t.txt / he.txt (run entry tid fitter ke theta c2n ndf vz) -> Ex csv. New z frame: window at vz 0, so old vz>0 is vz>116."""
import numpy as np
u=931.49401; M1,M2,M3,M4=12.026921*u,1.007825*u,3.016049*u,10.013534*u
def Ex(Eb,th,ke): E1=Eb+M1; p1=np.sqrt(E1*E1-M1*M1); E3=ke+M3; p3=np.sqrt(E3*E3-M3*M3); E4=E1+M2-E3; return np.sqrt(np.maximum(E4*E4-(p1*p1+p3*p3-2*p1*p3*np.cos(np.radians(th))),0))-M4
def get(s,F=1,vz=116.1,a=.65,b=-.041):
    d=np.loadtxt(s+'.txt',ndmin=2); d=d[(d[:,3]==F)&(d[:,7]>0)&(d[:,6]<=5)&(d[:,8]>=vz)&(d[:,4]>0)&(d[:,4]<1000)]
    th=d[:,5]-a-b*(d[:,4]-20); x=Ex(155-9.1*(d[:,8]-616.1)/1000,th,d[:,4]); return np.c_[x,th,d[:,4]],d
if __name__=='__main__':
    H=lambda x,l,h,w: np.histogram(x,int(round((h-l)/w)),(l,h))[0]; old=np.loadtxt('/home/yassid/a1954_Be12_globalfit/csv/data_hdb_genfit.csv',delimiter=',',skiprows=1)
    S={'int':get('t')[0],'int_vz0':get('t',vz=0)[0],'int_he':get('he')[0]}
    for n,x in S.items(): np.savetxt(f'csv/data_{n}.csv',x,delimiter=',',fmt='%.4f',header='ex,th,ke',comments='')
    for k in (10,16):
        print(f"\ntheta 15-42, KE {k}-30; 0.5 MeV bins -1..12"); print(' '*8,' '.join('%4.1f'%v for v in np.arange(-1,12,.5)))
        for n,x in dict(old=old,**S).items(): s=(x[:,1]>15)&(x[:,1]<42)&(x[:,2]>k)&(x[:,2]<30); e=x[s,0]; print(f"{n:8s}",' '.join('%4d'%v for v in H(e,-1,12,.5)),f"| n {s.sum()} gs(|x|<.6) {(abs(e)<.6).sum()} 3.37 {((e>2.7)&(e<4)).sum()} 6 {((e>5.6)&(e<6.8)).sum()} 7.5 {((e>7.25)&(e<8)).sum()} 9.5 {((e>9.25)&(e<10)).sum()}")
    x=S['int']; s=(x[:,1]>15)&(x[:,1]<42)&(x[:,2]>10)&(x[:,2]<30)
    for nm,l,h in (('g.s.',-.8,.8),('3.37',2.6,4.1)): v=x[s&(x[:,0]>l)&(x[:,0]<h),0]; o=old[(old[:,1]>15)&(old[:,1]<42)&(old[:,2]>10)&(old[:,2]<30)&(old[:,0]>l)&(old[:,0]<h),0]; print(nm,"median new %.2f old %.2f"%(np.median(v),np.median(o)))
