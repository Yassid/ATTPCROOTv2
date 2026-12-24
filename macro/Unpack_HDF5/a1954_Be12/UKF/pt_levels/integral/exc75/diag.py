import numpy as np,glob,re,sys; sys.path[:0]=['/home/yassid/a1954_Be12_reco_s1/ana','/home/yassid/spyral_be12/runpid']; from mkcsv import Ex; from scipy.stats import ks_2samp,poisson
exec(open('/home/yassid/spyral_be12/runpid/runpid.py').read().split("rng=")[0]); MT=3.0155*U
d=np.loadtxt('ev.txt'); run,ke,phi,c2,ndf,vz,nsm,ntr=d[:,1],d[:,4],d[:,6],d[:,7],d[:,8],d[:,9],d[:,10],d[:,11]; th=d[:,5]-.65+.041*(ke-20)
k=(d[:,12]==1)&(ndf>0)&(c2<=5)&(vz>=116.1)&(ke>10)&(ke<30)&(th>10)&(th<42); d,run,ke,phi,c2,ndf,vz,nsm,ntr,th=[q[k] for q in (d,run,ke,phi,c2,ndf,vz,nsm,ntr,th)]; X=Ex(155-9.1*(vz-616.1)/1000,th,ke)
def tc(th,ke,eb=155.):
    mb,mp,mt=12.0247267*U,1.0072765*U,3.0155007*U; pb=np.sqrt(eb**2+2*eb*mb); bt=pb/(eb+mb+mp); g=1/np.sqrt(1-bt*bt); p=np.sqrt(ke**2+2*ke*mt); c=np.cos(np.radians(th)); return 180-np.degrees(np.arctan2(p*np.sin(np.radians(th)),g*(p*c-bt*(ke+mt))))
C=tc(th,ke); P={int(re.search(r'run_(\d+)',f)[1]):np.loadtxt(f,delimiter=',',skiprows=1,ndmin=2) for f in glob.glob('/home/yassid/a1954_Be12_reco_s1/pid_mult/run_*.csv')}
G=Path(json.load(open('/home/yassid/a1954_Be12_reco_s1/triton_12Be_int_v2.json'))['vertices']); br=np.sqrt(ke**2+2*ke*MT)/299.792458; R=[];bm=[];ntk=[];npt=[]
for r,t0,b in zip(run,d[:,5],br):
    q=P[int(r)]; q=q[(q[:,6]>500)&(q[:,6]<800)]; q=q[G.contains_points(q[:,:2])]; s=abs(180-q[:,3]-t0)/1.5+abs(q[:,1]/b-1)/.06; j=s.argmin() if len(q) else 0; ok=len(q) and s[j]<4; R.append(q[j,0]/y(q[j,1],3.0155) if ok else np.nan); bm.append(q[j,1]/b if ok else np.nan); ntk.append(q[j,7] if ok else np.nan); npt.append(q[j,5] if ok else np.nan)
R,bm,ntk,npt=map(np.array,(R,bm,ntk,npt)); np.savez('ev.npz',run=run,ke=ke,th=th,phi=phi,c2=c2,vz=vz,X=X,C=C,R=R,ntk=ntk,npt=npt,entry=d[:,2]); print('in cuts',len(X),'PID matched',np.isfinite(R).sum())
hi=(C>53)&(C<75); lo=(C>26)&(C<53); p7=(X>7.2)&(X<8.2); p6=(X>5.7)&(X<6.9); up=(X>8.4)&(X<11)
S=dict(A7=hi&p7,A6=hi&p6,Aup=hi&up,B7=lo&p7); print({a:int(b.sum()) for a,b in S.items()})
print('%-10s'%'median',*['%9s'%a for a in S],'   KS p (A7 vs A6, A7 vs Aup)')
for n,v in (('KE',ke),('theta lab',th),('vz-116',vz-116.1),('phi',phi%360),('chi2/ndf',c2),('PID ratio',R),('ntracks',ntk),('points',npt),('run',run)):
    print('%-10s'%n,*['%9.2f'%np.nanmedian(v[m]) for m in S.values()],'   %.2f %.2f'%tuple(ks_2samp(v[S['A7']][np.isfinite(v[S['A7']])],v[S[o]][np.isfinite(v[S[o]])]).pvalue for o in ('A6','Aup')))
print('PID ratio hist .85-1.25 step .05: A7',np.histogram(R[S['A7']],np.arange(.8,1.31,.05))[0],'A6',np.histogram(R[S['A6']],np.arange(.8,1.31,.05))[0],'Aup',np.histogram(R[S['Aup']],np.arange(.8,1.31,.05))[0])
print('Ex 5-10, 0.25 MeV, in slices'); b=np.arange(5,10.01,.25); print(' '*18,' '.join('%4.1f'%q for q in b[:-1]))
for l,m in [(f'cm {a}-{c}',(C>=a)&(C<c)) for a,c in ((39,46),(46,53),(53,57),(57,61),(61,66),(66,75))]+[(f'hi KE {a}-{c}',hi&(ke>=a)&(ke<c)) for a,c in ((15,22),(22,26),(26,30))]+[(f'hi vz {a}-{c}',hi&(vz-116>=a)&(vz-116<c)) for a,c in ((0,250),(250,450),(450,900))]+[(f'hi th {a}-{c}',hi&(th>=a)&(th<c)) for a,c in ((20,29),(29,33),(33,42))]+[('hi R<1.0',hi&(R<1.0)),('hi R>1.0',hi&(R>=1.0))]: print('%-16s'%l,'%3d'%m.sum(),' '.join('%4d'%q for q in np.histogram(X[m],b)[0]))
