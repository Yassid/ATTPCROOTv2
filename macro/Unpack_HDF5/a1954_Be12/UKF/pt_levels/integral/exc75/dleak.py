"""deuteron leak: pseudo (cm, Ex) of the tracks in the deuteron band (ratio .60-.80), same IC, z unknown (mid beam energy); then what fraction must leak to make the excess; and the PID-ratio dependence of 7.5 vs ~6"""
import numpy as np; src=open('diag.py').read(); exec(src.split("d=np.loadtxt")[0]); exec('def tc'+src.split('def tc')[1].split('\nC=tc')[0]); mt=3.0155*U
A=[]
for f in glob.glob('/home/yassid/a1954_Be12_reco_s1/pid_mult/run_*.csv'):
    q=np.loadtxt(f,delimiter=',',skiprows=1,ndmin=2); q=q[(q[:,6]>500)&(q[:,6]<800)]; A.append(q)
A=np.concatenate(A); th=180-A[:,3]; p=A[:,1]*299.792458; ke=np.sqrt(p*p+mt*mt)-mt; k=(th>10)&(th<42)&(ke>10)&(ke<30); A,th,ke=A[k],th[k],ke[k]; r=A[:,0]/y(A[:,1],3.0155); c=tc(th,ke); x=Ex(155,th,ke); h=(c>53)&(c<75); b=np.arange(4,11.1,.5)
print('cm 53-75, pseudo Ex 0.5 MeV from',b[0]); 
for a,e in ((.5,.65),(.65,.75),(.75,.82),(.82,.88),(.88,.95),(.95,1.02),(1.02,1.1),(1.1,1.2),(1.2,1.35)): m=h&(r>a)&(r<e); print(f'  ratio {a:.2f}-{e:.2f} n {m.sum():4d}',np.histogram(x[m],b)[0])
m=(x>7.2)&(x<8.2); print('ratio profile of pseudo Ex 7.2-8.2, bins .06 from .45:'); B=np.arange(.45,1.42,.06)
print('  cm 53-75',np.histogram(r[m&h],B)[0]); print('  cm 26-53',np.histogram(r[m&(c>26)&(c<53)],B)[0]); m=(x>5.5)&(x<6.9); print('  ~6 53-75',np.histogram(r[m&h],B)[0])
e=np.load('ev.npz'); X,C,R=e['X'],e['C'],e['R']; H=(C>53)&(C<75); L=(C>26)&(C<53)
for a in (.85,.92,.96,1.0,1.04): q=R>a; n=[((X>7.2)&(X<8.2)&g&q).sum() for g in (H,L)]+[((X>5.7)&(X<6.9)&g&q).sum() for g in (H,L)]; print(f'R>{a:.2f}: 7.5 window hi {n[0]} lo {n[1]} | 6 hi {n[2]} lo {n[3]} | double ratio (7.5/6)hi/(7.5/6)lo {n[0]*n[3]/n[1]/n[2]:.2f} +- {n[0]*n[3]/n[1]/n[2]*np.sqrt(sum(1/z for z in n)):.2f}')
for a in (.94,.98): 
    q=R>a; np.savetxt(f'../ana/csv/data_R{int(round(a*100))}.csv',np.c_[X,e['th'],e['ke']][q],delimiter=',',fmt='%.4f',header='ex,th,ke',comments=''); print('wrote R>',a,q.sum())
np.savetxt('../ana/csv/data_Rlow.csv',np.c_[X,e['th'],e['ke']][R<=.98],delimiter=',',fmt='%.4f',header='ex,th,ke',comments='')
