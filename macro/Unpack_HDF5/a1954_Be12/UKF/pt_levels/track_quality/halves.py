src=open('stray.py').read().split('ok=lambda')[0]; exec(src)
R=A['hdb_ctrl']; runs=sorted({v[6] for v in R.values()}); sel=lambda v:v[4]<5 and v[3]>0 and 15<v[1]<42 and 10<v[2]<30
import os
for n,f in (("hdb_half1",lambda r:runs.index(r)%2==0),("hdb_half2",lambda r:runs.index(r)%2==1)):
    V=[v for v in R.values() if v[4]<5 and v[3]>0 and f(v[6])]; open(f'../a1954_Be12_globalfit/csv/data_{n}.csv','w').write("ex,th,ke\n"+"".join(f"{v[0]:.4f},{v[1]:.3f},{v[2]:.3f}\n" for v in V))
    x=np.array([v[0] for v in V if sel(v)]); w=lambda a,b:((x>=a)&(x<b)).sum(); print(n,"sel",len(x),"gs",w(-1,1),"3.37",w(2.6,4.2),"| valley 8.5-9",w(8.5,9),"peak 9.25-10",w(9.25,10),"above 10-10.75",w(10,10.75),"|",np.histogram(x,16,(5,13))[0])
