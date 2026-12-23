"""ON (adopted, v2 gate) vs OFF (reco_s1) tritons by RAW event (evmap). Z = events where OFF found no cluster -> fallback hands them to ON. Writes data_fb.csv."""
import sys,os,glob,numpy as np
sys.path.insert(0,'/home/yassid/a1954_Be12_reco_int/ana'); from mkcsv import Ex
Z=set()
for f in glob.glob('out/ntrk_*.txt'):
    r=int(f.split('_')[-1][:-4]); Z|={(r,int(l.split()[0])) for l in open(f) if l[0]!='#'}
def get(m,vz=116.1):
    d=np.concatenate([np.loadtxt(f,delimiter=',',ndmin=2).reshape(-1,5) for f in sorted(glob.glob(f'maps/{m}_*.csv')) if os.path.getsize(f)]); d=d[(d[:,4]>=vz)&(d[:,2]>0)&(d[:,2]<1000)]
    th=d[:,3]-.65+.041*(d[:,2]-20); return np.c_[Ex(155-9.1*(d[:,4]-616.1)/1000,th,d[:,2]),th,d[:,2]],[(int(a),int(b)) for a,b in d[:,:2]]
xa,ka=get('int'); xb,kb=get('s1'); cut=lambda x:(x[:,1]>10)&(x[:,1]<42)&(x[:,2]>10)&(x[:,2]<30)
W=[("g.s.",-.7,.7),("3.37",2.6,4.1),("~6",5.5,6.9),("7.5",7.2,8.1),("9.5",9.2,10.2),("10.2-12",10.2,12)]
w=lambda e:' '.join(f"{n} {((e>l)&(e<h)).sum():3d}" for n,l,h in W)
add=np.array([q in Z for q in ka]); print('in cuts ON',cut(xa).sum(),'OFF',cut(xb).sum(),'(chain: 566 / 702)')
print('ON tritons in no-cluster events: all',add.sum(),'in cuts',(add&cut(xa)).sum(),'|',w(xa[add&cut(xa),0]))
ca={q for q,c in zip(ka,cut(xa)) if c}; cb={q for q,c in zip(kb,cut(xb)) if c}; allb=set(kb)
print('in-cut events common',len(ca&cb),'only ON',len(ca-cb),'only OFF',len(cb-ca))
lost=ca-cb; print('only ON: no cluster in OFF',len(lost&Z),', triton fitted but out of cuts/bin',len((lost-Z)&allb),', other',len(lost-Z-allb))
for n,x,K,s in (('only ON',xa,ka,lost),('only OFF',xb,kb,cb-ca)): m=cut(x)&np.array([q in s for q in K]); print(n,m.sum(),w(x[m,0]))
fb=np.r_[xb,xa[add]]; O='/home/yassid/a1954_Be12_reco_fb/ana/csv/'
np.savetxt(O+'data_fb.csv',fb,delimiter=',',fmt='%.4f',header='ex,th,ke',comments=''); print('data_fb in cuts',cut(fb).sum(),w(fb[cut(fb),0]))
