"""acceptance in the adopted cuts (chi2<5, KE 10-30, theta_lab 10-42, Ex -2..14) of each simulation, relative to sim_fb; and vs theta_cm"""
import uproot,numpy as np,os,glob,sys
S=[('fb','sim_fb (baseline)'),('emb0','triton alone'),('emb','host = our tritons'),('embB','host = Spyral tritons'),('embold','our hosts, OLD finder'),('embBold','Spyral hosts, OLD finder')]
def load(s,n):
    f=f'/home/yassid/a1954_Be12_sim_{s}/ana/{n}_genfit.root'
    if not os.path.exists(f): return None
    t=uproot.open(f)['ev'].arrays(library='np'); return t,(t['fit']>=1)&(t['c2']<=5)&(t['ke']>10)&(t['ke']<30)&(t['th']>10)&(t['th']<42)
T=[('g.s.',['pt_gs']),('3.37',['pt_ex3368']),('6.0',['EX06000']),('7.4+7.5',['EX07371','EX07542']),('9-10',['EX09000','EX09560','EX10000']),('11-12',['EX11000','EX11500','EX12000'])]
R={}
print('acceptance in cuts (%), and ratio to baseline'); print(f"{'':28s}"+''.join(f'{t[0]:>16s}' for t in T))
for s,l in S:
    o=''
    for t,ns in T:
        L=[load(s,n) for n in ns]
        if any(x is None for x in L): o+=f"{'-':>16s}"; continue
        k=sum(m.sum() for _,m in L); N=sum(len(m) for _,m in L); R[s,t]=(k,N); b=R.get(('fb',t)); o+=f"  {100*k/N:5.1f} ({k/N/(b[0]/b[1]):.3f})"
    print(f'{l:28s}'+o)
for a,b,l in (('embold','emb','our hosts'),('embBold','embB','Spyral hosts')):
    if (a,'g.s.') in R: print(f'OLD/NEW {l}: '+' '.join(f"{t} {R[a,t][0]/R[b,t][0]:.3f}" for t,_ in T))
print('real data OLD/NEW in windows: g.s. 38/40 3.37 42/42 6 189/203 7.5 68/84 9.5 47/61 10.2-12 46/69; all 566/702 = 0.806')
ED=[12,20,26,32,39,46,53,61,75]
print('\nratio to baseline vs theta_cm (truth) bins',ED)
for t,ns in T:
    b=sum(np.histogram(x['thcmT'][m],ED)[0] for x,m in (load('fb',n) for n in ns))
    for s,l in S[1:4]:
        L=[load(s,n) for n in ns]
        if any(x is None for x in L): continue
        h=sum(np.histogram(x['thcmT'][m],ED)[0] for x,m in L); print(f'{t:8s} {l:24s}',' '.join(f'{v:5.2f}' if q>20 else '    -' for v,q in zip(h/np.maximum(b,1),b)))
