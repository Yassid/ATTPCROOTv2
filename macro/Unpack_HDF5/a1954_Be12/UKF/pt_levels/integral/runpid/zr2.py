exec(open('match_spyral.py').read().split("xo,ko,_=")[0].replace("d=d[(d[:,4]>=116.1)&(d[:,2]>0)]","d=d[d[:,2]>0]"))
x,k,d=get('s1'); P=[]
for q,w,e in zip(k,x,d):
    if q in S:
        b=min(S[q],key=lambda s:abs(s[0]/w[2]-1)+abs(s[1]-w[1])/10)
        if abs(b[0]/w[2]-1)<.15 and abs(b[1]-w[1])<3: P.append((e[4]-116.1,1000*b[2]))
P=np.array(P); g=P[:,1]!=0; D=P[g,1]-P[g,0]; print('matched',len(P),'not railed',g.sum(),'Spyral z - GENFIT z: median %.1f, 16-84 %% %.1f..%.1f'%(np.median(D),*np.percentile(D,[16,84])))
for a,b in ((-120,0),(0,200),(200,400),(400,600),(600,800)): m=(P[g,0]>=a)&(P[g,0]<b); print(f'  GENFIT z {a}..{b}: n {m.sum()} median diff {np.median(D[m]) if m.any() else np.nan:.1f}')
r=P[~g,0]; print('railed at 0:',len(r),'GENFIT z of these: below 0',(r<0).sum(),' 0-100',((r>=0)&(r<100)).sum(),' >100',(r>=100).sum())
r=P[:,0]<0; print('GENFIT z<0 (cut away):',r.sum(),'of which Spyral at exactly 0:',(P[r,1]==0).sum(),' Spyral z>0:',(P[r,1]>0).sum()); r=P[:,0]>=600; print('GENFIT z>600:',r.sum(),'Spyral z>600',(P[:,1]>600).sum())
