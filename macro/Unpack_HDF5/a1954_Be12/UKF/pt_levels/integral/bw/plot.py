import json
for t,f in (('new','R_known.json'),('old','R_nobw.json')):
    j=json.load(open(f)); c=j['comps']; nm=j['names']; print(nm)
    with open(f'plot_{t}.txt','w') as o:
        for i,d in enumerate(j['data']): print(j['lo']+(i+.5)*j['w'],d,sum(x[i] for x in c),sum(x[i] for x in c[5:]),*[c[k][i] for k in range(5)],file=o)
import pen,numpy as np   # line shapes in true Ex, unit area
e=np.arange(7,13,.01)
with open('shapes.txt','w') as o:
    G=lambda g,l:g*pen.P('n',l,e)/pen.P('n',l,9.56)
    A=.118*pen.P('n',1,e)/pen.P('n',1,9.56)+.023*pen.P('a',2,e)/pen.P('a',2,9.56); f=A/((e-9.56)**2+A*A/4); f/=f.sum()*.01
    r=np.array([(f*np.exp(-.5*((x-e)/.38)**2)).sum()*.01/.38/2.5066 for x in e]); n=np.exp(-.5*((e-9.56)/.38)**2)/.38/2.5066
    for q in zip(e,f,r,n): print(*q,file=o)
