import json,sys
for f in sys.argv[1:]:
    j=json.load(open(f)); c=j['comps']; n=j['names']; cont=[sum(x) for x in zip(*c[5:])]; tot=[sum(x) for x in zip(*c)]
    with open(f.replace('.json','.txt'),'w') as o:
        for i,d in enumerate(j['data']): print(j['lo']+(i+.5)*j['w'],d,tot[i],cont[i],*[c[k][i] for k in range(5)],file=o)
    print(f,'cont total',round(sum(cont),1),'in 7.1-8.3:',round(sum(v for i,v in enumerate(cont) if 7.1<j['lo']+(i+.5)*j['w']<8.3),1),'data',sum(v for i,v in enumerate(j['data']) if 7.1<j['lo']+(i+.5)*j['w']<8.3),'| 9-10.2:',round(sum(v for i,v in enumerate(cont) if 9<j['lo']+(i+.5)*j['w']<10.2),1),'data',sum(v for i,v in enumerate(j['data']) if 9<j['lo']+(i+.5)*j['w']<10.2))
