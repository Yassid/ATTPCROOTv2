import re,sys
def rd(f): return [dict(re.findall(r'(ntrk|valid30|ingate|fitted|sqd|brho|npts) ([\d.]+)',l)) for l in open(f)]
a=rd(sys.argv[1]); b=rd(sys.argv[2]); N=V=G=F=0
for o,n in zip(a,b):
    if o['ntrk']=='1' and n['ntrk']!='1':
        N+=1; V+=int(n['valid30']); G+=int(n['ingate']); F+=int(n['fitted'])
print("split",N,"valid",V,"ingate",G,"fitted",F)
gain=sum(1 for o,n in zip(a,b) if n['fitted']=='1' and o['fitted']=='0'); loss=sum(1 for o,n in zip(a,b) if n['fitted']=='0' and o['fitted']=='1'); print("fitted gained",gain,"lost",loss)
