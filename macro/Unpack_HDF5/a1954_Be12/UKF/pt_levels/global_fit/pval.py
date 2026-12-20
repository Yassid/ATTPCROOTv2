import glob, re, math
from statistics import NormalDist
for n in ("hdb_ctrl_","hdb_circ_","hdb_ctrl3ps_","hdb_circ3ps_"):
    t=[]; q=None
    for f in sorted(glob.glob(f"toys/{n}*.txt")):
        s=open(f).read(); t+=[float(x) for x in re.findall(r"TOY 9.5 (\S+)",s)]
        m=re.search(r"without 9.5: q = (\S+)",s); q=float(m[1]) if m else q
    if q is None: q=10.4     # fin_ctrl_3ps12.log, until the first file is complete
    k=sum(x>=q for x in t); p=(k+.5)/(len(t)+1); e=math.sqrt(max(k,1))/len(t)
    print(f"{n:13s} toys {len(t)} q_data {q} exceed {k}  p = {k/len(t):.4f} +- {e:.4f}  ({NormalDist().inv_cdf(1-p):.1f} sigma one-sided)  negative q (bad fits): {sum(x<-.1 for x in t)}  asymptotic p {math.exp(-q/2):.4f}")
