"""(p,t) in mb/sr from 10 deg: mb.py with the forward-simulation trigger efficiencies below 26 deg (efff.py). points: trigger efficiency > 0.10, its error added in quadrature below 26 deg.
lower limits: efficiency too small to convert, the plateau efficiency is used. 10-15 deg = KE > 6, lab > 6 test points x vertex factor"""
import numpy as np
L=135.0; P={'gs':.2425,'3.37':.23,'6.0':.2275,'7.5':.195,'9.5':.175}
F={('6.0',20):(.239,.046),('7.5',20):(.206,.041),('9.5',20):(.133,.032),('6.0',12):(.118,.035),('7.5',12):(.055,.021),('9.5',12):(.016,.011)}  # eff, error (fit, model, simulation)
X={'3.37':1.20,'6.0':1.25}
T=open('xsec_pt_mb_sr_10deg.txt','w'); T.write('# 12Be(p,t)10Be dsigma/dOmega_cm (mb/sr). kind: point = 68 % errors (below 26 deg with the trigger-efficiency error), low = lower limit with the plateau trigger efficiency, its lo/hi are statistical. common scale uncertainty about 40 % not included\n# state cm_lo cm_hi value lo hi UL95 trigger_eff kind\n')
for s,p in P.items():
    a=np.atleast_2d(np.loadtxt(f'int_n_ad_{s}.txt')); o=open(f'mbt_{s}.txt','w')
    def put(r,e,de,kind,z=1):
        f=z/(L*e); v,l,h,u=[x*f for x in r[2:6]]; 
        if kind=='point' and v>0: l,h=v-np.hypot(v-l,v*de/e),v+np.hypot(h-v,v*de/(e-de) if e>de else 0)
        o.write(f'{r[0]} {r[1]} {v:.5f} {max(l,0):.5f} {h:.5f} {u:.5f} {0 if kind=="point" else 1}\n'); T.write(f'{s} {r[0]:.0f} {r[1]:.0f} {v:.3f} {max(l,0):.3f} {h:.3f} {u:.3f} {e:.3f} {kind}\n'); print(s,'%d-%d %s %.2f (%.2f-%.2f) UL %.2f'%(r[0],r[1],kind,v,l,h,u)) if r[0]<26 else None
    if s in X: q=np.loadtxt(f'../ang_bw/extra_{s}.txt'); put([*q[:5],q[4]],p,0,'low',X[s])
    for r in a:
        if r[0]>=26: put(r,p,0,'point')
        else: e,de=F[(s,int(r[0]))]; put(r,e,de,'point') if e>.10 else put(r,p,0,'low')
