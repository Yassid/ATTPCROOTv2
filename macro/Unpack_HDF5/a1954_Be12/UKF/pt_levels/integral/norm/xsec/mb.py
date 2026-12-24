"""(p,t) dsigma/dOmega in mb/sr = [vertex-corrected yield / sr] / (L eff_trigger). no fit is redone.
L 135.0 /mb over 100 cm (the acceptance counts reactions over 100 cm, tracks vz >= 116 mm). eff: mean of the four pulse models (threshold 483/494, two responses), per state, flat above 26 deg;
20-26 deg: x 0.77 (eff 0.18 against 0.23). 12-20 deg not given (8 simulated tritons)."""
import numpy as np
L=135.0; E={'gs':(.26,.28,.21,.22),'3.37':(.25,.26,.20,.21),'6.0':(.24,.26,.20,.21),'7.5':(.21,.22,.17,.18),'9.5':(.19,.20,.15,.16)}; T=open('xsec_pt_mb_sr.txt','w'); T.write('# 12Be(p,t)10Be dsigma/dOmega_cm in mb/sr. stat = 68 % statistical, UL95 = 95 % upper limit, cont = range from the other templates and continuum. common scale uncertainty about 40 %, not included\n# state cm_lo cm_hi  value stat_lo stat_hi UL95 cont_lo cont_hi  trigger_eff\n')
for s,e in E.items():
    e=np.mean(e); A=[np.atleast_2d(np.loadtxt(f'{t}_ad_{s}.txt')) for t in ('int_n','intB_n','int_3')]; o=open(f'mb_ad_{s}.txt','w'); tot=np.zeros(4)
    for r in A[0]:
        if r[0]<20: print(s,'%d-%d dropped'%(r[0],r[1])); continue
        f=1/(L*e*(.77 if r[1]<=26 else 1)); o2=[a[(a[:,0]==r[0])][0,2]*f for a in A if (a[:,0]==r[0]).any()]; v=r[2:6]*f; T.write(f'{s} {r[0]:.0f} {r[1]:.0f} {v[0]:.3f} {v[1]:.3f} {v[2]:.3f} {v[3]:.3f} {min(o2):.3f} {max(o2):.3f} {1/f/L:.3f}\n'); o.write(f'{r[0]} {r[1]} {v[0]:.5f} {v[1]:.5f} {v[2]:.5f} {v[3]:.5f}\n'); om=2*np.pi*(np.cos(np.radians(r[0]))-np.cos(np.radians(r[1])))
        if r[0]>=26: tot+=[v[0]*om,((v[0]-v[1])*om)**2,((v[2]-v[0])*om)**2,om]
    print(f'{s}: eff {e:.3f}; integrated 26-75 deg {tot[0]:.2f} -{tot[1]**.5:.2f} +{tot[2]**.5:.2f} mb'); T.write(f'# {s} integrated 26-75 deg: {tot[0]:.2f} -{tot[1]**.5:.2f} +{tot[2]**.5:.2f} mb (stat)\n')
    import glob
    for c in glob.glob(f'int_n_cv_{s}_*.txt'):
        l=open(c).read().split('\n'); q=[list(map(float,x.split())) for x in l[1:] if x.strip()]; open(c.replace('int_n_','mb_'),'w').write(l[0]+'\n'+''.join(f'{x:.2f} {y/(L*e):.6f}\n' for x,y in q))
T.close()
