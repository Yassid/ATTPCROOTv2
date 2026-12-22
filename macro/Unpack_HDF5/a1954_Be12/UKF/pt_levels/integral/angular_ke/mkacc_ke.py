"""Simulated accepted reactions (truth theta_cm, reco theta_lab, reco KE) for the DWBA shape weights of angfit_int.py.
Same selection as the global-fit templates (export.py): fit converged, chi2/ndf <= 5, plus KE 10-30 and theta_lab 10-42."""
import uproot, os, numpy as np
KLO = float(os.environ.get("KLO", 10))
D='/home/yassid/a1954_Be12_sim_int/ana_v2/'
for tag,f in (('gs','pt_gs'),('ex3368','pt_ex3368'),('EX07371','EX07371'),('EX07542','EX07542'),('EX09560','EX09560')):
    t=uproot.open(D+f+'_genfit.root')['ev'].arrays(['thcmT','fit','c2','ke','th'],library='np')
    m=(t['fit']>=1)&(t['c2']<=5)&(t['ke']>KLO)&(t['ke']<30)&(t['th']>10)&(t['th']<42)
    np.savetxt(f'acc/acc_{tag}_hdb.txt',np.c_[t['thcmT'][m],t['th'][m],t['ke'][m]],fmt='%.3f'); print(tag,m.sum())
