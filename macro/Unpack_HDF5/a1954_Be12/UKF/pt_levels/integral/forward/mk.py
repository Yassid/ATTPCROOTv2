"""angfit_bw.py -> angfit_fwd.py: bins from 5 deg cm, cuts from the environment (KLO, THLO), forward bins (< 20 deg) use the dedicated 2-26 deg simulation, shared positions fixed to the adopted fit when FIXPOS=1"""
import re
s=open('../ang_bw/angfit_bw.py').read()
def r(a,b,n=1): global s; assert s.count(a)==n,(a,s.count(a)); s=s.replace(a,b)
r("ED = np.array([12, 20, 26, 32, 39, 46, 53, 61, 75.])","ED = np.array([5, 10, 15, 20, 26, 32, 39, 46, 53, 61, 75.]); import os; KLO = float(os.environ.get('KLO', 6)); THLO = float(os.environ.get('THLO', 6)); NFW = 3")
r("(d[:,1] > 10)&(d[:,1] < 42)&(d[:,2] > 10)","(d[:,1] > THLO)&(d[:,1] < 42)&(d[:,2] > KLO)")
a=s.index("S = {}\n"); b=s.index("x, b = load(")
s=s[:a]+'''def lds(tag): return {int(re.search(r"sim_(\\d+)_", f)[1])/1000: (*load(f, 2), float(open(f).readline().split()[-1])) for f in sorted(glob.glob(f"csv/sim_*_{tag}.csv"))}
SF, SE = lds("fwd"), lds(sc); assert set(SF) == set(SE), (set(SF)^set(SE)); SS = [SF if i < NFW else SE for i in range(NBI)]
'''+s[b:]
r("G = np.array(sorted(e for e in S if e >= 5.9))","G = np.array(sorted(e for e in SE if e >= 5.9))")
h=s.index("G = np.array(sorted("); s=s[:h]+re.sub(r"\bS\b(?=[\[ \)])","SS[i]",s[h:])
r('q = np.loadtxt(f"acc/acc_','q = lacc(f"acc/acc_')
r("SP = {}\n",'''SP = {}
def lacc(f):       # forward bins: accepted events of the forward simulation, other bins: baseline embedding
    a, b = np.loadtxt(f), np.loadtxt(f.replace("acc/acc_", "acc/fwd_")); k = lambda q: (q[:,1] > THLO)&(q[:,2] > KLO)&(q[:,1] < 42)&(q[:,2] < 30); a, b = a[k(a)], b[k(b)]; c = lambda q: np.digitize(tc(q[:,1], q[:,2]), ED)-1; return np.concatenate([b[c(b) < NFW], a[c(a) >= NFW]])
''')
r("best = min((minimize(total","FX = os.environ.get('FIXPOS', '1') == '1'\nif FX: import types; best = types.SimpleNamespace(x=np.array([6.47, 7.81, 9.66, .29]), fun=total([6.47, 7.81, 9.66, .29]))\nelse: best = min((minimize(total")
r('; sh = best.x', '\nsh = best.x')
open('angfit_fwd.py','w').write(s)
