"""angfit json -> text for pang.C: <tag>_head.txt (lo hi counts shift dev p), <tag>_b<i>.txt (x data total continuum gs 3.37 6 7.5 9.5),
<tag>_ad_<state>.txt (lo hi y lo hi up95, acceptance-corrected yield / sr = y/4pi), <tag>_cv_<shape>.txt (chi2 dof, then theta and curve)."""
import json, sys, re, numpy as np
f = sys.argv[1]; tag = f.replace('.json', ''); j = json.load(open(f)); NM = ["gs", "3.37", "6.0", "7.5", "9.5"]; F = 4*np.pi
with open(tag+'_head.txt', 'w') as h:
    for i, b in enumerate(j['bins']):
        print(b['lo'], b['hi'], b['n'], b['shift'], b['dev'], b['p'], file=h); c = np.array(b['comps'])
        with open(f'{tag}_b{i}.txt', 'w') as o:
            for k in range(70): print(f"{-2+(k+.5)*.2:.4f} {b['data'][k]:.0f} {c[:,k].sum():.4f} {c[5:,k].sum():.4f} "+" ".join(f"{c[s,k]:.4f}" for s in range(5)), file=o)
for s, n in enumerate(NM):
    with open(f'{tag}_ad_{n}.txt', 'w') as o:
        for b in j['bins']:
            y, lo, hi, e, h9, na = b['y'][s]
            if na >= 15: print(b['lo'], b['hi'], f"{y/F:.4f} {lo/F:.4f} {hi/F:.4f} {h9/F:.4f}", file=o)
for k, v in j['shapes'].items():
    if not v['tag']: continue
    a = np.array([list(map(float, l.split()[:2])) for l in open(f"/home/yassid/a1954_Be12_dwba/runs/{v['tag']}/fort.202") if re.match(r"\s*[\d.]", l)])
    with open(f"{tag}_cv_{k.replace(' ', '_')}.txt", 'w') as o:
        print(f"{v['q']:.1f} {v['dof']}", file=o); [print(f"{x:.3f} {v['scale']*y/F:.5f}", file=o) for x, y in a]
    print(f"{k:14s} chi2 {v['q']:5.1f} / {v['dof']}")
