#!/usr/bin/env python3
"""Is the trigger set by (KE, theta_lab) alone, independent of the state?  Runs 37-133.
(1) recorded: fraction of pulses with s/t < 1.2 (pile-up at threshold) in KE x theta_lab cells, split g.s. (|Ex|<1) vs
    excited (Ex>=1); if the cells agree across states, the state does not matter.
(2) beam (downscaled-IC) sample, all states pooled: fired / all in theta_lab bands x KE bands. NOTHING APPLIED."""
import numpy as np
X = np.load('../trig/joined.npy'); run, ev, ke, thl, thc, ex, vz, amp, w = X.T; B = np.load('../trig/resp/rawjoin.npy')
bl = np.where((B[:, 1] > 2150) & (B[:, 1] < 2320), B[:, 1], np.nan); x = (B[:, 0] - bl) / (2718 - bl)
R = (run >= 37) & (run <= 133) & (run != 39) & (ex > -1) & (ex < 12); rec = R & ((w == 1) | (w == 3)) & (x >= 1); ds = R & ((w == 2) | (w == 3))
KB = [(1, 2), (2, 3), (3, 4), (4, 6)]; TB = [(30, 45), (45, 55), (55, 65), (65, 72), (72, 78), (78, 90)]
print('# (1) recorded frac s/t<1.2 [N]  g.s. | excited   per KE (rows) x theta_lab (cols)')
print('KE      ' + ''.join(f'{a:>8}-{b:<2}            ' for a, b in TB))
for ka, kb in KB:
    row = f'{ka}-{kb} MeV '
    for ta, tb in TB:
        c = rec & (ke >= ka) & (ke < kb) & (thl >= ta) & (thl < tb); g = c & (np.abs(ex) < 1); e = c & (ex >= 1)
        f = lambda m: f'{np.mean(x[m] < 1.2):.2f}[{m.sum():5d}]' if m.sum() >= 15 else '    -      '
        row += f'{f(g)}|{f(e)}  '
    print(row)
print('\n# (2) beam sample, all states, fired / all')
print('KE      ' + ''.join(f'{a:>6}-{b:<4}' for a, b in TB))
for ka, kb in KB + [(6, 20)]:
    row = f'{ka}-{kb} MeV '
    for ta, tb in TB:
        m = ds & (ke >= ka) & (ke < kb) & (thl >= ta) & (thl < tb); row += f'{(m & (w==3)).sum():3d}/{m.sum():<3d}    '
    print(row)
print('\n# (2b) beam sample pooled over KE 1-4: fired/all by theta_lab, g.s. vs excited')
for ta, tb in TB:
    m = ds & (ke >= 1) & (ke < 4) & (thl >= ta) & (thl < tb); g = m & (np.abs(ex) < 1); e = m & (ex >= 1)
    print(f'thlab {ta}-{tb}: g.s. {(g&(w==3)).sum()}/{g.sum()}   excited {(e&(w==3)).sum()}/{e.sum()}')
