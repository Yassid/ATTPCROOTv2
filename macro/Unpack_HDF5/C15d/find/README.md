# FIND (truncated-spiral) test on the C15d integral-plane fits (2026-12-22)

Deuteron chi2/ndf (430,941 mfi fits, FIND off): p50 0.124, p60 0.30, p75 1.90, p90 7.4 (`chi2dist_find.C`).
`run_find_test.sh` + `run_find_test_b.sh`: runs 20/50/70/100/120, FIND c2Max 0.2 and 1.0, ladder 95->10 step 5 mode 0, reusing the gated inputs.
`cmp_find.C(chi2)`: Ex with the user's saved explorer parameters (Ebeam 191.25, kc 3913/-1.5, ebz 11/500, KE 0.5-18, IC [1074,1201] npulse 1).

| runs 50/70/100/120 | N chi2<0.2 | g.s. mu | FWHM | N chi2<5 | FWHM |
|---|---|---|---|---|---|
| no FIND | 8,903 | +0.029 | 0.972 | 14,839 | 0.933 |
| FIND 1.0 | 10,631 | +0.020 | 0.994 | 17,093 | 0.979 |
| FIND 0.2 | 17,131 | +0.006 | 1.043 | 17,317 | 1.043 |

- **FIND does not move the g.s.**: the old -0.45 MeV offset was the missing kc/ebz corrections, not a KE bias. Ebeam 191.25 stands.
- FIND c2Max 1.0: +15 % tracks, +5 % FWHM. theta_lab 40-55 FWHM 1.18 in every version.
- chi2 < 0.2 keeps 60 % of the chi2 < 5 sample with no resolution gain (and a run-dependent efficiency, see ../norm/).
- `run_find_full.sh`: full FIND c2Max 1.0 pass -> `~/Data/C15d_fit_mfi_find10`.
