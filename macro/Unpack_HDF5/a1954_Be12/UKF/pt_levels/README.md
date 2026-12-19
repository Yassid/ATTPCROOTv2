# 12Be(p,t)10Be: levels on the slow branch (2026-12-19)

Selection: chi2/ndf < 5, triton KE 10-30 MeV, theta_lab 25-42 deg, all 75 runs, H2 600 torr, Ebeam 155 MeV.
The g.s., 3.368 and the 5.96-6.26 group appear as Ex peaks and as pile-ups at their maximum angles
(38.6, 33.9, 30.0 deg) with both finders (HDBSCAN, TC) and both fitters.

| file | what |
|---|---|
| `dm.C(dir, out)` | fitted tracks to an ntuple (both fitters). Needs the ATTPCROOT environment |
| `mt.C` | matches UKF and GENFIT track by track |
| `lev.C` | theta_lab and Ex spectra, data vs simulated g.s. and 3.368 |
| `fit_corr.C+O` | unbinned fit of the explorer's correction knobs at fixed Ebeam |
| `dump_pt_chi2.C`, `ridge_cmp.C` | finder comparison (median Ex vs theta) |

`mt.C`, `lev.C` and `fit_corr.C` read `mprod.root` (HDBSCAN) and `mtc.root` (TC), made by `dm.C`, from the
current directory. `lev.C` also reads the simulation in `~/a1954_Be12_pt_sim/ana`.

Best knobs (GENFIT, HDBSCAN, vz > 0): N = -8700, kethe = 35.6 MeV, KE offset 0, beam loss 9.1 MeV/m, pivot 500 mm.
Anchored in-sample on the g.s. and 3.368. The free ~6 MeV group lands at 6.22(6) MeV.
Open: the angle shift depends on vz (0.16(14) deg below 450 mm, 0.88(11) deg above), and the peak width
sits at the 0.5 MeV limit of the fit. Page: `pp/open_explorer.sh ptlev`.
