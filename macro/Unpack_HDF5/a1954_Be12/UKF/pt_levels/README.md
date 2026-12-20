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

## Added 2026-12-20

Main spectrum: HDBSCAN + GENFIT, corrected, theta_lab > 15 deg (or > 10), KE 10-30 MeV. The ~6, 7.5 and 9.5 MeV
peaks are separated. TC has more tritons but the valleys fill in, so it is the cross-check.

| file | what |
|---|---|
| `fit75.C`, `hi.C`, `hi2.C`, `mt95.C` | checks of the 7.5 and 9.5 MeV peaks |
| `global_fit/export_sim.C`, `gfit.py`, `explot.C` | global Ex fit: simulated state shapes plus 9Be+n, 6He+a, 8Be+2n phase space |
| `coincidence/coinc.C`, `ana.py`, `alpha.py`, `plot.C` | extra tracks in triton events |
| `coincidence/alpha_reach.py`, `vis.py` | kinematic visibility of the fragments (no energy loss, no tracking) |
| `coincidence/mklist.py`, `angles.C`, `mm.py` | directions for the missing mass |
| `spyral/` | Spyral 1.1.2 configuration and check, runs 216-218 |

Simulation at fixed Ex: `macro/Simulation/ATTPC/12Be_pt/ex_grid_Be12pt.sh`.

| `coincidence/mm*.py`, `mmplot.C` | first missing mass, from the Spyral-style estimate |
| `coincidence/frag_list.py`, `frag_filter.C`, `fitFrag.C`, `fragdump.C`, `mmg.py`, `mmgplot.C` | fragments refitted with GENFIT as alpha and 6He, missing mass |
| `coincidence/is10be.py`, `twoplot.C` | two-body test of the 10Be hypothesis |
| `coincidence/three*.py`, `evd.C`, `ev3.C` | events with three or more tracks, event displays |
| `global_fit/kin.C` | triton energy against angle with the line of each state |

Status of the coincidences (TC tritons, all 75 runs): 118 triton events have a forward heavy track from the same vertex.
- Triton above 30 MeV: mostly 10Be recoils. 43 of 53 balance the triton transverse momentum with Z = 4.
- Triton at 10-30 MeV: 56 events that are not 10Be (angle 12 deg measured, 3 deg predicted) and not 9Be+n.
  An alpha from 6He+alpha fits the kinematics but is not proven.
- dE/dx does not separate He from Be here. The 10Be recoils have the same value as the other fragments.
- No event with both fragments was found. The missing-mass scale drifts with Ex, so 6He g.s. and 2+ are not separated.
- No alpha branching ratio or limit should be taken from this. Only 2 events fall at 7-8 MeV and 1 at 9-10 MeV.

`AtGenfitter` seeds the momentum with |q| = e. `frag_filter.C` doubles the track radius so that Z = 2 starts correctly.

Global fit (preliminary, HDBSCAN + GENFIT, theta > 15 deg, KE 10-30 MeV, Ex up to 12 MeV, `global_fit/jobs2.txt`):

| state | Ex (MeV) | counts | 2 x log-likelihood gain |
|---|---|---|---|
| 7.5 | 7.82(12) | 74(36) | 42 |
| 9.5 | 9.58(12) | 43(18) | 13 |

- The yield errors include the trade-off between the 9Be+n and 6He+alpha phase spaces. With 9Be+n alone: 62(11) and 35(11).
- Stopping the fit at 10.5 MeV lets phase space rise under the 9.5 MeV peak and lowers its gain to 6.
- The simulated shapes exist up to 10 MeV. Above that the 10 MeV shape is shifted until the grid is finished.
- TC + GENFIT and HDBSCAN + UKF put the 9.5 MeV peak at the edge of its allowed range (9.1 MeV), gains 8 and 2.5.
- The four finder and fitter combinations use the same 75 runs. They are cross-checks, not separate data sets.

`global_fit/trk.C` + `chains.py` compare the four chains. Simulated resolution at 9.56 MeV: GENFIT 0.16-0.17 MeV, UKF 0.33-0.34 MeV.
HDBSCAN and TC have the same simulated resolution. Their difference is a systematic uncertainty on the 9.5 MeV yield.
`j2t.py` + `gfplot.C`, `gfplot12.C` draw the fits.

Pending: significance of the 9.5 MeV peak from simulated spectra, the grid above 10 MeV, Spyral.
The scripts read and write under `~/a1954_Be12_*` (paths are hard-coded).
