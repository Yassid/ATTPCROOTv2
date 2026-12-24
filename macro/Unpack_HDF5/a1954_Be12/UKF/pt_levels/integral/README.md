# 12Be(p,t) on the TRACE-INTEGRAL reconstruction (2026-12-20/21)

Working copies live in `~/a1954_Be12_reco_int` (data), `~/a1954_Be12_sim_int` (simulation), `~/spyral_be12/overnight` (Spyral).

## Adopted selection
IC 500-800 with one IC pulse, triton gate `triton_12Be_int.json` drawn on the integral PID plane (line scale 0.86),
theta_lab 10-42 (corrected), KE_t 10-30 MeV, chi2/ndf < 5, vz >= 116.1 mm in the per-run zPad frame (= old vz >= 0),
Ebeam(vz) = 155 - 9.1 (vz - 616.1)/1000, theta correction a 0.65, b -0.041.

## Chain
- `mkpid_mult.sh` + `mk_mult.C`: PID points with track multiplicity for the gate drawer (`open_gate_int.sh`, `../../pid/gate_draw_Be12.C`).
- `fit_int.sh`: gate + GENFIT (+UKF) per run, sets t (triton gate) and he (helium-side gate `triton_12Be_int_wide.json`).
- `ana/run_ana.sh`: ntuples (`dm.C`), Ex csv (`mkcsv.py`), global fits (`gfit3.py`, `--bg` = helium-side shape), plots, `toys.sh`.
- `sim/`: simulation templates through the same integral gate (float-tau PSA, sim-to-data integral scale from `calib.py`).
- `edge/`: test of the gate's lower edge with two strips below it (0.88 and 0.83 of the triton line).
- `spyral/`: Spyral 1.1.2 solver on all runs, provisional gate from matched GENFIT tritons, Ex comparison, `trace_lost.C`.

## Results (old templates, theta > 10, KE 10-30)
7.5 MeV: Ex 7.76(8), q 52.2, solid. 9.5 MeV: Ex 9.77(17), q 7.8, a HINT (toys at theta > 15: 1.8 sigma).
KE > 5 adds 74 counts, about two thirds flat background, so KE 10 stays.
Spyral vs GENFIT (runs 216-218): the excess is mostly the wide provisional gate (tracks between the d and t bands in both
codes). About 20 % are an ATTPCROOT clustering loss, spread over Ex.

## Results (new simulation templates through the integral gate, theta > 10, KE 10-30), 2026-12-21
- 7.5 MeV: Ex 7.75(7), q 47.0.
- 9.5 MeV: Ex 9.75(14), q 9.5, toys 4/600 (p 0.007, 2.5 sigma). With the position fixed at 9.56 (`ana/gfit4.py --fix95`, `ana/fix956.sh`): q 7.6, toys 5/600 (p 0.0083, 2.4 sigma). Still called a hint.
- Gate lower edge (`edge/`): the strip between 0.88 and the gate carries real tritons (peaks in place, 9.5 q 12.3 with it). The 0.83-0.88 strip is shifted by +0.5 MeV (deuterons). Edge at 0.88 is a candidate, not adopted yet.

## Run list
`runs_63.txt` is the list to use: 142-159, 162-176, 195-224. The production also holds 182 and 184-194, which have
no 12Be (zero gated tracks, 194 gives 4) and do not change the fits.

## Finder tests (`finder/`, runs 216-218, Spyral comparison)
Each script re-reconstructs runs 216-218 with one finder change, then gate + GENFIT with the production calls, `evmap.C`
(fitted triton -> event) and `trace.C` (what ATTPCROOT did with each of the 209 Spyral (p,t) tracks in cuts; its input
list was written from the Spyral overnight output, path set through TRIN). `cmp_trace.py` compares two traces.
`unpackReco_Be12.C` takes the HDBSCAN join method as its last argument ("mover" default).

| test | gated events | chi2<5 fits | in adopted cuts | Spyral tracks fitted |
|---|---|---|---|---|
| production (ms 8, mcs 20, mover) | 431 | 286 | 59 | 63 / 209 |
| join overlap | 432 | 288 | 58 | 63 |
| min samples 3 | 549 | 380 | 69 | 74 |

The join method does nothing. Min samples 3 splits most single-track events (72 -> 26 of the 209), but of 47 newly
split events only 11 land in the triton gate. `noclean.sh` (ms 3 + cleaner off) and `mcs10.sh` (ms 3 + min cluster 10) running.

## Spyral notes
Runs 142 and 143 have malformed FRIB scaler datasets that stop Spyral after Pointcloud. `spyral/redo_scaler.sh` reruns
them with `PYTHONPATH=spyral/scalerpatch` (a sitecustomize that skips malformed scaler events, needed because the
driver uses the spawn start method).

## Angular distributions (`angular/`, 2026-12-21)
Simultaneous Ex fit in 8 theta_cm bins (12 20 26 32 39 46 53 61 75), 63-run data (`csv/data_int63.csv`, identical
to all 75 runs in the cuts: 473 = 473), new simulation templates, theta_lab 10-42, KE 10-30. `run_ang.sh` runs
`angfit_int.py` (copy of the amplitude-gate `../angular/angfit10.py`, paths only) with 9Be+n and with the three phase
spaces, `j2ang.py` writes text, `pang.C` draws (log scale). Yield / sr is acceptance corrected, NOT absolute.
Acceptance for the DWBA shape weights from `mkacc.py`. Shape chi2 (9Be+n, 3 phase spaces nearly identical):
- g.s.: L = 0 0.8 / 5 (isotropic 5.6).
- 3.37: 2+ 6.2 / 5 (isotropic 13.7).
- 7.5: 2+ 30.6 / 7, 3- 13.9 / 7, isotropic 7.0 / 7. Yield at 26-39 and 53-75, the 2+ shape fails.
- 9.5: 2+ 6.3 / 7, isotropic 6.2 / 7. Yield concentrated at 20-26 (10 counts), limits or about 10 / sr elsewhere.
The 12-20 bin has only 9 counts (edge of KE > 10).

## ADOPTED 2026-12-22: v2 triton gate on the min samples 8 production
`triton_12Be_int_v2.json` (Yassid, from the suggestion): lower edge at 0.88 of the triton line (x 0.86) for Brho <= 1.0 Tm,
straight join to the old edge at 1.1-1.27, unchanged above. Why: the 0.88 strip carries tritons at KE 10-18 (6 MeV peak
23 of 47 counts at KE 10-13) and only continuum at KE 18-30. `v2/regate.sh` regates both productions and both simulations.
Fits (`v2/fits/`, new templates through the v2 gate, theta 10-42, KE 10-30):
- min samples 8: 512 counts (old gate 420). 7.5 Ex 7.76 q 52.8. 9.5 Ex 9.73(16) q 9.7, toys 3/600 p 0.005 = 2.6 sigma,
  fixed 9.56 q 8.6, He-side background q 7.5, KE 16-30 q 3.7.
- min samples 3: 553 counts, 7.5 q 40.4, 9.5 q 2.7 (0.9 sigma).
Min samples 3 (`ms3/`, full production): peaks unchanged, +25 tracks at Ex 10-12 (continuum), 9.5 window 43 -> 38 with
about 20 % of the tracks changing (`v2/cmp95.py`). Kept as a systematic. The 9.5 stays a HINT: it depends on the finder.
Spyral (`spyral/band.py`): its excess is mostly deuterons from the provisional wide gate. The real part is the low-KE tritons
below the old gate edge, which the v2 gate recovers.

Angular distributions with the v2 gate (`angular_v2/`, shape chi2 with 9Be+n):
- g.s. L = 0 1.5 / 5 (isotropic 7.8). 3.37 2+ 4.7 / 5 (isotropic 17.2).
- 7.5: 2+ 26.2 / 7, 3- 10.4 / 7, isotropic 6.2 / 7. Not a 2+.
- 9.5: 2+ 7.2 / 7, isotropic 7.8 / 7, not constrained. Its yield sits at 20-26 deg (12 counts).
Global-fit figure with the v2 gate: `v2/global_fit_v2.png` from `v2/gfplot_v2.C` (text files from the fit jsons: x, data,
total, non-state sum, then g.s., 3.37, 6, 7.5, 9.5).

## Peak energies and the energy scale (2026-12-22)
Adopted fit (v2 gate, theta 10-42, KE 10-30): ~6 at 6.38(4), 7.5 at 7.76(8), 9.5 at 9.73(16) MeV, all 0.1-0.2 MeV above the
nearest known levels. `v2/gfit5.py` adds a linear Ex scale fixed by the g.s. and 3.37: slope +5.7(2.9) % (KE 16-30: +8.5(3.9) %),
corrected 6.19(14), 7.49(18), 9.37(26). Two anchors only, so NOT adopted. Quote the fitted energies with a scale systematic
of about 0.2-0.4 MeV above 6 MeV (Yassid, 2026-12-22).

## Spyral with Yassid's gate (2026-12-22, `spyral/gate/`)
Gate `spyral/gate/triton_pt.json` drawn in `triton_gate_12Be.ipynb` on the 63 runs. InterpSolver on all runs, same cuts as
GENFIT (theta_lab 10-42, KE 10-30, vz >= 116.1 with Spyral vertex_z + 173.9 mm). Fit with the GENFIT v2 templates + free
extra width (approximate for Spyral): 786 counts (GENFIT 512), extra sigma 0.51 (0.31). g.s. 54, 3.37 67, ~6 250 at 6.16(8),
7.5 139 at 7.71(16) q 46.4, 9.5 73 at 9.79(19) q 12.7, toys 0/600 (largest toy q 9.2): p < 0.0017, above 2.9 sigma.
Track match (`match.py`): about 2/3 of the GENFIT tracks have a Spyral partner, Ex(Spyral) - Ex(GENFIT) = -0.11 MeV at every
Ex (no theta correction on the Spyral side). Spyral-only tracks (588, disjoint from GENFIT): g.s. 26 and 3.37 36 counts, so
GENFIT misses real tritons. Their 9.5 alone is weak (q 3.3), resolution worse (extra sigma 0.60).

## Lower KE cut (`angular_ke/`, KE > 6 and 8)
Global fit KE > 6: 610 counts, flat background 135 (31 at KE > 10), peaks and 7.5/9.5 q unchanged. Angular: 3.37 is 2+ down
to 12-20 deg cm (2+ 6.9 / 7, isotropic 32.2). g.s. reaches 12-26 deg but shows no L = 0 minimum near 22 deg (L0 12.7 / 7,
isotropic 11.7). Those g.s. points sit on a large flat background at the acceptance edge: inconclusive.

## Where GENFIT loses tritons (2026-12-22, `spyral/lost/`)
The 596 Spyral-only tracks (in cuts, no GENFIT v2 partner) were traced through the ATTPCROOT chain (`trace.C`, `classify.py`, output `classify.out`).
85 are common tracks whose vertex differs by about 21 mm (the 20 mm match was too tight). Losses: finder 322 (136 events whose only
HDBSCAN track fails the estimator, 58 tritons merged with the beam into a track near 0 deg, 128 other), v2 PID gate 113 (just outside,
sqd 18.0 at Brho 1.12), IC 28, fit 8.
Spyral railing: 212 of the 942 Spyral tracks in cuts have vertex_z == 0 exactly (solver boundary). Their Ex is unreliable and they are
mostly continuum. Without them (`SPYOK_th10.log`, `global_fit_spyral_railed.png`): 615 counts, extra sigma 0.39, g.s. 48, 3.37 48,
~6 at 6.21(4), 7.5 at 7.76(8) q 71.6, 9.5 51 counts at 9.75(14) q 13.6. Always drop vertex_z == 0 in Spyral.

## Finder root cause: HDBSCAN AllowSingleCluster (2026-12-22, `swap/`, `single_off/`)
Swap tests on the 322 finder-lost events (`swap/`): sklearn HDBSCAN with the ATTPCROOT parameters separates the triton in 90 % of them,
on the ATTPCROOT hits or on the Spyral cloud, so neither the point cloud nor the parameters are at fault. The C++ AtTrackFinderHDBSCAN
re-run on the dumped hits (`cppfinder*.C`) reproduces production in 97 % of events. Join and LOF changes do nothing (20 -> 25 %).
AtTrackFinderHDBSCAN has fAllowSingleCluster = true by default (sklearn and Spyral: false). Production returned ONE cluster in 241 of
the 322 lost events. SetAllowSingleCluster(false): lost events recovered 20 -> 83 % (join mover), controls 95 -> 99 %.
New last argument `hdSingle` in unpackReco_Be12.C and run_reco_Be12pt.C (default kTRUE = old behaviour).
Full re-production + simulation with it off: `single_off/prod_s1.sh`, `chain_s1.sh`, `sim_s1.sh` (launched 2026-12-22 10:01).
Trap: build/include/AtPRA.h is stale. Compiled (ACLiC) macros must put the source include dirs first, interpreted macros are fine.

## NEW BASELINE: single cluster off + fallback (adopted 2026-12-23, `fallback/`)
Data: `~/a1954_Be12_reco_s1` (single cluster off). Simulation: `~/a1954_Be12_sim_fb`. Fits and angular: `~/a1954_Be12_reco_fb`.
Single cluster off alone keeps 564 of the 566 old in-cut tritons and adds 138, but in the simulation a lone triton is left unclustered
(finder efficiency 16-24 % lower), which inflated the yields. Fallback: when it finds no cluster at all, cluster again with it on.
`AtTrackFinderHDBSCAN::SetSingleClusterFallback(true)`, default off. Last argument `hdFallback` of unpackReco_Be12.C and run_reco_Be12pt.C.
New productions: `hdSingle` kFALSE and `hdFallback` kTRUE. The data were not re-reconstructed: no old triton lies in an event without a cluster.
sim_fb was made with `fbreco.C`, which re-runs the finder on the sim_int hits (closure: single on reproduces sim_int within 3 tritons in 1500).
`fbcheck.C`: the framework option gives the same tracks as the tested rule in 7201 of 7201 events. Single on/off output is unchanged.

Fit (theta 10-42, KE 10-30, 601 counts), reactions, old baseline in brackets: g.s. 252(44) [239(43)], 3.37 220(39) [220(38)],
~6 1203(117) [1063(94)], 7.5 407(200) at 7.76 MeV, q 43.7 [347(143)], 9.5 197(90) at 9.76(16) MeV, q 7.2 [160(60)].
9.5 significance: 8 of 600 toys, 2.2 sigma [2.6]. It is a hint only (q 1.1 at KE > 16).
Angular, chi2 / dof: g.s. L = 0 1.8 / 5, 3.37 2+ 5.1 / 6, 7.5: 3- 14.8 / 7, 2+ 29.6 / 7, isotropic 5.3 / 7.
Open: simulated events are much emptier than the data, so losses in crowded events are not in the acceptance (embedding needed).
Trap: `entry` in the dm.C ntuples is the index in the gated file, not the raw event number. Match productions with `evmap.C`.

## Embedded acceptance (adopted 2026-12-23, `embed/`)
Real (p,t) event, its triton removed, simulated triton hits put in (similar vertex z and azimuth, host Ex on the same side of 6.81 MeV),
then finder, v2 gate and GENFIT of the baseline. Central value: hosts from our own fitted tritons (`~/a1954_Be12_sim_emb`, 829 hosts).
Systematic: difference to hosts tagged by Spyral (`~/a1954_Be12_sim_embB`, 861 hosts). `runemb.sh <out> <mode> <nproc> <hosts> <oldfinder>`.
Acceptance relative to sim_fb, ours / Spyral hosts: g.s. .90 / .84, 3.37 .90 / .87, 6.0 .94 / .83, 7.4-7.5 .97 / .88, 9-10 .99 / .94.
About 9 % of the tritons are merged with something else in the event. Full table: `cmp.txt`.

Reactions (fit error, host systematic): g.s. 288(50)(24), 3.37 239(42)(5), ~6 1275(125)(155), 7.5 440(211)(41), 9.5 197(88)(17).
9.5 significance: 9 of 600 toys, 2.2 sigma. Angular chi2 / dof: g.s. L = 0 0.9 / 5, 3.37 2+ 3.9 / 5, 7.5: 3- 14.8 / 7, 2+ 27.4 / 7,
isotropic 7.0 / 7. The 7.5 MeV excess at 53-75 deg cm is not caused by the finder acceptance.
Limits: hits are combined after the pulse analysis, so pulse overlap is not simulated. Hosts are events where some tracking succeeded.
The old finder loses more at high Ex in the data (old / new 0.67 at 10-12 MeV) than in the embedded events (about 0.8).
Traps: Spyral drops about 16 hits of its triton. Left in the host they form a ghost track and halve the acceptance, so remove all hits
within 10 mm. A lone triton is split in 31 % of the cases with single cluster off, but only in 1.5 % in real events.

## Efficiency measured on data, Spyral tag and GENFIT probe (2026-12-23, `tagprobe/`)
Probability that a Spyral triton (IC gate, no railed vertex, in cuts, >= 60 points) is fitted by the baseline chain:
| Ex | tags | data | plain sim | embedded, our hosts | embedded, Spyral hosts |
|---|---|---|---|---|---|
| < 6.9 | 290 | 0.731(26) | 0.870 | 0.784 | 0.723 |
| 7-8.3 | 115 | 0.530(47) | 0.865 | 0.821 | 0.736 |
| 8.5-12.5 | 159 | 0.553(39) | 0.814 | 0.824 | 0.707 |
Below 6.9 MeV the plain simulation is excluded and the embedded acceptance is confirmed within its systematic. Non-triton tags lower the data value.
Above 7 MeV the data are lower. The finder loses only 3-7 %. The difference is tags outside the v2 PID gate (23-32 %, 7-12 % at low Ex), on both
sides of it. They hardly show the ~6 MeV peak, which points to background in the Spyral sample, but a real gate loss is not excluded.
dE/dx scale of the simulation agrees with data within 1-5 % for Brho 0.8-1.45. Embedding adds a low dE/dx tail (5-8 %) that data do not have (0.4 %).

## 7.5 MeV angular distribution (2026-12-23, `embed/mix75.py`, `excess.py`)
The 53-75 deg cm excess is a clean peak. Ratio of the 7.5 to the ~6 MeV window, 26-53 -> 53-75 deg: new 0.33 -> 0.69, old 0.33 -> 0.60, Spyral 0.33 -> 0.80.
Goodness of fit from toys: 3- p = 0.02 (0.04-0.14 with other continua, below 0.01 with Spyral hosts and 9Be+n), 2+ 0 of 200, isotropic 0.4.
A 3- plus 2+ mixture prefers pure 3-. DWBA is a guide only: 3- is favoured over 2+, not proven.

## Triton gate test, v2 KEPT (2026-12-23, `gate_v3/`)
The deuteron and triton bands cross at 0.93-0.97 of the triton line (Brho 0.9-1.5), so the v2 left edge (about 0.89) is already on the deuteron side.
Two gates that differ from v2 only on the left edge (Brho 1.0-1.55) were run through data, embedding and fits:
v3s = 0.90 (smooth version of v2), v3l = 0.86 (loose).
| reactions | v2 (adopted) | v3s | v3l | v3l - v2 |
|---|---|---|---|---|
| g.s. | 288(50) | 302(51) | 307(52) | +7 % |
| 3.37 | 239(42) | 236(42) | 261(44) | +9 % |
| ~6 | 1275(125) | 1293(129) | 1334(133) | +5 % |
| 7.5 | 440(211) | 437(222) | 482(231) | +10 % |
| 9.5 | 197(88) | 206(92) | 257(106) | +30 % |
| counts in fit | 601 | 618 | 668 | +11 % |
| 9.5 toys, 600 each | 9, 2.2 sigma | 8, 2.2 sigma | 8, 2.2 sigma | |
The loose gate adds 11 % counts where the simulation predicts about 2 % more tritons, so most of the added tracks are probably deuterons.
Use v3l - v2 as the gate systematic. Run: `regate_v3.sh <gate> <tag>`, then `fits_v3.sh <tag>`.

## PID stability and losses per stage (2026-12-23, `runpid/`)
sqrt(dE/dx) falls smoothly by 2.5-4 % from run 142 to 224. Correcting it changes the v2 content from 1256 to 1255 tracks, so no correction is applied.
The 12Be IC peak is stable at 655-660 (run 212: 643). Runs 170-176 have only 0.6-0.9 % of the tracks in the 12Be IC window (beam).
Runs 162-169: 105 triton-gate tracks, 154 expected from the other runs. Global probability 0.8 %, no cause found, runs kept.
Fate of 641 Spyral tritons in our chain: found 63 %, finder 5 %, PID estimate 1 %, outside v2 21 %, bad fit 4 %, other KE or angle 6 %.
Spyral z is 59 mm smaller than GENFIT vz - 116.1 for the same tritons. Its fit cannot go below z = 0, where 22 % of its tritons are stuck.

## GLOBAL FIT, Breit-Wigner and penetrability (ADOPTED 2026-12-24, `bw/gfit6.py`)
Unbound states: Gamma(E) = Gn Pn,l(E) / Pn,l(E0) + Ga Pa,l(E) / Pa,l(E0), Breit-Wigner times the triton cm momentum, folded with the simulated
response interpolated between generated energies. `pen.py`: 9Be+n and 6He+a (Coulomb), channel radius 1.4 (A1^1/3 + A2^1/3) fm, checked against the
analytic neutron formulas and the Wronskian. Widths fixed: 7.5 6.3 keV (l = 1), 9.5 141 keV with 23 keV alpha (n l = 1, a l = 2), TUNL 2004.
| reactions | previous fit | this fit |
|---|---|---|
| g.s. | 288(50) | 288 +51 -47 |
| 3.37 | 239(42) | 238 +44 -39 |
| ~6 | 1275(125) | 1274 +104 -92 |
| 7.5 | 440(211) | 449 +102 -94 |
| 9.5 | 197(88) | 235 +123 -93 |
Errors are now profile-likelihood intervals (`--prof`). The Hessian error of 7.5 was inflated by the nearly degenerate 9Be+n and 6He+a continua.
Closure with zero widths (`--nobw`): agrees with the previous fit, 9.5 215 against 197 because of the interpolated response.
q of 9.5 MeV is 8.1 (was 8.2). The width of the 9.5 is not constrained between 0 and 1.5 MeV while its yield moves from 212 to 663, so it stays fixed.
l value, decay channel, 7.371 + 7.542 as a doublet and a 0.2 MeV energy offset move the yields by less than 10 %.
Adding 10.15 and 11.76 MeV gives q = 7.3 for 4 parameters, takes the whole continuum and rails the 9.5 position, so they are not included.

## Angular distributions with the Breit-Wigner fit (2026-12-24, `bw/angular/angfit_bw.py`)
The 7.5 and 9.5 templates of each angle bin use the line shapes of the global fit. Everything else is unchanged.
| chi2-like / dof | before | BW, 9Be+n | BW, 3 continua | BW, Spyral hosts, 9Be+n |
|---|---|---|---|---|
| g.s. L = 0 | 0.9 / 5 | 1.0 | 0.9 | 1.1 |
| 3.37 2+ | 3.9 / 5 | 3.9 | 3.9 | 3.1 |
| 7.5 3- | 14.8 / 7 | 14.2 | 9.7 | 17.2 |
| 7.5 2+ | 27.4 / 7 | 27.3 | 23.7 | 29.4 |
| 7.5 isotropic | 7.0 / 7 | 6.1 | 4.3 | 8.1 |
| 9.5 2+ | 9.7 / 7 | 9.1 | 7.3 | 8.0 |
The points move by much less than their errors, so the conclusions stay: g.s. L = 0, 3.37 2+, 7.5 prefers 3- to 2+ but the 53-75 deg excess remains.
The 9.5 yield sits mostly below 26 deg cm (148 and 78 per sr), where the acceptance is smallest.
Toys with the Breit-Wigner fit (`bw/angular/toys_summary.txt`): 9.5 MeV 13 of 600 at or above q = 8.1, p = 0.022(6), 2.0 sigma.
7.5 MeV shapes, 200 toys each (9Be+n continuum): 3- p = 0.035, 2+ 0 of 200, isotropic p = 0.51.

## The 7.5 MeV excess at 53-75 deg cm (2026-12-24, `exc75/`)
Fitted 7.5 counts at 53-75 deg: 34. Best 3- curve 16, best 2+ curve 5. The excess over 3- is about 18(8) counts, about 2 sigma, and the full 3- fit has p = 0.035.
Compared with the ~6 MeV window, the ratio (53-75) / (26-53) is 2.1(6) in GENFIT and 2.2(6) in Spyral. An isotropic state would give 1.3-1.5
from acceptance alone, so without a DWBA curve there is no significant excess.
Checked and not the cause:
- deuterons: 12Be(p,d)11Be taken as tritons crosses 7-8.4 MeV at 55-70 deg, but the ratio stays at 2.0 for any cut away from the deuteron band
- other channels: (p,p) and (p,a) loci do not cross this region
- Ex stays constant versus KE, vertex and lab angle. PID, multiplicity, points and runs are like the ~6 MeV events
- DWBA: 11 optical-potential, form-factor and coupling variants of 3- give 13.8-15.0 / 7
Partly open: P(Spyral triton fitted) for Ex 7-8.3 is 0.44(10) at 26-39 deg against 0.76 simulated, but close to the simulation below 6.9 MeV.
Using these factors gives 11.6-12.1 / 7 for 3- (14.2 without) and 25.5-26.8 for 2+.

## Forward angles, theta_cm 5-20 deg (2026-12-24, `forward/`). TEST, NOT ADOPTED
Cuts KE_t > 6 and theta_lab > 6 (adopted: 10 and 10). Dedicated simulation at theta_cm 2-26 deg, 17 Ex, about 780 reactions each (`fwd_sim.sh`),
embedded and gated like the baseline. Positions and extra width fixed to the adopted fit.
| theta_cm | g.s. | 3.37 | ~6 | 7.5 | 9.5 |
|---|---|---|---|---|---|
| 5-10 | no acceptance | 7.9 (+4.2 -3.5) | 12.2 (+5.2 -4.4) | 0 | 0.5 |
| 10-15 | no acceptance | 9.2 (+5.3 -4.6) | 11.6 (+5.1 -4.3) | 0 (+1.5) | 0 (+5.2) |
| 15-20 | 7.8 (+4.9 -4.2) | 3.8 (+3.9 -2.9) | 15.6 (+5.9 -5.9) | 0.8 (+3.8 -0.8) | 4.3 (+4.7 -4.1) |
- 5-10 deg: no resolved peaks, the fit puts no background there, yields should be read as upper limits.
- The 7.5 counts expected at 10-15 deg are 1.7 (3-) and 2.4 (2+), so this bin cannot separate them. chi2: 3- 14.6 / 9, 2+ 29.6 / 9.
- 3.37 2+ goes from 3.9 / 5 to 16.0 / 9, g.s. L = 0 from 1.0 / 5 to 9.9 / 7. The added points scatter around the curves.
- Spyral tritons below 15 deg cm are almost flat in Ex (`tagfwd.py`), so they do not test the efficiency there.

## Final angular distributions (2026-12-24, `bw/angular/angdist_final.png`, `pang_final.C`)
Adopted cuts unchanged (KE_t 10-30, theta_lab 10-42). The 10-15 deg cm point from KE_t > 6, theta_lab > 6 is added for 3.37 and ~6 only.
It is an open marker and does not enter the curve fits. Yield per sr, statistical error, then range with other cuts and continua.
| state | 10-15 deg cm | other cuts | adopted 2+ curve |
|---|---|---|---|
| 3.37 | 175 (89-276) | 94-197 | 92 |
| ~6 | 199 (126-287) | 138-236 | |
The ~6 extra point overlaps in angle with the adopted 12-20 deg point (145, 95-208). The adopted cuts keep no ~6 counts below 15 deg.

## Absolute normalization (2026-12-24, `norm/`)
**DO NOT USE the mb/sr table and figure of this section. They are too low by a large factor, see the next section.** The beam count and L are valid.

L = 135.0 /mb from the DAQ scalers, 63 runs. The 12Be fraction comes from the downscaled IC triggers (coincidence bit 2 or 3), an unbiased beam sample,
with the same IC condition as the data gate (500-800, one pulse). Live time and pile-up are therefore included.
- 31761 gated 12Be in recorded beam triggers, times ic_sca / ic_ds per run (1081 on average) = 3.41e7 12Be. Runs 142, 143 have no scalers and use the average.
- H2 at 600 torr, 293 K, 100 cm (the simulated vertex range): 3.955e21 H/cm2.
- Scale uncertainty: if the hardware downscale is exactly 1000, L = 126 (-7 %). Pressure and temperature errors are not included.
- NOT included: mesh-trigger efficiency for tritons, and the finding efficiency (tag and probe 0.73 data, 0.78 simulation below 6.9 MeV, larger gap above 7 MeV).
  Both can only make the quoted cross sections too low. No (p,p) elastic cross-check has been done yet.
Data / DWBA for a unit pair amplitude: g.s. 0.25, 3.37 0.25, 7.5 (3-) 0.34, 9.5 0.20 (p pair). These are not spectroscopic factors.

## (p,p) elastic check: the mesh trigger loses most tritons (2026-12-24, `norm/elastic/`)
**Efficiency numbers and the elastic conclusion of this section are superseded by the next section, "Mesh trigger threshold and efficiency".**

1. Vertex cut. The data keep vz >= 116.1 mm, the simulated acceptance counted all vertices. With the cut in both, the DWBA scales go up by
   14 % (g.s.), 16 % (3.37), 19 % (7.5, 3-), 29 % (7.5, 2+), 21 % (9.5). chi2: g.s. 0.9 / 5, 3.37 4.1 / 5, 7.5 3- 16.8 / 7, 2+ 28.2 / 7.
   The adopted angular and global yields above do NOT have this correction yet.
2. Mesh trigger. Beam-only downscaled triggers contain tracks the mesh did not fire on. Their recorded mesh pulse is always below about 500 ADC, the
   threshold seen in the mesh triggers (`mesh.py`), so the loss is real. Efficiency for a 12Be beam = recorded / (recorded + 1081 x missed):
   elastic protons 0.49 (0.42-0.55), 18 missed. Triton gate, KE 10-30: 0.14 (0.09-0.21), 6 missed.
3. Elastic, 45 runs, not corrected for the trigger: 244 mb/sr at 28-32 deg against 217-307 for five global potentials, 70 against 92-134 at 36-40 deg.
   Corrected by the average 0.49 it is above the potentials (about 1.6-2.3 at 28-32 deg), so the scale is not validated yet.
4. The loss depends on the vertex position for protons. Any dependence on angle or energy for tritons would also change the angular distributions.
5. Runs 142 and 212: the FRIB (IC) and GET event numbers are shifted by 10 and 6 events, so the IC gate is wrong there. To be fixed.
Next: a mesh pulse model from the hits, calibrated on the recorded mesh traces, applied to the embedded simulation.

## Mesh trigger threshold and efficiency (2026-12-24, `norm/mesh/`)
1. Threshold. The recorded mesh pulse has a sharp trigger edge. IC-triggered events give 50 % at 483 ADC, width 32, and 317 of 323 events fire above 550.
   The edge of the mesh-triggered pulses, run by run, gives 494 ADC with a common width. It is constant over the 63 runs: slope -0.02 +- 0.03 ADC per run,
   blocks of runs 491 to 497. Run 170 gave 462 in the first sample and 485 +- 6 in independent events, so it is a fluctuation.
2. Triton efficiency. The mesh pulse is predicted from the pad charge and its arrival time (linear response learned from recorded waveforms), with scale and
   spread fitted to recorded and missed tritons. Result for the adopted cuts: 0.22 to 0.24 with the threshold at 483 and 0.18 to 0.19 at 494, statistical
   error about 0.05. It is flat within the errors from 26 to 75 deg cm and lower below 26 deg, where the simulated statistics are small.
   Direct count: 5 missed tritons x 1081 against 1018 recorded, 0.16 (0.08-0.32 at 90 %). Total charge alone is not enough, it gave 0.45 to 0.48.
3. Simulation. The digitization needs the GET saturation (3660 ADC above baseline) and a beam hole of 20 mm, otherwise the 10Be charge is about 2 times too high
   at large angles. This was run as a separate copy (`run_reco_sat.C`, `sat.sh`). The adopted templates do not have it.
4. Elastic without the mesh (`direct.py`). Beam and protons are both counted in the IC-triggered events, so the mesh and the downscale factor cancel.
   24-40 deg cm: 21 protons, 297 (233-377) mb/sr, ratio to the median of five potentials 1.28 (1.00-1.62). 20-40 deg: 32 protons, ratio 1.44 (1.19-1.75).
   The luminosity is supported at the level of about 30 %. The pulse-corrected elastic is 1.2 to 1.9 above the potentials at 24-40 deg and 4 to 5 above at 40-52 deg.
5. Not done: saturated templates in the fits, IC and GET event shift of runs 142 and 212.
   Recorded tritons with pulses near 1800 ADC (at least 10 %) are not reproduced by the simulation.

## (p,t) cross sections in mb/sr (2026-12-24, `norm/xsec/`)
Vertex-corrected yields (`int_n`) divided by L = 135 /mb and the mesh trigger efficiency. No fit was redone. These replace the withdrawn mb/sr table.
Trigger efficiency per state: g.s. 0.24, 3.37 0.23, 6 MeV group 0.23, 7.5 0.195, 9.5 0.175, flat above 26 deg cm. 20-26 deg uses 0.77 of it. 12-20 deg is not given.
Integrated over 26-75 deg cm, in mb, statistical errors: g.s. 2.40 (-0.43 +0.66), 3.37 2.56 (-0.48 +0.58), 6 MeV group 12.0 (-1.0 +1.1),
7.5 4.4 (-0.9 +1.1), 9.5 1.3 (-0.6 +1.1). The common scale uncertainty is about 40 % (trigger efficiency 25 %, luminosity check with the elastic 30 %).
The drawn curves are the existing DWBA fits. Those of 7.5 and 9.5 included the points below 26 deg without the trigger correction there.

### Down to 10 deg (`mb10.py`, `efff.py`, supersedes the values below 26 deg above)
Forward simulation with saturation. Trigger efficiency at 20-26 deg: 6 MeV group 0.24, 7.5 0.21, 9.5 0.13. At 12-20 deg: 7.5 0.055, 9.5 0.016. At 10-15 deg (KE > 6): 3.37 0.03, 6 MeV group 0.008.
Where it is below 0.10 the point is given as a lower limit that uses the plateau efficiency. The pulse model is not tested there. The 10-15 deg points now include the vertex factor (1.20 and 1.25).

### DWBA for the 6 MeV group (`six.py`)
Same FRESCO deck as the other states, for 5.958 2+, 5.960 1- and 6.179 0+. The 6.263 2- is not reachable with an S = 0 pair in one step. Scaled to the 7 points of 20-75 deg cm, not folded with the acceptance.
Single shapes, chi2 for 6 dof: 2+ 16.8 (sd pair 21.4), 1- 25.6, 0+ 83.4 (sd pair 72.7). Non-negative sum: 10.6 for 4 dof, 2+ and 1- only, the 0+ goes to zero (sd pairs 12.1).
This is a guide. It does not measure the share of each state.
