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
