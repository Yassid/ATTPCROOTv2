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
