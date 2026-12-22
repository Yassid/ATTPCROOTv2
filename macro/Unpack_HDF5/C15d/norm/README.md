# 15C+d absolute normalisation from the scalers (2026-12-22)

ATTPCROOT-only (no Spyral code or inputs). Same method as 15C(p,p') (`a2091-15Cpp-analysis/normalization/`).

## Method
- `trig_scalers.py` (h5py on the raw a2091 HDF5, metadata-only reads, ~45 s/run straight from the Seagate; `run_trig.sh`, 2 workers):
  trigger word per event (`frib/evt/evt<N>_977`: 1 mesh, **2 downscaled IC = unbiased beam sample**, 3 both) and the
  summed 32 scaler channels (4 = ic_sca, 9 = ic_ds) -> `out/run_XXXX_trig.npz`. 101/104 runs; 22, 35, 39 have corrupt
  `frib/evt` B-trees.
- `dump_ic.C`: ATTPCROOT's own IC summary (`~/C15d_ic`, icmax / npulse per evtid) -> `ic_txt/`.
- `yields_gs.C` (from `dd/plots_mfi/dd_kin_C15d.root`) or `yields_kin.C` (any fit directory, identical output):
  per-run g.s. yield, user's explorer transforms (Ebeam 191.25, kc 3913/-1.5, ebz 11), vz 300-900, IC [1074,1201]
  npulse 1, |Ex| < 1, corrected theta_lab 70-85.
- `norm_ds.py`: N_eff = ic_sca x (downscaled events recorded / ic_ds) x f_cut, f_cut = fraction of downscaled events
  passing the beam cut; L = sum N_eff x n_d dz (D2 300 torr, 293.15 K, dz 0.60 m = 1.186e-6 mb^-1 per ion).
  Beam counted only over the reconstructed event range (`maxevt_reco.txt`: runs 19, 59, 118 were reconstructed only partly).
  Run 32: scaler broken (ic_sca == ic_ds), estimated from its yield like 22/35/39.

## Results
| | chi2/ndf < 5 | chi2/ndf < 0.2 (explorer setting) |
|---|---|---|
| Ngs / N_eff, rms over runs | **10.9 %** | 22 % |
| runs 14-30 vs 49-133 | 135 vs 165 | 44 vs 95 |
| L_scal | **856 mb^-1** | 851 mb^-1 |

- f_cut varies 0.36-0.70 (beam composition), 0.01-0.02 in runs 88-90 (a different beam): the composition correction is essential.
- **The chi2 < 0.2 cut has a run-dependent efficiency** (34 % -> 61 % pass), tracking the dE/dx gain factor
  (gainmatch_mfi f = 0.63 -> 1.23). Do not use it for cross sections.
- At chi2 < 5 the early runs (14-30, f < 0.82) are still ~15 % low: a gain-dependent efficiency remains. Open.
- Run 59 stays low (66 vs ~165) after the range fix: exclude.
- L_scal is counts per mb BEFORE efficiency; sigma = N / (L_scal x eff).
