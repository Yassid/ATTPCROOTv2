# Run-dependent strength in the (d,d') Ex 4-10 MeV region (2026-12-22)

Found while normalising per beam ion (`../norm/`). mfi fits, chi2<5, vz 300-900, IC [1074,1201] npulse 1, explorer transforms.

**Per 10^6 beam ions, the g.s. is flat to ±15 % over the experiment, but Ex 5-8 MeV falls x3:**

| Ex (MeV) | runs 14-30 | 49-87 | 99-133 |
|---|---|---|---|
| -0.5..0.5 (g.s.) | 116 | 140 | 133 |
| 3-5 | 8.8 | 7.3 | 4.8 |
| 5-8 | 12.4 | 8.0 | 4.0 |
| 8-10 | 4.9 | 2.3 | 1.4 |

The excess (early minus late) is broad, ~1-1.6 per 0.5 MeV from 3.5 to 7.5 MeV, i.e. exactly the 4.66 / 6.88 / "Ex~3.5" region.

What it is NOT / what it is (`icsplit.C`, `thsplit.C`, `massvar.C`, `perrun.C`, `dphyp.C`, `pphyp.C`):
- **Not a beam contaminant visible in the IC**: icmax and ictb distributions of Ex 4-10 events = g.s. events (KS 0.99 early).
- **Concentrated at corrected theta_lab 40-60°** (per 10^6 beam 16.3 early -> 5.4 late); 60-70° is nearly stable (3.7 -> 2.3).
- Per run (81 runs): corr(4-10 at 40-60 per beam, gain factor f) = **-0.88**, corr with run number -0.87 (cannot be separated).
  Step down after the beam change at runs 88-97 (runs 99-133: 5.4).
- PID mass variable sqrt(dE/dx)*Brho: excess events are mostly deuteron-like; early runs have a broader distribution with
  a ~13 % light tail, so PID leakage is at most a minor part.
- Not 15C(d,p)16C to bound states (as protons they map above Ex(16C) 12); the 15C(p,p) remap gives no peak at 0.

**Consequence:** the (d,d') "continuum" and the 4-10 MeV strength are not a constant 15C+d rate. State yields must be
checked per run block (per beam ion) with the adopted fit before they are trusted: real states keep a constant yield per
beam; the run-dependent component should go into the background.

## The adopted fit per run block (`blocks.C`, `blockfit.C`, `run_blockfit.sh`; `blockfit_ATT_*.txt`)
`angfinal.C` run UNMODIFIED on three run-block copies of the dd ntuple (only CFG[0].file changes; the user's
`~/Data/C15d_statefit/dd_cmbins.root` backed up and restored, verified byte-identical). Runs without a measured N_eff
excluded (22 32 35 39 59 88-97). N_eff: 1.342e8 / 2.376e8 / 3.201e8.

Pair peak heights summed over theta_CM 10-60, per 1e8 beam ions:

| | runs 13-44 | 49-87 | 99-133 |
|---|---|---|---|
| P1 (4.43+4.93 tied) | 19.6 | 20.1 | **9.3** |
| P2 (5.98+6.68 tied) | 20.8 | 15.0 | **5.6** |

**The fitted state yields per beam ion are not constant: P2 falls x3-4, P1 x2 in the last block.** They follow the
run-dependent component instead of staying put. Per-block fits are low-statistics (several '!' bins), and in block 13-44
the forward-bin g.s./5/2+ labels swap (the elastic peak is fitted as "5/2+"), so the g.s. column is not comparable there.
Even so, the 6.68 pair carries a large share of the run-dependent component: **the adopted 6.68 angular distribution
cannot be quoted as a 15C(d,d') measurement until that component is identified.**
