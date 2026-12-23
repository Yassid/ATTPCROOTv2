# 15C(d,d') angular distributions on runs 37–133 (2026-12-23)

> **⚠ Later the same day (`../trig/README.md`): the mesh-trigger efficiency is low and run-dependent for the excited
> states in these runs (direct ε ≈ 0.2–0.4 in the P1/P2 windows, ±40 %; g.s. 0.95 at 15–25°, 0.74 at 10–15°).
> The P1/P2 values below are NOT trigger-corrected and are biased low by a large factor. Not cross sections yet.
> Track/fit efficiency from the simulation: `../simfit/README.md`.**

**Why a subset.** In runs 13–36 the deuteron gate loses 10–64 % of the slow deuterons (the gain match fails at low Brho,
`../contam/README.md`), with a Brho-dependent loss, and these runs carry most of the unexplained 40–60° lab excess.
Runs ≥ 37 have a flat gate efficiency; beam-weighted 0.914. Runs 37–133 = 86 % of the beam, L = 705.3 mb⁻¹.

**Fit change (approved by the user).** `angsub.C` = the adopted `angfinal.C` (unmodified in place) with ONE change: the
g.s. centroid is limited to ±0.25 MeV around the bin's own tailed-Gaussian peak fit (adopted: ±0.6). On a subset the
adopted fit let the g.s. Gaussian slide by −0.74 MeV so that the "5/2+" Gaussian took the elastic peak (runs 49–133,
20–30°: g.s./5/2+ pass ratio 6.2 / 0.04). Also: ATTPCROOT only, pair counts integrated from the templates, Hesse
errors from the final released refit.

**Result.** The swap is gone in every sample (37–133, 49–133, all runs). g.s. and 5/2+ pass-stable at 10–25° (25–30° g.s.).

| θ_cm | g.s. | 5/2+ | P1 (4.5+5.0) | P2 (5.98+6.68) |
|---|---|---|---|---|
| 10–15 | 23.9 ± 0.2 ± 0.8 | 0.74 ± 0.06 | – | 0.62 ± 0.33 |
| 15–20 | 50.2 ± 0.3 ± 1.8 | 1.85 ± 0.13 ± 0.08 | 5.83 ± 0.59 ± 0.32 | 1.88 ± 0.41 ± 0.13 |
| 20–25 | 18.5 ± 0.2 ± 0.6 | 0.61 ± 0.13 | 2.16 ± 0.23 ± 0.22 | 2.87 ± 0.28 ± 0.31 |
| 25–30 | 2.55 ± 0.05 ± 0.15 | – | 0.41 ± 0.13 | – |
| 30–35 | 0.150 ± 0.012 ± 0.011 | – | 0.18 ± 0.10 | 0.26 ± 0.14 ± 0.06 |

mb/sr, θ_cm projectile convention, stat ± syst(vz window 300 vs 350). Only converged (status 0, cov 3), pass-stable bins.
Runs 49–133 agree within statistics in every bin (`angxs_49_133.txt`); g.s. per beam is identical.
**Not applied:** track/fit efficiency (simulation 0.93–1.00), trigger efficiency (not measured for 15C+d).
Beyond 35° no bin converges cleanly (low statistics) – not quoted.

## Files
`mksubset.C` → `~/Data/C15d_contam/dd_runs37_133.root`; `run_angsub.sh` (backs up and restores the user's
`~/Data/C15d_statefit/dd_cmbins.root`, md5 checked: RESTORED_OK) → `angsub_37_133.txt`, `angsub_49_133.txt`,
`angsub_all_noerr.txt` (all runs, first run, no errors); `angxs.py <tag>` → `angxs_<tag>.txt/.png`.

## Fully corrected g.s. and 5/2+ (added later 2026-12-23; `angxs_corr.py` → `angxs_corr_37_133.txt`)
Fit yield / (L × ε_gate 0.914 × ε_track (simulation, `../simfit`) × ε_trigger (direct, `../trig`)), mb/sr:

| θ_cm | g.s. | 5/2+ (0.74) | ε_track | ε_trigger |
|---|---|---|---|---|
| 10–15 | 51 ± 6 | 1.55 ± 0.22 | 0.63 | 0.74 |
| 15–20 | 53.7 ± 2.7 | 1.97 ± 0.18 | 0.99 | 0.95 |
| 20–25 | 20.0 ± 1.4 | 0.67 ± 0.15 | 0.97 | 0.95 |
| 25–30 | 2.56 ± 0.17 (trigger NOT measured) | – | 1.00 | – |
| 30–35 | 0.154 ± 0.018 (trigger NOT measured) | – | 0.97 | – |

Errors: stat ⊕ vz window ⊕ trigger (binomial) ⊕ track (|eff_reco − eff_true|). The 10–15° bin is ×2.15 in corrections
(slow deuterons: KE cut and trigger) – treat as correction-dominated. At 25–30° the 3 downscaled g.s. events did NOT
trigger (all in time, real signals): the trigger efficiency there is unknown and could be low.
