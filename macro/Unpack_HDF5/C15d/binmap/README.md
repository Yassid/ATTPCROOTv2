# Trigger exposure of every bin of the runs 37-133 angular distribution (2026-12-29) — MAP ONLY, NOTHING APPLIED

Input: adopted selection (`../trig/joined.npy` = `dumpev.C`), exact raw threshold (`../trig/resp/rawjoin.npy`), beam
(downscaled-IC) sample, `../norm/norm_runs.txt`. Runs 37-133 (run 39 has no N_eff). Measured quantities only.

Two model-free indicators:
- **Direct count** ε = N_recorded / Σ_run D_run N_ds (D = ic_sca/ic_ds), quoted relative to the g.s. at KE 1-4 MeV
  (ε0 = 0.606 absolute; the common scale ~0.6 is unexplained, so only ratios are used). Poisson 68 % on N_ds.
- **Pile-up at threshold** in the recorded data: fraction of triggered pulses with s/t < 1.2 (s = raw max - event baseline,
  t = 2718 - baseline). A distribution piled up at threshold is the upper tail of a population mostly below it
  (same diagnostic as the (p,p') continuum). It sees only the triggered part, so it is a LOWER bound on a loss.

## 1. The trigger is set by the deuteron LAB ANGLE (and KE ≳ 5 MeV), not by the state (`kethl.py`, `pooled.py`)
Beam sample, KE 1-4 MeV, all states pooled:

| θ_lab | ε / ε0 (direct) | fired / all |
|---|---|---|
| ≥ 72° (g.s. 93/102, excited 2/2) | 1.00 [0.90, 1.11] | 95/104 |
| 65-72° | 0.43 [0.24, 0.82] | 1/4 |
| 55-65° | 0.70 [0.42, 1.23] | 2/5 |
| 45-55° | 0.13 [0.09, 0.19] | 1/10 |
| < 45° | 0.08 [0.06, 0.13] | 0/7 |
| all < 72° | 0.28 [0.22, 0.34] | 4/26 |
| any angle, KE ≥ 5 MeV | 0.16 [0.13, 0.19] | 4/27 |

- In the recorded data the pile-up fraction at fixed KE rises steadily as θ_lab falls (KE 2-3: 0.02 at 72-90°, 0.26 at
  65-72°, 0.47 at 55-65°, 0.41 at 45-55°). Where g.s. and excited states share a (KE, θ_lab) cell (72-78°) they agree
  (0.01-0.08 vs 0.02-0.14).
- Unfired beam events below 72° are real in-time pulses just below threshold (s/t 0.3-0.96), not fake tracks.
- Inside a θ_cm bin the states sit at different θ_lab (θ_cm 15-20: g.s. 81°, Ex 1-3.5 73°, P1 62°, P2 54°, Ex 7.5-12 41°),
  so **excited states are trigger-depleted relative to the g.s. at every θ_cm**.
- Likely cause (not proven): a track at smaller θ_lab spreads its charge over drift time, so the integrated mesh pulse peaks
  lower; the (p,p') continuum at θ_lab ~60° shows the same pile-up. A stop/escape split (`escape.py`, range ×2 = 300 torr)
  does NOT separate fired from unfired: g.s. deuterons at 2-3 MeV leave the volume and still fire 86 %.

## 2. Map (`binmap.py`, `pileup.py`; runs 37-133)
θ_lab, KE = medians of the recorded events in the bin. "pile-up" = fraction s/t < 1.2.

| state | θ_cm | θ_lab | KE | pile-up | direct ε/ε0 (bin) | verdict |
|---|---|---|---|---|---|---|
| g.s. | 10-15 | 82 | 1.2 | 0.29 | 0.51 [0.43, 0.61] | low-KE loss (already measured: ε_trig 0.74 in `../subset37`) |
| g.s. | 15-20 | 81 | 1.8 | 0.03 | 1.08 [0.93, 1.24] | clean |
| g.s. | 20-25 | 79 | 2.8 | 0.02 | 1.15 [0.92, 1.45] | clean |
| g.s. | 25-30 | 77 | 4.1 | 0.06 | 0.95 [0.53, 1.82] (1 of 4 fired) | probably mostly clean; KE 4-5 tail exposed; NOT measured to better than ×2 |
| g.s. | 30-35 | 74 | 6.0 | 0.40 | no beam events; KE ≥ 5 pooled 0.16 | DEPLETED (~×6) |
| g.s. | ≥ 35 | ≤ 71 | ≥ 8.6 | 0.96 | 0.12 at 40-45 | DEPLETED |
| 5/2+ (0.74) | 10-25 | ≈ g.s. | ≈ g.s. | – | – | follows the g.s. rows |
| Ex 1-3.5 | 15-25 | 73-74 | 1.8-2.9 | 0.07-0.14 | 0.56 [0.34, 0.99] (pooled 15-25) | partly depleted |
| P1 3.5-5.5 | 10-30 | 60-64 | 1.3-4.0 | 0.20-0.64 | 0.57 [0.36, 0.95] (pooled 10-30) | DEPLETED (~×2, poorly known) |
| P2 5.5-7.5 | 10-30 | 49-56 | 1.4-4.1 | 0.21-0.69 | 0.21 [0.14, 0.31] (pooled 10-30) | DEPLETED (~×5) |
| P1, P2 | 30-35 | 57-63 | 5.6 | 0.34-0.41 | 0.06-0.13 (2 beam events each) | DEPLETED |
| Ex 7.5-12 | all | 32-49 | 1.9-9 | 0.35-0.87 | 0.05-0.35 | DEPLETED |

Consequences (for the user to decide; nothing changed):
- The g.s. at 15-25° (and 25-30° within ×2) is trigger-clean. The g.s. at ≥ 30° is depleted by a factor ~6 that is
  poorly known → lower limits or drop.
- **P1 and P2 are depleted at every θ_cm** (P1 ~×2, P2 ~×5, both ±40-50 %); their yields relative to the g.s. are biased low.
  This agrees with the warning already in `../subset37/README.md` (direct ε 0.2-0.4) and with the `../trig/resp` jfit
  region values (P1 0.2-0.9, P2 20-25 0.45-0.63, P2 10-20 ≤ 0.05). The beam sample (15 P1+P2 events) cannot test them bin by bin.
- The per-bin KE-only factor in `binmap.py` (last column) is NOT valid for excited states: it ignores the θ_lab dependence.

## Files
`binmap.py` (KE, beam sample, direct ε per bin), `pileup.py` (pile-up per bin; beam sample by state and KE),
`escape.py` (stop/escape test, negative), `kethl.py` (KE × θ_lab cells), `pooled.py` (pooled direct ε), `*.txt` outputs.

## 3. Later the same night: model in state-independent cells, and what sets the pulse
**Cell model (`cellfit.py` → `cellfit.txt`).** The `../trig/resp/jfit.py` likelihood fitted in (KE × θ_lab) cells, all states
pooled, runs 32-133. Beam-sample check per state: g.s. 96 obs / 105.6 pred, Ex 1-3.5 3 / 3.8, Ex 3.5-7.5 2 / 3.0, Ex 7.5-12
0 / 1.5 (all compatible). Model ε per adopted bin (runs 37-133):
| | 10-15 | 15-20 | 20-25 | 25-30 |
|---|---|---|---|---|
| g.s. | 0.90 | 0.98 | 1.00 | 0.99 (81 % of events modelled, KE < 4.5) |
| Ex 1-3.5 | 0.75 | 0.89 | 0.93 | 0.92 |
| P1 | 0.33 | 0.63 | 0.62 | 0.70 |
| P2 | 0.06 ⚠ | 0.06 ⚠ | 0.45 | 0.62 |
⚠ = most events at ε_i < 0.2 (deep tail, unreliable; the direct count gives P2 10-30 pooled 0.21 [0.14, 0.31]).
P1 agrees with the direct count (0.57). θ_cm ≥ 30 and KE ≥ 4.5 are not modelled (two populations).

**Pulse shape (`risetime.py`, unbiased beam sample listing).** At KE 1-4 the mesh peak falls from ~900-1300 ADC at
θ_lab 72-84° to ~150-570 at θ_lab < 70°, while the 10-90 % rise time grows only ×1.5-2 (52 → 75-100 samples): consistent with an
integrating mesh with decay seeing the same charge spread over a longer drift time, but not modelled.
- The deuteron-only deposit model (`kinpred.py`, `../trig/resp/kinmesh.py`, 300 torr confirmed: ρ = 6.56e-5 g/cm³) does NOT
  describe the beam sample (corr −0.08 for any decay constant; θ_lab alone +0.60): the observed peak RISES with KE 1 → 2.5 MeV at
  θ_lab ~80° although the deuteron leaves the volume. Something else contributes (recoil?).
- No vz dependence of the g.s. 15-25° pulse (corr 0.00, 78k events; `vzdep.py`). Larger vz = SHORTER drift here
  (mesh peak sample 1861 at vz 350 → 1317 at vz 850). Fast g.s. (25-30°) lose pulse height at vz > 700 (pile-up 0.16-0.18): unexplained.
