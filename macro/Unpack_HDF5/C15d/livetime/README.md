# Live time per trigger type, and the ~0.6 absolute scale of the direct count (2026-12-29) — OPEN, NOTHING APPLIED

## Scaler channels (FRIBDAQ, `../norm/out/run_XXXX_trig.npz`)
ch3 = accepted triggers (= number of recorded events, exactly, every run); ch2 = all triggers (raw); ch4 = ch10 = ic_sca;
ch9 = ic_ds (raw downscaled; recorded/ch9 = 0.76-0.97); ch1/ch0 behaves as a live/free clock (corr 0.985 with the ds live fraction).
ch5, ch6 unidentified.

## 1. The mesh trigger shows a lower live fraction than the downscaled trigger (`live.py`, `alpha.py`)
live_ds = recorded ds / ch9 (this is what N_eff = ic_sca × live_ds × f_cut contains) ≈ clock live.
live_mesh = recorded mesh / (ch2 − ch9) (assumes ch2 = raw OR, ch9 = raw ds).
- 15C+d runs 37-133: live_ds 0.940, live_mesh 0.833 (ratio 0.887, rms 0.043). (p,p') runs 138-181: ratio 0.894, same pattern.
- The ratio does NOT depend on the dead time (corr 0.09 with the clock live; 0.87 at live 0.3-0.8, 0.90 at 0.95-1.0) and the
  extra mesh "dead" fraction is ~0.10 even at 97 % live → most likely ~10 % of raw mesh triggers are DOUBLE COUNTS
  (re-crossing during busy), not lost events.
- Per-run g.s. yield / N_eff (runs 37-133): Ngs/Neff ∝ (live_mesh/live_ds)^α gives α = 0.90 ± 0.18 (χ²/ndf 4.8 → 3.6),
  BUT the IC rate alone fits as well (χ²/ndf 3.3) and together α(live) = 0.23 ± 0.29: rate and live time cannot be separated.
→ No correction proposed. If it were a real loss it would be an ~11 % effect on every absolute cross section.

## 2. The direct-count scale ε0 ≈ 0.6 (`eps0_vz.py`, `iccut.py`, `icpile_pp.py`)
ε0 = N_recorded(mesh, selected) / Σ_run D_run N_ds(selected), D = ic_sca/ic_ds, for reactions the trigger model says are
fully efficient. **15C+d g.s. KE 1-4, θ_lab ≥ 72: ε0 = 0.606 [0.55, 0.67]. (p,p') g.s. E_p > 1.1 MeV, θcm 18-48
(17/17 downscaled events fired): ε0 = 0.625 [0.48, 0.82]; g.s.+0.74: 0.683.**
Per beam ion, the mesh-triggered data deliver ~0.6 of the reactions the unbiased beam sample contains.
This is numerically the (p,p') L_KD/L_scal = 0.677 (`a2091-15Cpp-analysis/normalization`).

Two readings with opposite consequences:
- (a) mesh-triggered reactions are lost somewhere (not the trigger threshold) → scaler-normalised σ too low by ~1/0.6;
- (b) downscaled events are enriched in reactions (e.g. from other ions in the drift window) → scaler normalisation stands.

Excluded so far:
| check | result |
|---|---|
| GET data missing for mesh events | no: every FRIB event has GET data, both words ((p,p') runs 138, 165, 175) |
| IC cut acts differently | no: pass fraction 0.344 (mesh) vs 0.345 (ds), g.s.-kinematics pattern tracks |
| vertex z | 0.77 / 0.56 / 0.52 for vz 300-500 / 500-700 / 700-900 (< 2σ trend); vz shapes agree (KS p 0.41) |
| run group / beam rate | 0.66 0.65 0.51 0.60 by run group; 0.67 0.55 0.62 by rate tertile: no trend |
| live time | ratio 0.89 at most, and probably double counting (section 1) |
| pile-up from an earlier ion | selected downscaled reactions have an extra IC pulse BEFORE the trigger in 0.32 of events vs 0.115 for random downscaled events, but mesh-triggered selected reactions show the same 0.289 (n 408): common to both, so it does not explain the ratio |

The pre-trigger IC pulse excess (0.29-0.32 vs 0.115 random) in selected reactions of BOTH trigger types is itself a lead:
~20 % of selected reactions may belong to an earlier ion than the one at the trigger (vertex timing / IC assignment). Not studied.

**15C+d (`icpile_dd.py` → `icpile_dd.txt`, 80 runs):** downscaled events with a selected deuteron carry an extra pre-trigger IC
pulse exactly as often as random downscaled events (g.s. KE 1-4: 0.327, n 101; random 0.329, n 12k; after: 0.58 vs 0.61).
→ (superseded below: unconditioned) No enrichment from ions visible in the IC trace (~1100 samples before the trigger). Reading (b) survives only for ions
earlier than the trace window. (In (p,p') the selected/random difference came with the analysis multiplicity cut, which
random events did not get; the mesh-triggered control shows the same value.)

**Hardware pile-up inhibit? (`icpile_mesh.py`, `icpile_w1all.py`, `inhibit.py`, `w1all.py` → `icpile_cond.txt`, `inhibit.txt`, `w1all.txt`).**
About 23-25 % of ALL downscaled events (random or selected) have no IC pulse at the trigger position and an ion earlier in the
trace; comparisons must be conditioned on a real trigger pulse (> 800 ADC at samples 1100-1200). Then:
| sample | before | after (later ion in the trace) |
|---|---|---|
| random downscaled (n 9039) | 0.140 | 0.488 |
| selected downscaled g.s. KE 1-4 (n 78) | 0.154 | 0.462 ± 0.056 |
| mesh-recorded selected g.s. KE 1-4 (n ~2200, 19 runs) | 0.129 | **0.379** |
Mesh-recorded reactions carry fewer later ions than the beam: consistent with a mesh-trigger inhibit when another ion follows,
but the same-selection downscaled control (only 78 events) is 1.5σ from the mesh value, so an analysis effect is not excluded.
If it is an inhibit, it is worth ε ≈ 0.82; with the 0.89 live-time ratio that is ~0.73, still short of ε0 = 0.61.
(The earlier unconditioned comparison, 0.327 vs 0.329, mixed in the no-trigger-pulse events and is superseded.)
**What would settle it: the a2091 trigger logic (is the mesh trigger vetoed or gated by a second IC pulse? what are scaler ch2, ch5, ch6?).**

**Not resolved. It decides whether the scaler normalisation (adopted for the (p,p') package) or the KD normalisation is right.**

## Files
`live.py` → `live_runs.txt`, `live.txt`; `alpha.py` → `alpha.txt`; `eps0_vz.py` → `eps0_vz.txt`; `iccut.py` → `iccut.txt`;
`icpile_pp.py` ((p,p') raw on NVMe, random vs selected downscaled IC traces); `icpile_dd.py` + `run_icpile_dd.sh` (15C+d, Seagate);
outputs `*.npy` and `icpile/` not committed.
