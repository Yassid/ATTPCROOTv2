# 15C+d mesh-trigger efficiency (2026-12-23, ATTPCROOT only)

**Result: the trigger efficiency is RUN-DEPENDENT and low for the excited states and continuum in the late runs.**
The mesh threshold is fixed (T50 = 488 ADC, width 10.5, fitted on the downscaled sample), but the mesh gain drifts
by a factor 2 over the experiment (1.77 → 0.84; `mesh_gain_runs.txt`, follows the dE/dx gain-match factor, r = 0.99).
In normalised units the threshold rises from ~280 (run 14) to ~580 (run 133). Deuterons that go forward in the lab
(excited states, continuum, θ_lab 40–60°) spread their charge in drift time and give low mesh amplitudes; the g.s.
(θ_lab ~80°) sits far above threshold except for the slow ones. See `trigger.png`.

**This is the run-dependent "40–60° excess"** (`../contam/README.md`, effect 2) for runs ≥ 32: above a run-independent
software cut (amp/gain > 620) the yield per beam of that region is flat over runs 32–133 (157–205 per 1e8, rms 9 %),
while the raw yield falls 668 → 251. Runs 13–25 still carry 1.6–3.7× more excited/continuum events ABOVE that cut:
that part is NOT trigger and remains open (those runs also have the PID-gate loss).

## Direct efficiency (downscaled IC = unbiased beam sample; `trig_direct2.py` → `trig_direct2.txt`)
Downscaled events holding a selected deuteron with a real (≥ 100 ADC) and in-time (|Δt| < 120 TB) mesh signal;
ε = fraction where the mesh trigger also fired. Beam-weighted over the run range, i.e. what the yields need.

| region, runs 37–133 | N | ε |
|---|---|---|
| g.s., all angles | 119 | 0.82 [0.79, 0.86] (37–87: 0.92, 98–133: 0.75) |
| g.s. θ_cm 10–15 / 15–20 / 20–25 | 38 / 55 / 19 | 0.74 / 0.95 / 0.95 |
| Ex 3.5–5.5 (P1 window) | 6 | 0.17 [0.07, 0.36] |
| Ex 5.5–7.5 (P2 window) | 8 | 0.38 [0.23, 0.55] |
| θ_lab 40–60, KE 0.5–4 | 10 | 0.10 [0.04, 0.23] |

The non-triggered events are mostly in time (86 % within 120 TB vs 91 % for triggered; noise-level "fakes" 40 %),
so they are genuine reactions below threshold, not pile-up. Their normalised amplitudes (100–400) lie below EVERY
threshold of runs ≥ 37: that population is invisible in the triggered data of those runs.

## Models that do NOT close (kept for the record)
- `trig_model.py`: Gaussian (or log-normal) amp/gain per (KE, θ_lab) cell × turn-on, truncated likelihood with the
  per-run threshold. Gaussian under-corrects the late runs (`closure_gauss.txt`); log-normal diverges.
- `trig_ref.py`: empirical, high-gain runs 14–24 as the reference shape. Still not flat (`closure_ref.txt`).
  Probable reasons: the mesh channel SATURATES in the high-gain runs (g.s. amp/gain stops at ~1280), biasing their
  gain normalisation; and the low-amplitude population is not a simple scaling of the triggered one.

## Consequences
- The (d,d') g.s. needs a modest correction (0.95 at 15–25°, 0.74 at 10–15° in runs ≥ 37).
- **The P1/P2 yields of `../subset37/` are trigger-depleted by a large, angle- and run-dependent factor
  (direct ε ~0.2–0.4, ±40 %). They are NOT cross sections yet.**
- Runs 26–30: FRIBDAQ and GET event numbers are MISALIGNED (27–30 % of deuterons carry the downscale-only word,
  = its share of all events; no constant offset fixes it; event counts differ by thousands). The IC cut in those runs
  is applied to unrelated ions. Excluded here; affects the adopted all-runs analysis (~5 % of events).

## Files
`dumpev.C` (adopted selection → `dd_events.txt`, not committed), `trig_direct.py` (first pass), `mesh_dd.py` +
`run_mesh.sh` (mesh amplitude / time / IC of the selected events from the raw HDF5, ~8 s per run), `prep.py`
(join + per-run gain → `joined.npy`, `gainrun.npy`, `mesh_gain_runs.txt`), `trig_direct2.py`, `trig_model.py`,
`trig_ref.py`, `closure.py`, `plot_trig.py` → `trigger.png`. Trigger words from `../norm/out/run_XXXX_trig.npz`.
