# 15C(d,d') mesh-trigger model (2026-12-29) — STUDY, NOT APPLIED

Method adapted from the a1954 12Be(p,t) trigger study (repo `Yassid/a1954_Be12_analysis`, `drift/tb336/thr`, `mesh/`).
Nothing here changes an adopted result. The efficiencies are for validation by the user.

## 1. The trigger condition is an exact step on the RAW mesh sample
`rawthr.py` (12 runs: all downscaled events + 3000 mesh events each), `rawall.py` (all runs: selected deuterons + all downscaled).
- Fired events: maximum of the raw trace in samples 1150-2048 starts abruptly at **2717-2719 ADC**.
  Downscaled events not fired, with the IC pulse in time, stop at 2719.
- Raw baseline 2232-2233 in every run, so the threshold is **486 ADC above the baseline**, as in 12Be (2715, 485.5).
- The old turn-on width (W 10.5 ADC, `../trig_model.py`) was the event-by-event baseline wander (sd ~25 ADC), not the trigger.
- ~0.4 % of fired events cross before sample 1150; ~45 of 120k in-time unfired events are above threshold (not studied).
- Beam-only events: mesh = noise (40 ADC). The unreacted beam gives no mesh signal.

## 2. Pad-charge pulse prediction (12Be `resp.py`) does NOT work here
`hitprof.C`, `hitprof3.C` (pad-charge time profile per event, all hits / beam zone / tracks / noise), `traces.py`, `respfit.py`,
`offscan.py`.
- Mesh sample = 1072 + 3.95 TB; the mesh is an integrating signal (rise, then slow decay).
- FRIB/GET events aligned at offset 0 (runs 16, 33); runs 26-30 misaligned (known).
- Held-out correlation of the kernel prediction with the measured pulse 0.22. In runs >= 32 the track pad charge is
  uncorrelated (g.s. at thlab > 70: rho -0.37 with pad charge, +0.41 with KE): the multi-pulse-fit trace integrals of
  stopping deuterons are not a charge measure. Noise hits correlate (0.7): probably mesh crosstalk, not a predictor.
- A kinematic deposit model of the deuteron alone (`kinmesh.py`) anti-correlates (deuterons above 2 MeV leave the volume);
  the scattered 15C recoil (2-3 deg, leaves the 10 mm beam hole) probably contributes. Not pursued.

## 3. Model used: kinematic region x run gain, joint truncated fit (`jfit.py`)
In a narrow kinematic cell, amplitude / run gain is the same in every run (g.s. KE 1.5-2, thlab 80-85: 1018, 978, 962, 954
for runs 14-19, 32-40, 60-70, 110-125) with a 15 % scatter. Per region (Ex window x theta_cm bin):
  ln s = ln g_run + mu + sigma N(0,1),  s = raw max - event baseline,  trigger <=> s >= 2718 - baseline.
- Recorded mesh events: truncated at their own threshold, censored at saturation (raw 4095).
- Downscaled events with a real in-time signal (s >= 100): untruncated.
- Fit runs 32-133; runs 13-25 held out. The gain spread (x1.7) puts a region partly above / below threshold.

## 4. Validation
(a) fired fraction of the downscaled events predicted vs observed, (b) corrected yield per beam flat over runs 37-60, 61-87,
98-115, 116-133, after (c) a non-trigger reference.
**(c) A KE-dependent late-run loss:** g.s. yield per beam, runs 98-133 / 37-87: 1.00 at KE 1-2 MeV, 0.87-0.91 at 2-3, 0.75 at
4-5, 0.57 at 5-7, 0.32 at 7-10. The flatness test divides by this factor (g.s. KE bands, KE 1-5 only).
⚠ CORRECTED the same day (`../../recoloss/README.md`): it is NOT a gate or fit loss, and above ~5 MeV it IS the trigger
(downscaled g.s. fire 1/10 at KE >= 4 against 97/107 below; direct count eps ~0.2 relative). At 2-4 MeV it is consistent
with trigger. The reference therefore absorbs trigger losses: the flatness test is only a test RELATIVE to the g.s. at the
same KE, and the g.s. rows at theta_cm >= 25 deg in section 5 (eps ~1) are WRONG — see `jfit_ke.txt`, `direct_ke.txt`.

Results: `jfit_proto.txt` (approximate threshold), `jfit_raw.txt` (exact threshold). See the commit message / section 5.

## 5. Results (exact threshold, `jfit_raw.txt`; approximate threshold `jfit_proto.txt` agrees) — NOT APPLIED
Per-run threshold (`thr_runs.txt`): lowest fired raw maximum 2718-2720 in every run with > 100 fired events. Only 8 recorded
selected events lie below their own threshold. Runs 22, 35, 39 have no raw mesh data (corrupt FRIB index).

| region | eps runs 37-87 / 98-133 | downscaled fired obs / pred | corrected yield flat, chi2/3 | verdict |
|---|---|---|---|---|
| g.s. 15-25 deg | 1.00 / 1.00 | 70 / 73.9 | 0.3-4.9 | pass (KE < 4) |
| g.s. 25-35 deg | model 0.98-1.00 | 1 / 2.9 | - | WRONG: direct count eps ~0.2 at KE >= 5 |
| g.s. 10-15 deg | 0.92 / 0.75 | 28 / 30.1 | 23.5 (late runs +10 %) | under-corrects late runs |
| Ex 1-3.5, 10-30 deg | 0.45-0.99 / 0.25-0.96 | 4 / 4.5 | 1.0-3.6 | pass |
| P1 (3.5-5.5), 10-30 deg | 0.56-0.91 / 0.22-0.63 | 1 / 2.0 | 0.1-3.4 | pass |
| P2 (5.5-7.5), 20-25 deg | 0.63 / 0.45 | 0 / 0.4 | 2.7 | pass |
| P2 25-30 deg | 0.85 / 0.63 | 0 / 0.7 | 9.4 | marginal |
| P2 10-20, Ex 7.5-12 10-20 deg | 0.01-0.05 | 1 / 0.1 | 17-52 | FAILS (deep extrapolation of the tail) |
| P1/P2 30-35, Ex 7.5-12 20-40 deg | 0.09-0.51 | - | 8-53, rising | FAILS (KE > 5 MeV, reco reference unmeasured) |

The flatness test is relative to the g.s. KE reference (section 4c): it tests the trigger model, not the absolute scale.
Open: the ~45 in-time unfired events above threshold (dead time?), the early runs 13-25 (held out), the 15C-recoil
contribution to the mesh (needed for the forward bins).

**2026-12-29 later: bin-by-bin map in `../../binmap/README.md`.** At KE 1-4 the trigger efficiency is set by the deuteron
LAB angle, not the state: ε/ε0 ≈ 1 at θ_lab ≥ 72°, 0.4-0.7 at 55-72°, 0.13 at 45-55°, 0.08 below (beam sample, direct count).
P1 (θ_lab ~62°) and P2 (~54°) are therefore depleted at every θ_cm relative to the g.s. (~×2 and ~×5).
