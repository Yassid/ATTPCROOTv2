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

## Direct Ex spectra per block, and (p,p') (2026-12-23; `blockspec.C`, `blockspec.txt`, `late_vs_pp.png`)
`blockspec.C` calls the unmodified `binbuild()` with the adopted selection (chi2<5, vz 300-900, theta_CM 5° bins) on each
block, **from a scratch directory** (the user's `dd_cmbins.root` is untouched, md5 checked). Per 1e8 beam, theta_CM 10-35:

| | 13-44 | 49-87 | 99-133 |
|---|---|---|---|
| g.s. | 11503 | 13901 | 13204 |
| smooth level (5.5-6.2, 7.5-8.5; per 100 keV) | 23.3 | 16.0 | **7.5** |
| 6.8 peak over linear sidebands | 58 ± 17 | 48 ± 11 | 33 ± 7 |
| 3.4-5.2 bump over sidebands | 218 ± 33 | 224 ± 23 | 172 ± 15 |

- **The run-dependent component is a SMOOTH continuum.** Early minus late (bottom panel) is a structureless hump over
  3-9 MeV with no peak at 4.2 or 6.8; it falls x3 while the peaks over it are constant within 1.3σ.
- The per-block `angfinal` P2 drop (x3-4, above) is therefore the fit sharing that continuum into the tied pairs at low
  statistics, not the peaks themselves.
- Late runs (99-133, cleanest, 42k g.s.): **6.809 ± 0.034 MeV, σ 0.18** = the (p,p') 6.830 ± 0.011 (the strongest
  (p,p') resonance). The 3-5 MeV strength is one broad bump at 4.17 ± 0.05, σ 0.72 (resolution σ ~0.4), so it is not a
  single state: (p,p') has 4.560/5.062 there but much less strength near 3.5.
- (p,p') comparison: `final/events.root` of the (p,p') repo, v2 selection, theta_CM 10-35 (`pp_spectrum_thcm.txt`),
  scaled to the 3.5-9.5 area. Shape only, no cross sections.

## What the run-dependent part is (2026-12-23, second session)
Macros: `perrun_mig.C`, `props.C`, `migmap.C`, `blockspec_ke.C`, `hitprobe.C`, `pidloss.C`, `pidband.C`, `pidloss2.C`,
`pveto.C`, `xdist.C`, `dthyp.C` (all new; adopted gate/fit untouched; binbuild calls from a scratch dir, md5 of the user's
`dd_cmbins.root` checked after each).

**Two separate gain-correlated effects, not one:**

1. **Early-run g.s. deficit = deuteron-gate loss of slow deuterons near 90°.** Pattern-level (ungated PID cache, Brho as a
   deuteron, pattern angle 70-88°, |Ex|<1) fraction inside `pid/deuteron_C15d.json`:
   run 14 0.40, 15 0.49, 17 0.60, 18 0.66, 23 0.76, 26 0.79, 30 0.86, ≥50 0.91-0.92 (`pidloss.C`).
   Cause (`pidband.C`): the **gain-matched** deuteron band at Brho ~0.21 still sits at sqrt(dE/dx) 73.8 (run 14) → 41.6
   (run 131), x1.77 (dE/dx x3.1). The gain match is anchored at Brho 0.3-0.6 and does not hold for slow, high-dE/dx tracks.
   Consequence: g.s. (and any state at low Brho) yield per beam has a run-dependent PID efficiency; runs 13-30 worst.
2. **The Ex 4-10 / θlab 40-60 excess is a deuteron-like population that is NOT explained yet.** Per 1e8 beam, early 1420 vs
   late 538 in that region. Measured properties of the excess:
   - θlab-KE map (`migmap.png`): a band at KE 0.5-4 MeV over θlab 30-75°.
   - Long tracks (≈250 mm, 270 hits), pattern PCA angle ~40°, fitted angle ~10° larger; no beam-axis hits (`hitprobe.C`).
   - Good fits: chi2 cuts down to 0.2 leave early/late ≈2.5 (`blockspec_ke.C`); KE>3 cut kills the states too.
   - PID x (sqrt dE/dx relative to the run's own deuteron band) 1.0-1.3, i.e. deuteron-like, slightly heavy (`xdist.C`).
   - Not protons: a per-run proton veto (x<0.7) removes 0.9 % of early tracks and changes nothing (`pveto.C`),
     although proton leakage into the gate IS large at pattern level in runs 14-18 (31-46 %, `pidloss2.C`) -- the fit/vz/IC
     cuts remove it.
   - Not 15C(d,t)14C: recomputed as tritons it falls at Ex(14C) −5..+1, no peaks (`dthyp.C`).
   - Not beam rate: corr with IC rate −0.70 vs gain factor −0.88; runs 26-86 same rate, different excess (`rate_vs_cont.txt`).
   - In θcm 10-35 the early deficit (−1700) and excess (+1680) balance per beam — but they are different particles/kinematics
     (1 is a gate loss near 90°, 2 is extra tracks at 40-60°), so treat the balance as coincidental until shown otherwise.

**Practical:** the peaks over the continuum are stable per beam (section above); the late runs 99-133 have the lowest
continuum and full PID efficiency (gate pass 0.91). Restricting the (d,d') resonance analysis to runs ≥ 49 (gate pass ≥ 0.9)
removes effect 1; effect 2 still differs x2 between 49-87 and 99-133.

### Gate efficiency per run and vs Brho; attachment (`pidloss_all.C` → `gatepass_perrun.txt`, `pidgeff.C`, `attach.C`, `beampos.C`)
- g.s.-kinematics gate pass per run: 0.36 (run 13) rising smoothly to 0.86 (run 30), plateau ~0.90 from run 37, mean 0.915
  (0.89-0.94) for runs ≥ 60.
- Gate efficiency vs Brho (g.s. deuterons, pattern angle 55-88): runs ≥ 49 flat 0.91-0.95 up to Brho 0.40 and IDENTICAL for
  49-87 and 99-133; runs 13-30 0.56-0.85 and only 0.2-0.4 above Brho 0.35 → strongly Brho(Ex/angle)-dependent there.
  ⇒ runs 13-~36 distort the spectra through the gate; the 49-87 vs 99-133 continuum difference is NOT a gate effect.
- No electron attachment: sqrt(dE/dx)·Brho of g.s. deuterons is flat in vertex z within 2 % in every run group, so the
  1.87x gain drift is a uniform amplification change, not gas purity.
- Beam vertex position (median vx, vy) is stable to < 0.4 mm over the experiment.

### Adopted fit on runs 49-133 (`run_blockfit_49_133.sh`, `blockfit_ATT_49_133.txt`)
`angfinal.C` unmodified on runs ≥ 49 (gate pass ≥ 0.9; N_eff 5.58e8 = 80 % of the usable beam). `dd_cmbins.root` restored,
md5 identical. Stable bins vs the all-runs adopted result (`~/Data/C15d_statefit/angfinal.log`):
P1 15-20 41.0 (all 45.3), P2 15-20 8.4 (all 14.7), P2 30-35 2.8 (all 4.2), P1 30-35 2.7 (all 3.3).
P2 forward keeps only 57-67 % of the all-runs value for 80 % of the beam: the early runs feed P2 more than their beam share.
**The 20-25 and 25-30 bins are not measurements here:** the fit swaps the g.s./5/2+ labels (5/2+ = 1976 vs 73 in the two
passes) and P1/P2 flip by a factor 2. The adopted bin model is not stable on a run subset in the region where most of the
data are.

### Event displays of the excess (`hitdump.C`, `mig_events.png`)
Run-15 excess tracks are clean helical arcs (no merging). Most events also show a vertical stripe of noise hits (all radii,
narrow z) at the track's drift time, but g.s. events show it MORE (in/far density 7.7 vs 4.6), so it is generic
signal-induced pickup (stronger in early runs: 168 vs 95 noise hits in the track window), not the discriminant.
Excess tracks in run 15 carry 1.4x more charge per hit than g.s. tracks (843 vs 595); in run 110 equal (492 vs 494).
**Effect 2 remains unexplained.**
