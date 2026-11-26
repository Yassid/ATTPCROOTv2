# C15p — 15C(p,p') and 15C(p,d)14C, a2091 proton-target runs

a2091 runs **0138–0182** are the **proton-target** set: 15C beam on H2 at 300 torr. "Proton or
deuteron" is never a property of the runs — it is the **ejectile**. Both channels live on the same
PID plane: `(p,p')` elastic/inelastic, and `(p,d)` neutron pickup leaving 14C.

## Pipeline

```
reco_batch_C15p.sh      raw HDF5 -> AtPSAMultiFit + AtDirDeDxCleaner + HDBSCAN + AtPIDTask
ic_batch_C15p.sh        raw HDF5 -> unpackFRIB -> icsum  (writes evtid: SEE THE TRAP BELOW)
overnight_hdb_C15p.sh   the whole chain up to the PID plane, for drawing gates
pid/open_gate_draw.sh   the gate GUI       (OUT=, POINTS=, EBEAM=, REFD=, LOCUS_NBX/NBY)
regate_C15p.sh          refit a redrawn gate and print the g.s. / cluster fits
pp/build_explorer_C15p.sh   the explorer, COMPLETE (see the second trap)
```

Constants: **Ebeam 198 MeV** (confirmed; the elastic ridge independently gives 199.8–200.4),
B = −2.85 T, geometry `ATTPC_H300torr_RT`, par `ATTPC.a2091_C15.par`, gas density 3.308e-5.

## ★★ THE WORKING POINT (fixed 2026-11-26) — do not change without re-measuring Ex

| stage | setting | driver |
|---|---|---|
| PSA | `AtPSAMultiFit`, MinSeparation 4, dE/dx from the **integrated** pulse | `rereco_hdbcl_C15p.sh` |
| cleaning | `AtDirDeDxCleaner` **before** the PRA | (`doClean=true` in `C15d/unpackReco_C15d.C`) |
| track finding | **HDBSCAN** (mover: mcs 20, ms 8, eps 10, join 15, overlap .25, gap 40, ang 35) | |
| gain / plane | per-run gain on this reco, `gainmatch_hdbcl_C15p.csv`, `pid/points_hdbcl_C15p.root` | `postreco_mfi_C15p.sh` (C15P_* overrides) |
| gate | `pid/proton_mfi_C15p.json` | |
| fit | GENFIT + CATIMA (eloss + MSC + straggling), backward-seed fix, back-extrapolation | `fit_batch.sh` |
| pile-up veto | drop events with an IC pulse **outside** tb [800,1500] peaking ≥ 1300 | `pp/pileup_veto_C15p.C` |
| Ex | Ebeam 198, IC 979.5–1278.8 single pulse, vz 0–1000, **run 151 dropped** | `pp/ex_pp_C15p.C` |

The whole chain is `chain_hdbcl_C15p.sh` (reco -> post-reco -> fits -> kinematics + Ex), writing
`~/Data/a2091_C15p_{reco,fit}_hdbcl` and `pp/plots_hdbcl/`. Raw data are read in place from
`~/Data/a2091` and never deleted.

**Result:** elastic FWHM **0.449 MeV** (all θ), 0.37–0.39 MeV at θ_lab 65–80°; 147k tracks after cuts.

### Why HDBSCAN and not TriplClust

The 2026-11-23 "mfi" re-reco used MultiFit + **TriplClust**, because TriplClust gives more tracks.
It gave an elastic FWHM of 0.61 MeV — about 2x wider than the July 2026 analysis. Measured on
run_0175, same events, same fitter:

* the **hits are identical** in both recos (502 vs 501 per event, same-pad dz 0.13 ± 0.43 mm);
* TriplClust **splits and truncates protons** (428 hits -> 168 + 159; 796 -> 44 + 140) and sends
  ~210–290 hits per event to noise. The fitter then fits fragments;
* cleaner + HDBSCAN reproduces July's stored tracks hit for hit, and takes the elastic from
  0.72 -> 0.54 MeV (70–72.5°: 0.91 -> 0.39).

**Fewer tracks is expected and correct**: TriplClust over-segments, so its extra tracks are pieces
of the same protons (243k -> 147k). Do not judge a track finder by its count — judge it on Ex.

Ruled out as causes of the resolution loss: floating τ in the PSA, MultiFit MinSeparation 4 vs 8,
the cleaner alone (with TriplClust), the backward-seed fix, and the fitter code (today's code with
July's settings reproduces July's numbers exactly).

### Why CATIMA stays on although Bethe–Bloch looks sharper

On July's reco, CATIMA energy loss widens only the most backward slices (77.5–85°: ~0.26–0.30 ->
0.41 MeV) but moves the elastic centroid from +0.35 to ~+0.13 MeV, i.e. it fixes the energy scale.
CATIMA MSC and straggling cost nothing. The full-range vs spliced CATIMA eloss
(`catimaELossFull`) makes no difference: the two stopping models simply disagree for 1–3 MeV
protons in H2. The agreed fitter is CATIMA with all effects.

### Things that look like problems and are not

* the **gap in the elastic line at θ_lab ≈ 60–65°** is the cross section (a minimum), not the
  gate or the track finder;
* the **second elastic line ~8° forward** (E_eq ≈ 150 MeV) is real contamination, and is mostly
  removed by the pile-up veto — see below.

### The contaminant line and the pile-up veto

A second elastic line sits ~8° forward of the 15C one (beam energy for Ex = 0 ≈ 150 MeV instead
of 198). In Ex(198) it is a diagonal from Ex 4.6 at 25° to 1.4 at 60°. It is the elastic of the
**1372-ADC contaminant**, and it is **not** an IC-tagging problem: in every run except 151, tracks
in the contaminant's IC window are 13–100x richer in this line than tracks in the 15C window.

It enters by **pile-up**. A 15C triggers with a single IC pulse in the counted window
tb [800,1500]; a contaminant ion arrives **later** (tb 1500–2048 of the 2048-bucket IC trace) and
is the one that reacts in the TPC. The later it arrives, the more negative its vz (tb 1570 -> +50,
tb 1890 -> −130). Its pulse is in the trace but outside the counted range, so `npulse == 1` cannot
see it — and the explorer's multiplicity knob does nothing anyway, because the event gate already
demands `npulse == 1`, so the cache never holds `npulse > 1`.

Fix: `pid/icsum_C15p.C` now stores `npfull` (pulses over the whole trace), `oowmax`/`oowtb` (the
largest pulse outside the window). `pp/pileup_veto_C15p.C` joins them on (run, evtid) and sets
`puveto = 1` when `oowmax >= 1300`; `ex_pp_C15p.C` drops those by default (`puVeto=true`).
Measured on the full hdbcl sample (KE 8–30, θ > 20°, vz 0–1000):

| | contaminant peak above continuum | 15C elastic (E_eq 185–215) |
|---|---|---|
| no veto | 788 ± 56 | 21,319 |
| veto | **247 ± 42** (−69 %) | 19,668 (−7.7 %, accidental, Ex-independent) |

The elastic FWHM is unchanged (0.447 MeV). The remaining ~30 % shows no signature in the IC
trace (no early pulse, no baseline shift); it must arrive outside the 2048-bucket window.
The IC summaries with these columns are in `~/Data/a2091_C15p_ic_full`
(`C15P_RAW=/home/yassid/Data/a2091/ C15P_IC=... ./ic_batch_C15p.sh 14 runs_pp_hdb.txt`).

## ★ Trap 1 — the IC join, and why it came back

`pid/gate_events_C15p.C` writes a reco holding only the gated events, **renumbered from zero**. A
fit on that input therefore reports a *gated-file index* as its event number, and every downstream
join on `(run, event, trackID)` mismatches. The cache still fills and the spectrum still looks
plausible, so nothing announces it.

**This has happened twice**: C15d (commit `0d220fc3`, 92 % of 353,860 tracks hidden) and then C15p
(62 % of 18,264), because each workspace keeps its own copy of these macros and a new workspace is
ported from an older, unfixed one.

The fix is five pieces and **all of them are needed**:

| file | what it must do |
|---|---|
| `pid/icsum_C15p.C` | write `evtid` from `AtRawEvent::GetEventID` |
| `pid/gate_events_C15p.C` | `SetEventID` before filling; join the IC on `evtid` |
| `AtReconstruction/AtFitterTask.cxx` | propagate the id through the fit (framework, already in) |
| `dump_kine_C15p.C` | read `GetEventID`, falling back to the tree index for ungated input |
| `pid/make_points_C15p.C` | join on `evtid`, size arrays by the largest event number |

Two guards now make a recurrence visible instead of silent — **keep them when porting**:

* `pp/kin_pp_C15p.C` prints `IC matched : N of M (x %)` and raises a red **IC JOIN BROKEN** alarm
  below 50 %, naming the three things to check.
* `pp/make_explorer_pp_C15p.C` omits the `ic` **and** `npulse` columns together when fewer than
  half the tracks carry a value, and says why. Dropping only `ic` is what let the stale
  multiplicity cut through last time.

`npulse == 0` does **not** mean "no beam" — it means the join never reached that track. The page's
default `npLo = npHi = 1` then discards those silently, which is how a viewer ends up showing a
quarter of its sample.

## ★ Trap 2 — the explorer loses its panels on every rebuild

`pp/make_explorer_pp_C15p.C` produces a **bare** page. The IC panel, the per-run Ex map, the
Ebeam(vz) knob and the control defaults are four *separate* post-processing steps, each silently
lost on a rebuild while the page still looks fine. **Always rebuild through
`pp/build_explorer_C15p.sh`**, which runs all five stages and reports each.

## ★ Trap 3 — do not tighten a gate in Brho

Brho is momentum, so a Brho cut is a cut on ejectile energy and therefore on Ex. Measured here:
tightening to `Brho > 0.898` halved the sample and displaced the g.s. by 0.6 MeV while nearly
doubling its width. A genuine species cut narrows the peak and **leaves the centroid alone** —
watch the g.s. mean, not just the width. For contamination, use fit-quality levers instead:
`chi2ndf`, `maxVtxR`, a minimum `nclusters`.

To identify which band a gate encloses, compare its locus occupancy to the **plane baseline**
((p,p') 28.3 %, (p,d) 4.7 %), never the raw percentage — the raw numbers look ambiguous because
protons are abundant enough that their locus sweeps most of the plane.

## Known gaps

* **run_0180** reconstructs 1 event from a 26 GB raw file, and failed identically in the previous
  analysis. Its `/frib` side is fine (51,790 events), so the failure is purely on `/get`. Cause
  unknown; ~36,000 events.
* **run_0151** is **dropped**. Its raw file has /get 0..39,993 and /frib 0..38,594, but the
  physics shows GET event N = FRIB event N − 1399 throughout the run: the FRIB stream lost its
  FIRST 1,399 events, so the evtid join gives every track the wrong IC value. It could be
  recovered with the −1399 offset; for now `ex_pp_C15p.C` drops it (`dropRuns="151"`).
* The **Ebeam(vz) knob** in the explorer defaults to 11.0 MeV/m, which is the a1975 16C(d,p)-in-D2
  value. It has **not** been measured for 15C+p in H2 at 300 torr — `a1975/D2_UKF/exvz_dp.C` is the
  macro that measures it.
