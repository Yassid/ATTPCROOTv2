# 15C(d,d') track + fit + selection efficiency from the simulation (2026-12-23)

The 11 simulated Ex points (`macro/Simulation/ATTPC/C15_dd`, gain 1.5e5, 20k events each) fitted with EXACTLY the data
production GENFIT+CATIMA arguments (`fit_sim.sh`, from `../fit_batch.sh`; sim par file, gain matching off), ~6 min for all.
`effsim.C`: denominator = primary deuteron with true vz 300–900 in the true θ_cm bin; numerator = best fitted track
passing the adopted selection (χ²/ndf < 5, keXtr 0.5–18, fitted vz 300–900, finite Ex, data transforms).
`eff/exXX.XX.txt`: eff_true (true θ_cm bin) and eff_reco (reconstructed bin, migration included).

| Ex | 10–15 | 15–20 | 20–25 | 25–30 | 30–35 |
|---|---|---|---|---|---|
| 0.00 | 0.63 | 0.99 | 0.97 | 1.00 | 0.97 |
| 4.43 | 0.75 | 0.98 | 0.95 | 0.94 | 1.00 |
| 4.93 | 0.79 | 1.00 | 0.95 | 0.95 | 0.99 |
| 5.98 | 0.82 | 1.00 | 0.95 | 0.97 | 0.97 |
| 6.68 | 0.91 | 0.96 | 0.92 | 0.96 | 0.98 |

Flat 0.92–1.00 except θ_cm 10–15°, where the KE > 0.5 MeV cut removes slow deuterons (g.s. 0.63). Use eff_true:
with the data transforms the simulation's Ex sits +0.65 MeV high (it is not calibrated like the data), so its bin
migration is not representative. Statistical errors 0.01–0.03.
Traps: the simulation's event header carries EventID −1 (dump_kine_C15d writes event = −1): match by tree index;
consecutive entries (beam step / reaction step) repeat the same tracks — count per entry, as acceptance3d_C15dd.C.
