# Late-run loss of fast deuterons (2026-12-29) — where does it happen?

g.s. yield per beam, runs 98-133 / 37-87, falls with deuteron energy (1.00 at 1-2 MeV, ~0.88 at 2-4, 0.75 at 4-5, 0.57 at 5-7).

1. **Not the PID gate, not the fit** (`dumpstages.C`, `stages.py`): tracks on g.s. kinematics at PATTERN level (KE from Brho,
   pattern polar), late/early per beam: S0 (reconstructed) 0.84-0.91 at 2-5 MeV; conditional pass of gate, fit and adopted cuts
   all 1.00 +- 0.02 in both periods. Track size of the survivors (nclusters) identical early/late. The invalid/valid PID ratio
   does not rise in late runs (`pidcount.C`: 0.57 vs 0.54). So the loss is before the PID plane: trigger or pattern recognition.
2. **Above ~5 MeV it is the TRIGGER, in all runs** (`../trig/resp/direct_ke.txt`, `jfit_ke.txt`): downscaled g.s. events fire
   1/10 at KE 4-18 MeV (pulses 0.07-0.99 of threshold) against 97/107 at KE 1-4. Fast deuterons leave the chamber and deposit
   only part of their energy; the recorded ones are a high tail (extra charge from the recoil or pile-up). Direct count
   (no pulse model), relative to KE 1-4: eps ~0.2 (0.1-0.4) at KE >= 5. The single-Gaussian region model cannot describe this
   (it predicts 0.75-0.98).
   ⇒ the adopted g.s. points at theta_cm >= ~27 deg (KE >= 5) are trigger-depleted by a large, poorly known factor (~5).
3. 2-4 MeV: downscaled fired fraction late/early 0.92 +- 0.09, consistent with the 0.88-0.91 deficit being trigger, not
   significant. Pattern-recognition loss not excluded there.
