#!/usr/bin/env python3
"""C15d normalisation, step 1: per-event FRIBDAQ trigger word and the summed 32-channel scalers, read straight from
the raw a2091 HDF5 (no Spyral code; h5py only). The IC amplitude/pile-up per event come from ATTPCROOT's own IC
summaries (~/C15d_ic/run_XXXX_ic.root, evtid-joined) in step 2.
  word (frib/evt/evt<N>_977): 1 mesh, 2 downscaled IC (unbiased beam sample), 3 both.  scaler ch 4 = ic_sca, 9 = ic_ds.
-> out/run_XXXX_trig.npz     usage: python trig_scalers.py <raw.h5> <outdir>"""
import h5py, numpy as np, sys, re, time
h5, out = sys.argv[1], sys.argv[2]; run = int(re.search(r'run_(\d+)', h5).group(1)); t0 = time.time()
f = h5py.File(h5, 'r')
if 'frib' not in f: print(f'run {run}: NO frib group'); sys.exit(2)
ev = f['frib/evt']; ids, words, bad = [], [], 0
for k in ev.keys():
    if not k.endswith('_977'): continue
    try: words.append(int(ev[k][0])); ids.append(int(k[3:-4]))
    except Exception: bad += 1
ids = np.array(ids, np.int64); words = np.array(words, np.int16); o = np.argsort(ids); ids, words = ids[o], words[o]
S = np.zeros(32, np.int64); nsc = 0; badsc = 0
if 'scaler' in f['frib']:
    sc = f['frib/scaler']
    for k in sc.keys():
        if not k.endswith('_data'): continue
        try: S += sc[k][()].astype(np.int64).reshape(-1)[:32]; nsc += 1
        except Exception: badsc += 1
np.savez_compressed(f'{out}/run_{run:04d}_trig.npz', run=run, evt=ids, word=words, scalers=S, nsc=nsc, bad=bad, badsc=badsc)
print(f'run {run}: {len(ids)} events (bad {bad}), words {np.bincount(words, minlength=4).tolist()}, scaler records {nsc} (bad {badsc}), '
      f'ic_sca {S[4]}, ic_ds {S[9]}, {time.time()-t0:.0f} s')
