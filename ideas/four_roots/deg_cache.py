"""usage: deg_cache.py v K pairs(0/1) [part parts] -> out/deg_{v}_{K}_{pairs}[_{part}].npz  (rows x types, float, unscaled)"""
import sys, os, json, time
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from degrows import family
from degeval import Eval
v, K, pairs = map(int, sys.argv[1:4]); part, parts = (map(int, sys.argv[4:6]) if len(sys.argv) > 5 else (0, 1))
t = time.time(); keys, names = family(5, v, K, bool(pairs)); sel = list(range(part, len(keys), parts))
E = Eval(5, v); R = np.array([E.vec(keys[j], K) for j in sel])
os.makedirs("out", exist_ok=True)
suf = f"_{part}" if parts > 1 else ""
np.savez_compressed(f"out/deg_{v}_{K}_{pairs}{suf}.npz", R=R, keys=json.dumps([keys[j] for j in sel]), names=json.dumps([names[j] for j in sel]))
print(v, K, pairs, R.shape, f"{time.time()-t:.0f}s")
