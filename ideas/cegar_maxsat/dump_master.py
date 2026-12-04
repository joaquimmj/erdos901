"""Dump the first CEGAR master (orbits of n-sets, rows of 300 random balanced colourings
and their G-images, same seed as search/cegar.py) as JSON, to benchmark master solvers.
Usage: python3 dump_master.py N GROUPFILE|cycV OUT.json"""
import sys, json, os
import numpy as np
ROOT = os.environ.get("ERDOS_ROOT") or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "search"))
from orbits import load_group, builtin, orbits, elements

n, f, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]
if f.startswith("cyc"):
    v = int(f[3:]); gens = builtin("cyclic", v)
else:
    v, gens = load_group(f)
orbs = orbits(v, n, gens); group = elements(v, gens); sizes = [len(o) for o in orbs]
allm = np.array([sum(1 << x for x in e) for o in orbs for e in o], dtype=np.uint64)
owner = np.concatenate([np.full(len(o), i) for i, o in enumerate(orbs)])
rng = np.random.default_rng(0); seen = set(); rows = []
for _ in range(300):
    k = v // 2 + int(rng.integers(0, 2))
    c = int(sum(1 << int(s) for s in rng.choice(v, size=k, replace=False)))
    bits = [i for i in range(v) if c >> i & 1]
    for p in group:
        r = sum(1 << p[i] for i in bits)
        if r in seen or ((1 << v) - 1 - r) in seen:
            continue
        seen.add(r); x = allm & np.uint64(r)
        rows.append(sorted(set(int(i) for i in owner[(x == 0) | (x == allm)])))
json.dump({"sizes": sizes, "rows": rows, "v": v, "n": n, "orbits": [o[0] for o in orbs]}, open(out, "w"))
print(len(sizes), len(rows), sum(map(len, rows)) / len(rows))
