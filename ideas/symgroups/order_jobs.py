"""Print job list (group files, plus cyc_V pseudo-names for Z_v) sorted by estimated orbit count."""
import glob, json, sys
from math import comb
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from gen_groups import closure
d, n, minv = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
jobs = []
for f in glob.glob(d + "/*.json"):
    g = json.load(open(f))
    if g["v"] >= minv:
        jobs.append((comb(g["v"], n) / len(closure([tuple(x) for x in g["generators"]])), f))
jobs += [(comb(v, n) / v, f"cyc_{v}") for v in range(minv, 22)]
print("\n".join(f for _, f in sorted(jobs)))
