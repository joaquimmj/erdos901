"""runs naive.cpp on every cover row of the certificates (own symmetrisation; N from its definition)"""
import json, subprocess, os
from fractions import Fraction as F
from itertools import permutations
from math import lcm
here = os.path.dirname(os.path.abspath(__file__)); subprocess.run(["c++", "-O3", "-std=c++17", here + "/naive.cpp", "-o", here + "/naive"], check=True)
for v in (24, 25, 22, 21, 23):
    for o in json.load(open(here + "/../certs/c_%d_41.json" % v))["rows"]:
        if o["f"] != "cov": continue
        h, s = o["h"], o["s"]; b = v - h - s; N = 41 - (s * b + 5) // 6; H = 1 << h; q = {}
        for k, c in o["p"]:
            for pi in permutations(range(h)):
                g = [sum(1 << pi[t] for t in range(h) if u >> t & 1) + H * z for z in (0, 1) for u in range(H)]
                for ex in ((0, H) if s == b else (0,)):
                    kk = tuple(sorted(g[x] ^ ex for x in k)); q[kk] = q.get(kk, 0) + F(c)
        D = lcm(*(x.denominator for x in q.values()))
        inp = "%d %d %d %d\n" % (h, N, len(q), 16 if h < 3 else 5) + "\n".join(" ".join(map(str, (len(k),) + k + (int(c * D),))) for k, c in q.items())
        print("v=%d s=%d b=%d" % (v, s, b), subprocess.run([here + "/naive"], input=inp, capture_output=True, text=True).stdout.strip(), flush=True)
