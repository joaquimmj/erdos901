#!/usr/bin/env python3
"""Adversarial certificates: each one claims something FALSE or malformed; a sound checker must refuse them all.
Writes them to the directory given and runs both checkers on them (normal and -O).  Usage: forge.py DIR"""
import sys, os, json, subprocess
from fractions import Fraction as F
from math import comb
H = os.path.dirname(os.path.abspath(__file__)); D = sys.argv[1]; os.makedirs(D, exist_ok=True); sys.path.insert(0, H)
import check2 as c2
good = json.load(open(H+"/../triples_lp/certs/cert_5_17_39.json"))
def cert(name, n, v, K, mult, raw=None):
    json.dump(dict(n=n, v=v, K=K, claim=f"m({n},{v}) > {K}", mult=mult), open(f"{D}/{name}.json", "w")) if raw is None else open(f"{D}/{name}.json", "w").write(raw)
def short_cell(n, v, K):
    """Q row whose first four cells sum to n-1 and the last four to v-1: the quadratic terms silently vanish."""
    return {f"Q:{n-1},0,0,0,{v-1},0,0,0": "1", "E2": str(F(2*K, n)), "E1": str(-F(2, n))}
cert("shortQ_n3_v7_K7", 3, 7, 7, short_cell(3, 7, 7))                      # false: the Fano plane exists
cert("shortQ_n5_v17_K51", 5, 17, 51, short_cell(5, 17, 51))                # false: the 51-edge hypergraph exists
cert("shortQ_n5_v17_K6188", 5, 17, 6188, short_cell(5, 17, 6188))          # false: the complete hypergraph
cert("nine_cells_C", 3, 7, 7, {"C:0,0,0,0,0,0,0,0,7": "1", "E1": "0"})     # 9 cells, the first 8 empty
cert("bad_sum_C", 3, 7, 7, {"C:0,0,0,0,0,0,0,0": "1"})
cert("negative_mult", 3, 7, 7, {"P:0,3,0,1,1": "-1", "E1": "0"})
cert("negative_U", 3, 7, 7, {"U:3,0,0,0": "0", "U:0,0,0,0": "-1"})
cert("D0", 3, 7, 7, {"D0:3,0,0,0,0,0,0,4": "1"})
cert("I_not_diagonal", 3, 7, 7, {"I1:1,1,0,1,3,1,0,3": "1"})
cert("bad_pair_L", 3, 7, 7, {"L:9": "1"})
cert("unknown_tag", 3, 7, 7, {"E1x": "-1"})
cert("bigneg_P_cells", 3, 7, 7, {"P:0,3,-1,2,2": "1"})
cert("float_K", 5, 17, 39.5, good["mult"])
cert("no_rows", 3, 7, 7, {})
s = json.dumps(good); cert("duplicate_key", 0, 0, 0, 0, raw=s.replace('"E1":', '"E1": "5", "E1":', 1))
# negative multiplier that really forges a proof: -t*(row) with a row strictly positive on the truth
n, v, K = 3, 7, 7; R = c2.Rows(n, v, K)
# minus the trivial row K(K-1)^2 >= 0 (S=S'=empty set), with sum T = K sum N: total < 0 although nothing is excluded
cert("negative_mult_forge", n, v, K, {"Q:3,0,0,0,7,0,0,0": "-1", **{f"L:{i}": str(K*K) for i in R.pairs}})
env = dict(os.environ, OMP_NUM_THREADS="1")
for f in sorted(os.listdir(D)):
    if not f.endswith(".json"): continue
    res = []
    for prog, opt in (("../triples_lp/check_cert.py", []), ("../triples_lp/check_cert.py", ["-O"]), ("check2.py", []), ("check2.py", ["-O"])):
        r = subprocess.run([sys.executable, *opt, os.path.join(H, prog), f"{D}/{f}"], capture_output=True, text=True, env=env, timeout=80)
        res.append("ACCEPTED" if r.returncode == 0 else "crash:"+r.stderr.strip().split("\n")[-1][:45] if r.stderr else "refused")
    print(f"{f:28s} check_cert: {res[0]} | -O: {res[1]} || check2: {res[2]} | -O: {res[3]}")
