"""Brute-force tests of degrows.py.
1) identity: on explicit hypergraphs (covers or not) the quadruple expansion equals the direct sum, exactly;
2) on real covers (Fano n=3, 23-edge 4-graph, 51-edge 5-graph) every row of the generated family is >= 0;
3) on 2-colourable hypergraphs some rows of the pair-hypothesis family are < 0 (the tests can fail).
usage: test_degrows.py [nsample]"""
import sys, random, time
import numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from degrows import family, scores
from hgpat import load, fano, patterns, direct
from math import prod

rng = random.Random(1); ns = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 40


def total(H, v, keys, n):
    pat = patterns(H, v); U = np.array(list(pat.keys()), dtype=np.int64); w = np.array(list(pat.values()), dtype=object)
    K = len(H); out = []
    for key in keys:
        s = scores(key, U, K); c = key[0]
        out.append((s * w).sum())
    return out


def run(name, H, n, v, pairs, cover, check_direct=True):
    t = time.time(); K = len(H)
    keys, names = family(n, v, K, pairs)
    sub = rng.sample(range(len(keys)), min(ns, len(keys)))
    tots = total(H, v, [keys[j] for j in sub], n)
    bad = 0; neg = 0
    for j, T in zip(sub, tots):
        c = keys[j][0]; scale = prod(K - q for q in range(c, 4))
        if check_direct and (keys[j][0] <= 2 or K < 30):
            D = direct(H, v, keys[j])
            if T != D * scale: bad += 1; print("MISMATCH", names[j], keys[j][:4], T, D * scale)
        if T < 0: neg += 1
    print(f"{name}: n={n} v={v} K={K} pairs={pairs} rows {len(keys)} sampled {len(sub)} identity-fail {bad} negative {neg}"
          f" ({'must be 0' if cover else 'control'}) {time.time()-t:.0f}s", flush=True)
    return bad, neg


if __name__ == "__main__":
    F = fano(); run("Fano", F, 3, 7, True, True)
    ST = load("seymour_toft.txt"); run("23-edge 4-graph", ST, 4, 11, True, True)
    # 2-colourable controls (all pairs covered by a design-like family? no: use random edges + pair hypothesis rows)
    ctrl = [frozenset(e) for e in [(0, 1, 2), (0, 3, 4), (0, 5, 6), (1, 3, 5), (1, 4, 6), (2, 3, 6)]]   # Fano minus a line: 2-colourable
    run("Fano minus a line (control)", ctrl, 3, 7, True, False)
    if "--big" in sys.argv:
        A = load("aht51.txt"); run("51-edge 5-graph", A, 5, 17, True, True)
        run("51-edge 5-graph + 4 isolated vertices", A, 5, 21, False, True)
        run("51-edge 5-graph minus 8 edges (2-colourable, control)", A[8:], 5, 17, True, False)
