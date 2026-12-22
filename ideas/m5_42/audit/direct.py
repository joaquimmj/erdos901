"""End-to-end test of the certificates that use only A, B0, B1, loc: value of the whole certificate on a hypergraph H computed
 (1) from the DEFINITIONS (all pairs, all sets S; no types, no folding), (2) as sum c[o] T[o] of the checker. Usage: direct.py v"""
import json, subprocess, sys, tempfile
from fractions import Fraction as F
from math import comb, perm
from common import *
v = int(sys.argv[1]); X = K41.Ctx(v, 41)
cert = json.load(open(os.path.join(HERE, "../certs/c_%d_41.json" % v)))
assert not cert["rows"]
blocks = [K41.read_block(X, o, cert["covering"], str(i)) for i, o in enumerate(cert["blocks"])]
def fold(K):
    c = [F(0)] * X.n; X.K = K
    K41.fold_rows(X, [(K41.num(m, ""), K41.eq(X, tuple(s))) for s, m in cert["eq"]], c)
    return c
cb = [F(0)] * X.n; K41.fold_blocks(X, blocks, cb)
exe = os.path.join(tempfile.mkdtemp(), "locdir")
subprocess.run(["c++", "-O3", "-march=native", "-std=c++17", os.path.join(HERE, "locdir.cpp"), "-o", exe], check=True)
base = 6 ** np.arange(4)
def Zmat(den, Z):
    M = np.zeros((1296, 1296))
    for (p, q), z in Z.items():
        if sum(p) == sum(q) == 5: M[int(np.dot(p, base)), int(np.dot(q, base))] = float(F(z, den))
    return M
def direct(H, dmin):
    H = [sorted(e) for e in H]; K = len(H); A = np.zeros((K, v), int)
    for i, e in enumerate(H): A[i, e] = 1
    I = A @ A.T; out = {}
    mats = {}
    for f, par, den, Z in blocks:
        if f == "A": mats.setdefault(par[0], []).append((par[1], Zmat(den, Z)))
        elif f == "B0":
            N = [int((I == i).sum()) for i in range(6)]; out["B0"] = float(sum(F(z, den) * N[p] * N[q] for (p, q), z in Z.items()))
        elif f == "B1":
            u = {(i, p): sum(((A[a] * A[b] if p == 0 else A[a] * (1 - A[b])) for a in range(K) for b in range(K) if I[a, b] == i), np.zeros(v, int)) for i in range(6) for p in (0, 1)}
            cen = {k: (int(x.sum()), x) for k, x in u.items()}
            out["B1"] = float(sum(F(z, den) * (int(cen[p][1] @ cen[q][1]) - F(cen[p][0] * cen[q][0], v)) for (p, q), z in Z.items()))
    s = 0.
    for a in range(K):
        for b in range(K):
            i = I[a, b]; reg = A[a] + 2 * A[b]; cell = [np.flatnonzero(reg == q) for q in range(4)]
            d = tuple(len(x) for x in cell)
            if d not in mats: continue
            occ = np.stack([A[:, x].sum(1) for x in cell]); key = base @ occ
            t = [A[:, x] @ A[:, x].T - (np.outer(o, o) / len(x) if len(x) else 0) for x, o in zip(cell, occ)]
            for R, M in mats[d]:
                g = np.ones((K, K))
                for q in R: g = g * t[q]
                s += (M[np.ix_(key, key)] * g).sum()
    out["A"] = s
    inp = ["%d %d %d" % (v, K, dmin)] + [" ".join(map(str, e)) for e in H]
    L = [(par, den, Z) for f, par, den, Z in blocks if f == "loc"]; inp.append(str(len(L)))
    for (sz, e, R, mode), den, Z in L:
        inp.append("%d %d %d %d %d" % (sz, e, sum(1 << q for q in R), mode, len(Z)))
        inp += ["%d %d %.17g" % (np.dot(p, base), np.dot(q, base), float(F(z, den))) for (p, q), z in Z.items()]
    r = subprocess.run([exe], input="\n".join(inp), capture_output=True, text=True, check=True).stdout.split()
    out["loc0"], out["loc1"] = map(float, r); return out
def show(name, H):
    K = len(H); cov = covering(H, v); nc = noncol(H, v); T = Tvec(X, H)
    e = sum(a * b for a, b in zip(fold(K), T)); viaT = sum(a * b for a, b in zip(cb, T)); D = direct(H, X.dmin); tot = sum(D.values())
    c = [a + b for a, b in zip(cb, fold(K))]; X.K = 41
    print("v=%d %-22s K=%d covering=%s non2col=%s | EQ=%s | definition %s total %.10e | via types %.10e rel.gap %.1e" % (v, name, K, cov, nc, e, {k: "%.3e" % x for k, x in D.items()}, tot, float(viaT), abs(tot - float(viaT)) / max(map(abs, D.values()))), end=" ")
    if K == 41: print("| VALUE bound %.4e >= c.T: %s" % (float(X.value(c)), X.value(c) >= viaT), end="")
    print(flush=True)
if __name__ == "__main__":
    H0, v0 = lift(FANO, 7); rng = random.Random(5)
    if v == v0: show("toft", sorted(H0, key=sorted))
    else: show("toft+cover", sorted(cover(H0, v0, v, 1), key=sorted))
    all5 = list(map(frozenset, combinations(range(v), 5)))
    show("random 41", rng.sample(all5, 41))
    show("toft minus 10", rng.sample(sorted(H0, key=sorted), 41))
