"""slow reference for the cover test, from the wording of SPEC42 3.6; tests check42.cov_test / read_row and mutants of cover42.cpp"""
import os, sys, random, itertools, subprocess, tempfile, time, collections
import numpy as np
from fractions import Fraction as F
CH = os.path.abspath("../../exact42/check"); sys.path.insert(0, CH); sys.dont_write_bytecode = True
import check42 as C

def compositions(n, N, _c={}):
    if (n, N) not in _c:
        if n == 1: a = np.arange(N + 1)[:, None]
        else: a = np.concatenate([np.hstack([np.full((len(z), 1), t), z]) for t in range(N + 1) for z in [compositions(n - 1, N - t)]])
        _c[n, N] = a.astype(np.int64)
    return _c[n, N]

def edges(h):       # explicit edges, class c = blue*2^h+U ; vertices 0..h-1 free, 'r'/'b' others
    return [[t for t in range(h) if U >> t & 1] + [col] * (5 - bin(U).count("1")) for col in "rb" for U in range(1 << h)]

def bigN(K, s, b): return K - (s * b // 6 + (s * b % 6 > 0))

def conditions(h, K, s, b, X):
    """-> cover mask, {partial colouring: mask}"""
    E = edges(h); cover = np.ones(len(X), bool); iii = {}
    for col in itertools.product("rbu", repeat=h):
        cnt = [(sum((col[x] if type(x) is int else x) == "r" for x in e), sum((col[x] if type(x) is int else x) == "b" for x in e)) for e in E]
        if "u" not in col: cover &= X[:, [i for i, (r, l) in enumerate(cnt) if 5 in (r, l)]].sum(1) >= 1
        iii[col] = X @ np.array([6 - r * l for r, l in cnt]) <= 6 * K - (s + col.count("r")) * (b + col.count("b"))
    return cover, iii

def group(h, exch):
    out = []
    for pi in itertools.permutations(range(h)):
        for x in ((0, 1) if exch else (0,)):
            out.append([((c >> h) ^ x) * (1 << h) + sum(1 << pi[t] for t in range(h) if c >> t & 1) for c in range(2 << h)])
    return out

def values(h, exch, p, X):    # |G| * p(X), exact python ints if large
    G = group(h, exch); big = max([abs(c) for _, c in p] + [1]) * len(p) * len(G) * max(1, int(X.max())) ** 4 >= 2 ** 62
    val = np.zeros(len(X), object if big else np.int64)
    if big: X = X.astype(object)
    for k, c in p:
        for g in G:
            t = np.full(len(X), c, val.dtype)
            for z in k: t = t * X[:, g[z]]
            val = val + t
    return val

def exe_of(src):
    d = tempfile.mkdtemp(dir="."); e = os.path.join(d, "c"); f = os.path.join(d, "c.cpp"); open(f, "w").write(src)
    subprocess.run(["c++", "-O2", "-std=c++17", "-pthread", f, "-o", e], check=True, capture_output=True); return os.path.abspath(e)

SRC = open(CH + "/cover42.cpp").read()
def mut(a, b): assert SRC.count(a) == 1, a; return SRC.replace(a, b)
MUT = {
 "no iii": mut("if (t > g.r) return;", ""),
 "r-1 (stronger)": mut("if (t > g.r) return;", "if (t > g.r - 1) return;"),
 "r+1 (weaker)": mut("if (t > g.r) return;", "if (t > g.r + 1) return;"),
 "swap s,b": mut("(s + __builtin_popcount(A)) * (b + __builtin_popcount(B))", "(b + __builtin_popcount(A)) * (s + __builtin_popcount(B))"),
 "s+|A| -> s": mut("(s + __builtin_popcount(A))", "(s)"),
 "K+1": mut("6 * K -", "6 * (K+1) -"), "K-1": mut("6 * K -", "6 * (K-1) -"),
 "swap A,B in red weight": mut("6 - (o + a) * c;", "6 - (o + c) * a;"),
 "blue weight a->c": mut("6 - a * (o + c);", "6 - c * (o + a);"),
 "only A=B=0": mut("if (A & B) continue;", "if (A | B) continue;"),
 "only full": mut("if (A & B) continue;", "if ((A | B) != H-1 || (A&B)) continue;"),
 "drop full": mut("if (A & B) continue;", "if ((A | B) == H-1 || (A&B)) continue;"),
 "allow overlap": mut("if (A & B) continue;", ""),
 "o=4-|U|": mut("o = 5 - __builtin_popcount(U)", "o = 4 - __builtin_popcount(U)"),
 "bit order (X canon)": mut("t += g.w[c] * X[c]", "t += g.w[c] * x[c]"),
 "no cover": mut("if (!covers[sup]) return;", ""),
}
def ask(h, N, exch, p, K, s, b, exe=None):
    C._helper[:] = [exe, None] if exe else []
    if not exe: C._helper[:] = [ORIG, None]
    return C.cov_test(h, N, exch, p, K, s, b)
ORIG = exe_of(SRC)
