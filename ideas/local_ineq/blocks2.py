"""pivot_family of blocks.py with the root anywhere (local2) and the optional third vertex of g.
gvars: 'l' (edge last at q), 'm' (last at q, avoiding i), 'p' (last at the third vertex r, avoiding i and q).
Indicator at pivot i: a_i >= 1 and some g first at i has all its g-statistics >= 1."""
import numpy as np
from itertools import product
from scipy.sparse import csr_matrix
from local import monomials
from local2 import kq

KIND = {"a": "A", "b": "B", "d": "I", "l": "L", "m": "M", "p": "P"}

def groups(dist, cuts):
    for k, c in enumerate(cuts):
        if dist <= c: return k
    return len(cuts)

def family(P, M, rho, pvars="ab", gvars="m", D=None, d0=None, qcuts=(1, 2, 3), rcuts=(1, 2), pivots=None):
    n, W = M.n, M.W; D = D or M.d; d0 = d0 if d0 is not None else M.d0
    three = "p" in gvars; gk = "G3" if three else "G"
    pm = monomials(pvars, 3); gm = monomials(pvars + gvars, 2)
    S = []
    for a in range(D + 1):
        for b in range(D + 1 - a):
            if "d" in pvars:
                for dl in range(max(d0, a + b), D + 1): S.append({"a": a, "b": b, "d": dl})
            else: S.append({"a": a, "b": b})
    U = [dict(zip(gvars, u)) for u in product(*[range(D) for _ in gvars])]
    cond = lambda u: all(u[x] >= 1 for x in gvars)
    ev = lambda mono, val: float(np.prod([val[x] for x in mono])) if mono else 1.
    piv = list(pivots) if pivots is not None else list(range(W)) + (["X"] if -0.5 < rho < W - 0.5 else [])
    ppos = lambda i: rho if i == "X" else i
    qs = []; meta = []
    for i in piv:
        for mono in pm[1:]:
            qs.append(kq(W, rho, {"i": i}, tuple(KIND[x] for x in mono))); meta.append(("p", i, None, mono))
        slots = list(range(W)) + ["X"]
        for q in slots:
            if q == i or ppos(q) <= ppos(i): continue
            rs = [r for r in slots if r != q and r != i and ppos(r) > ppos(q)] if three else [None]
            for r in rs:
                sp = {"i": i, "q": q}
                if three: sp["r"] = r
                cl = (groups(ppos(q) - ppos(i), qcuts), groups(ppos(r) - ppos(q), rcuts) if three else 0)
                for mono in gm:
                    qs.append(kq(W, rho, sp, tuple(KIND[x] for x in mono), gk)); meta.append(("g", i, cl, mono))
    Rm = P.run(qs); mom = {}
    for m, r in zip(meta, Rm):
        if m[0] == "p": mom[m] = r
        else: mom[m] = mom.get(m, 0) + r
    blocks = []
    for i in piv:
        cls = sorted(set(m[2] for m in mom if m[0] == "g" and m[1] == i and m[3] == () and np.abs(mom[m]).max() > 0))
        if not cls and not any(np.abs(mom["p", i, None, mono]).max() > 0 for mono in pm[1:]): continue
        ng, npm, nc = len(gm), len(pm), len(cls)
        Sb = [k for k, s in enumerate(S) if s["b"] >= 1]
        o_psi = ng * nc; o_aux = o_psi + npm; aux = {}
        for k in Sb:
            aux[k, "mu"] = len(aux)
            if S[k]["a"] >= 1: aux[k, "nu"] = len(aux); aux[k, "mu0"] = len(aux)
        nz = o_aux + len(aux); r_, c_, x_, lo = [], [], [], []
        def row(items, b):
            k = len(lo)
            for j, val in items:
                if val: r_.append(k); c_.append(j); x_.append(val)
            lo.append(b)
        for k, s in enumerate(S):
            psi = [(o_psi + e, ev(mono, s)) for e, mono in enumerate(pm)]
            if s["b"] == 0: row(psi, 0.); continue
            a, b = s["a"], s["b"]
            for ci in range(nc):
                for u in U:
                    val = dict(s, **u); ph = [(ng * ci + e, ev(mono, val)) for e, mono in enumerate(gm)]
                    row(ph + [(o_aux + aux[k, "mu"], -1.)], 0.)
                    if a >= 1: row(ph + [(o_aux + aux[k, "nu" if cond(u) else "mu0"], -1.)], 0.)
            if a == 0: row(psi + [(o_aux + aux[k, "mu"], float(b))], 0.)
            else:
                row(psi + [(o_aux + aux[k, "mu0"], float(b))], 0.)
                row(psi + [(o_aux + aux[k, "mu"], b - 1.), (o_aux + aux[k, "nu"], 1.)], 1.)
        A = csr_matrix((x_, (r_, c_)), shape=(len(lo), nz)); C = np.zeros((nz, M.N + 1))
        for ci, cl in enumerate(cls):
            for e, mono in enumerate(gm): C[ng * ci + e] = mom["g", i, cl, mono]
        C[o_psi, 0] = 1.
        for e, mono in enumerate(pm[1:]): C[o_psi + 1 + e] = mom["p", i, None, mono]
        # unused aux (mu0 with no rows) are harmless: their column in A has entries, rows exist for a>=1 always
        blocks.append((A, np.array(lo), C))
    return blocks
