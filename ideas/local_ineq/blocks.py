"""Local 'all-blue edge' inequalities as inner LPs (see theta.py).

Greedy colouring along a random order (root first or last): red unless the vertex completes a red edge.  No edge is red, so some
edge g is all blue; its first vertex i is the last vertex of an edge (a_i >= 1) and its second vertex q is the last vertex of an edge
avoiding i (l'_g >= 1, kind M; the weaker l_g >= 1, kind L, is what blue2.py uses).  Hence  sum_i 1[a_i>=1, exists g first at i
with all g-statistics >= 1] >= 1.  For each pivot i:  sum_{g first at i} phi_{class(g)}(s, u_g) + psi(s) >= that indicator, for all
pivot states s (a, b[, delta = degree of the vertex at i]) and g-states u (l, l', ...).  phi: degree <= 2, psi: degree <= 3."""
import numpy as np
from itertools import product
from scipy.sparse import csr_matrix
from local import monomials

KIND = {"a": "A", "b": "B", "d": "I", "l": "L", "m": "M"}

def pivot_family(P, M, pvars="ab", gvars="l", D=None, d0=None, classes="q", mu0=True, pivots=None, qgroups=None):
    """returns list of blocks (A, lo, C) for all pivots"""
    n, W = M.n, M.W; D = D or M.d; d0 = d0 if d0 is not None else M.d0
    pm = monomials(pvars, 3); gm = monomials(pvars + gvars, 2)
    # pivot states
    S = []
    for a in range(D + 1):
        for b in range(D + 1 - a):
            if "d" in pvars:
                for dl in range(max(d0, a + b, 1 if a + b else 0), D + 1): S.append({"a": a, "b": b, "d": dl})
            else: S.append({"a": a, "b": b})
    U = [dict(zip(gvars, u)) for u in product(*[range(D) for _ in gvars])]
    cond = lambda u: all(u[x] >= 1 for x in gvars)
    ev = lambda mono, val: float(np.prod([val[x] for x in mono])) if mono else 1.
    # queries
    blocks = []; qs = []; meta = []
    piv = pivots if pivots is not None else range(W)
    for i in piv:
        for mono in pm[1:]:
            ks = [KIND[x] for x in mono]; ks = ks * 3 if len(ks) == 1 else [ks[0], ks[1], ks[1]] if len(ks) == 2 else ks
            qs.append(((i, W - 1 - i), tuple(ks), {1: "ggg", 2: "gee", 3: "all"}[len(mono)])); meta.append(("p", i, mono))
        for q in range(i + 1, W):
            for mono in gm:
                ks = [KIND[x] for x in mono]; f = {0: "ggg", 1: "gee", 2: "all"}[len(mono)]
                ks = ["G", "G"] if not ks else ks * 2 if len(ks) == 1 else ks
                qs.append(((i, q - i - 1, W - 1 - q), tuple(["G"] + ks), f)); meta.append(("g", i, q, mono))
    Rm = P.run(qs); mom = {m: r for m, r in zip(meta, Rm)}
    for i in piv:
        qset = [q for q in range(i + 1, W) if np.abs(mom["g", i, q, ()]).max() > 0]
        if not qset: continue
        # classes of q
        if classes == "q": cls = [[q] for q in qset]
        elif classes == "one": cls = [qset]
        elif isinstance(classes, str) and classes.startswith("dist"):     # dist1,2,3,5 : groups of q - i
            cuts = [int(x) for x in classes[4:].split(",")]; cls = []; prev = 0
            for c_ in cuts + [10**9]:
                g = [q for q in qset if prev < q - i <= c_]; prev = c_
                if g: cls.append(g)
        else: cls = [list(g) for g in np.array_split(qset, min(classes, len(qset)))]
        ng, npm = len(gm), len(pm); nc = len(cls)
        Sb = [k for k, s in enumerate(S) if s["b"] >= 1]
        # variable layout
        o_psi = ng * nc; o_aux = o_psi + npm; aux = {}
        for k in Sb:
            aux[k, "mu"] = len(aux)
            if S[k]["a"] >= 1:
                aux[k, "nu"] = len(aux)
                if gvars and mu0: aux[k, "mu0"] = len(aux)
        nz = o_aux + len(aux)
        r, c, x, lo = [], [], [], []
        def row(items, b):
            k = len(lo)
            for j, val in items:
                if val: r.append(k); c.append(j); x.append(val)
            lo.append(b)
        for k, s in enumerate(S):
            psi = [(o_psi + e, ev(mono, s)) for e, mono in enumerate(pm)]
            if s["b"] == 0: row(psi, 0.); continue
            a, b = s["a"], s["b"]
            for ci in range(nc):
                for u in U:
                    val = dict(s, **u); ph = [(ng * ci + e, ev(mono, val)) for e, mono in enumerate(gm)]
                    row(ph + [(o_aux + aux[k, "mu"], -1.)], 0.)
                    if a >= 1:
                        if cond(u): row(ph + [(o_aux + aux[k, "nu"], -1.)], 0.)
                        elif (k, "mu0") in aux: row(ph + [(o_aux + aux[k, "mu0"], -1.)], 0.)
            if a == 0: row(psi + [(o_aux + aux[k, "mu"], float(b))], 0.)
            else:
                row(psi + [(o_aux + aux[k, "mu0" if (k, "mu0") in aux else "mu"], float(b))], 0.)
                row(psi + [(o_aux + aux[k, "mu"], b - 1.), (o_aux + aux[k, "nu"], 1.)], 1.)
        A = csr_matrix((x, (r, c)), shape=(len(lo), nz))
        C = np.zeros((nz, M.N + 1))
        for ci, cl in enumerate(cls):
            for e, mono in enumerate(gm): C[ng * ci + e] = sum(mom["g", i, q, mono] for q in cl)
        C[o_psi] = 0; C[o_psi, 0] = 1.
        for e, mono in enumerate(pm[1:]): C[o_psi + 1 + e] = mom["p", i, mono]
        blocks.append((A, np.array(lo), C))
    return blocks
