"""General placement queries (root anywhere).  The W = v-1 non-root vertices occupy slots 0..W-1 in uniformly random order;
the root sits at a fixed half-integer position rho (rho = -0.5: root first, rho = W-0.5: root last, rho = r-0.5: root at
absolute position r).  Special slots carry names; the name 'X' denotes the root itself (used when the pivot is the root).
A kind = (must, mustnot, (lo, hi)): the edge contains the vertices named in must, avoids those in mustnot, and all its other
vertices lie strictly between lo and hi (names or None for -inf/+inf).  Every special strictly outside (lo, hi) is avoided."""
import numpy as np
from local import Place as _Place, RLP, can, monomials, filt

KD = {   # pivot i, second vertex q, third vertex r of g ; p: an arbitrary marked slot
    "A": ({"i"}, set(), (None, "i")), "B": ({"i"}, set(), ("i", None)), "I": ({"i"}, set(), (None, None)),
    "G": ({"i", "q"}, set(), ("q", None)), "G3": ({"i", "q", "r"}, set(), ("r", None)),
    "L": ({"q"}, set(), (None, "q")), "M": ({"q"}, {"i"}, (None, "q")), "J": ({"q"}, set(), (None, None)),
    "P": ({"r"}, {"i", "q"}, (None, "r")), "Y": ({"p"}, set(), (None, None)),
    "Ain": ({"i"}, set(), (None, "c")), "Sin": (set(), {"c"}, (None, "c")), "Sout": (set(), set(), ("cm", None)),
}

def gquery(W, rho, spec, kinds, f):
    """spec: dict name -> slot (int) or 'X' (the root).  returns a query for local.Place.run"""
    pos = {k: (rho if v == "X" else v) for k, v in spec.items()}
    sl = sorted(set(v for k, v in spec.items() if v != "X"))          # special slots
    names = [k for k in spec if spec[k] != "X"]
    bnd = sorted(set(sl) | {rho})
    edges = [-np.inf] + bnd + [np.inf]; zones = []
    for a, b in zip(edges[:-1], edges[1:]):
        cap = sum(1 for s in range(W) if a < s < b and s not in sl); zones.append((a, b, cap))
    specs = []
    for kn in kinds:
        must, mnot, (lo, hi) = KD[kn]; lo = -np.inf if lo is None else pos[lo]; hi = np.inf if hi is None else pos[hi]
        mu = 0; mn = 0
        for j, nm in enumerate(names):
            if nm in must: mu |= 1 << j
            elif nm in mnot or not (lo < spec[nm] < hi): mn |= 1 << j
        zm = sum(1 << z for z, (a, b, c) in enumerate(zones) if lo <= a and b <= hi)
        xm = any(spec.get(nm) == "X" for nm in must); xn = any(spec.get(nm) == "X" for nm in mnot)
        rok = 2 if xm else 0 if xn else int(lo < rho < hi)
        mp = sorted(pos[nm] for nm in must)
        if kn in ("G", "G3") and [pos[nm] for nm in ("i", "q", "r") if nm in must] != mp: zm = 0; rok = 0 if xm else rok   # order i<q<r violated
        specs.append((mu, mn, zm, rok))
    return ("G", tuple(z[2] for z in zones), len(names), tuple(specs), f)

class Place(_Place):
    def run(s, queries):
        import os, hashlib, subprocess
        from local import H
        n, W = s.n, s.W; key = hashlib.md5(repr(("v2", n, W, s.ot, queries)).encode()).hexdigest()
        p = os.path.join(H, "cache", key + ".npy")
        if os.path.exists(p): return np.load(p)
        lines = ["%d %d %d" % (n, W, len(s.ot))] + ["%d %d %d %d %d" % t for t in s.ot] + [str(len(queries))]
        for _, caps, k, sp, f in queries:
            lines.append("%d %d %s %s" % (k, len(caps), " ".join(map(str, caps)), " ".join("%d %d %d %d" % x for x in sp)))
        out = subprocess.run([os.path.join(H, "place")], input="\n".join(lines).encode(), capture_output=True, check=True).stdout
        P = np.frombuffer(out, dtype=np.float64).reshape(len(queries), len(s.ot)); R = np.zeros((len(queries), s.M.N + 1))
        fm = {}
        for j, q in enumerate(queries):
            f = q[4]
            if f not in fm: fm[f] = np.array([filt(t, f, n) for t in s.ot])
            np.add.at(R[j], 1 + s.ix[fm[f]], P[j, fm[f]])
        os.makedirs(os.path.dirname(p), exist_ok=True); np.save(p, R); return R

def kq(W, rho, spec, mono, g=None):
    """query for E[ sum over g of kind g (or no g) of the monomial (tuple of kind names) ]"""
    ks = list(mono)
    if g is None:
        if not ks: return None
        ks = ks * 3 if len(ks) == 1 else [ks[0], ks[1], ks[1]] if len(ks) == 2 else ks
        return gquery(W, rho, spec, tuple(ks), {1: "ggg", 2: "gee", 3: "all"}[len(mono)])
    ks = [g, g] if not ks else ks * 2 if len(ks) == 1 else ks
    return gquery(W, rho, spec, tuple([g] + ks), {0: "ggg", 1: "gee", 2: "all"}[len(mono)])
