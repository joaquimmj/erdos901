#!/usr/bin/env python3
"""New symmetry groups for CEGAR (n = 5 target 50, n = 6 target 146), written
in the groups/*.json format.  Usage: python3 ideas/symgroups/gen_groups.py OUTDIR

A group is an abstract group given by generators on a base set; its action on
the hypergraph's vertices is a disjoint union of orbits, each orbit obtained as
the orbit of some object (point, subset, element by conjugation, subgroup by
conjugation) under the SAME generators, plus fixed points."""
import json, os, sys
from itertools import product


def mul(g, h):          # (g*h)(x) = g(h(x))
    return tuple(g[x] for x in h)


def inv(g):
    r = [0] * len(g)
    for i, x in enumerate(g):
        r[x] = i
    return tuple(r)


def closure(gens, cap=50000):
    e = tuple(range(len(gens[0])))
    seen, q = {e}, [e]
    for g in q:
        for p in gens:
            h = mul(p, g)
            if h not in seen:
                seen.add(h); q.append(h)
                assert len(seen) <= cap
    return q


def orbit_action(gens, start, act):
    """Orbit of `start` under <gens> and each generator as a permutation of it."""
    objs, idx = [start], {start: 0}
    for o in objs:
        for g in gens:
            y = act(g, o)
            if y not in idx:
                idx[y] = len(objs); objs.append(y)
    return [[idx[act(g, o)] for o in objs] for g in gens]


pt = lambda g, x: g[x]
st = lambda g, s: frozenset(g[x] for x in s)
tup = lambda g, s: tuple(g[x] for x in s)
conj = lambda g, h: mul(mul(g, h), inv(g))


def subgroup_conj(G):
    return lambda g, H: frozenset(conj(g, h) for h in H)


def cyc_sub(h):
    e = tuple(range(len(h))); out, x = {e}, h
    while x != e:
        out.add(x); x = mul(h, x)
    return frozenset(out)


def order(h):
    return len(cyc_sub(h))


def combine(acts, fixed=0):
    """acts: list of per-orbit generator lists (same number of generators)."""
    k = len(acts[0])
    gens, off = [[] for _ in range(k)], 0
    for a in acts:
        for j in range(k):
            gens[j] += [off + x for x in a[j]]
        off += len(a[0])
    gens = [g + list(range(off, off + fixed)) for g in gens]
    return off + fixed, [g for g in gens if g != list(range(off + fixed))]


# ---- base groups -----------------------------------------------------------
def gl32():
    """GL(3,2) on the 7 nonzero vectors of F_2^3 (as ints 1..7 -> 0..6), and the
    inverse-transpose action (lines, indexed by their normal vector)."""
    vecs = list(range(1, 8))
    def app(M, v):   # M: 3 rows as bitmasks; (Mv)_i = <row_i, v>
        return sum(((bin(M[i] & v).count("1") & 1) << i) for i in range(3))
    def tr(M):
        return [sum(((M[j] >> i) & 1) << j for j in range(3)) for i in range(3)]
    def minv(M):
        for N in product(range(8), repeat=3):
            if all(app(M, app(list(N), v)) == v for v in vecs):
                return list(N)
    Ms = [[0b010, 0b100, 0b011], [0b001, 0b011, 0b100]]  # two generators
    gp = [tuple(app(M, v) - 1 for v in vecs) for M in Ms]
    gl = [tuple(app(tr(minv(M)), v) - 1 for v in vecs) for M in Ms]
    return gp, gl


def agl1(p, d):
    r = next(g for g in range(2, p) if len({pow(g, k, p) for k in range(p - 1)}) == p - 1)
    m = pow(r, (p - 1) // d, p)
    gens = [tuple((x + 1) % p for x in range(p))]
    if d > 1:
        gens.append(tuple(m * x % p for x in range(p)))
    return gens


def gf_affine(q, poly, d, translations=True):
    """Affine group of F_{2^k} (q = 2^k, poly = modulus bitmask) with
    multiplications by the subgroup of order d of F_q^*."""
    k = q.bit_length() - 1
    def gmul(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            b >>= 1; a <<= 1
            if a >> k & 1: a ^= poly
        return r
    w = next(a for a in range(2, q) if len({_pow(gmul, a, j) for j in range(q - 1)}) == q - 1)
    m = _pow(gmul, w, (q - 1) // d)
    gens = [tuple(x ^ (1 << i) for x in range(q)) for i in range(k)] if translations else []
    if d > 1:
        gens.append(tuple(gmul(m, x) for x in range(q)))
    return gens


def _pow(gmul, a, j):
    r = 1
    for _ in range(j):
        r = gmul(r, a)
    return r


def agl_f9(d):
    """Z_3^2 x| Z_d (d | 8) on F_9 = F_3[i]/(i^2+1); points a+3b."""
    def m(x, y):  # (a+bi)(c+di)
        a, b, c, e = x % 3, x // 3, y % 3, y // 3
        return (a * c - b * e) % 3 + 3 * ((a * e + b * c) % 3)
    w = 1 + 3 * 1  # 1+i has order 8 in F_9^*
    g = 1
    for _ in range(8 // d):
        g = m(g, w)
    gens = [tuple((x % 3 + 1) % 3 + 3 * (x // 3) for x in range(9)),
            tuple(x % 3 + 3 * ((x // 3 + 1) % 3) for x in range(9))]
    if d > 1:
        gens.append(tuple(m(g, x) for x in range(9)))
    return gens


def sym(n):
    return [tuple([1, 0] + list(range(2, n))), tuple((i + 1) % n for i in range(n))]


def build():
    G = {}
    # cyclic and dihedral on v points (one orbit)
    for v in range(13, 22):
        r = tuple((i + 1) % v for i in range(v)); s = tuple((-i) % v for i in range(v))
        G[f"dih_{v}"] = combine([orbit_action([r, s], 0, pt)])
    # Z_k / dihedral D_k diagonal on several k-blocks (+ fixed points)
    for k, blocks in ((7, 2), (7, 3), (5, 3), (5, 4), (6, 3), (8, 2), (4, 4), (9, 2), (10, 2), (6, 2), (8, 2)):
        r = tuple((i + 1) % k for i in range(k)); s = tuple((-i) % k for i in range(k))
        for f in range(0, 4):
            v = k * blocks + f
            if v <= 21:
                G[f"z{k}x{blocks}_f{f}"] = combine([orbit_action([r], 0, pt)] * blocks, f)
                G[f"d{k}x{blocks}_f{f}"] = combine([orbit_action([r, s], 0, pt)] * blocks, f)
    # Z_k on blocks with a block swap (wreath-like Z_k x Z_2 on 2 blocks)
    for k in (7, 8, 9, 10):
        for f in range(0, 4):
            v = 2 * k + f
            if v <= 21:
                rot = [(i + 1) % k for i in range(k)] + [k + (i + 1) % k for i in range(k)]
                sw = [k + i for i in range(k)] + list(range(k))
                rot2 = [(i + 1) % k for i in range(k)] + [k + (i - 1) % k for i in range(k)]
                G[f"z{k}swap_f{f}"] = (v, [rot + list(range(2 * k, v)), sw + list(range(2 * k, v))])
                G[f"z{k}twist_f{f}"] = (v, [rot2 + list(range(2 * k, v)), sw + list(range(2 * k, v))])
    # Frobenius Z_p x| Z_d diagonal on several copies (+ fixed)
    for p, d, blocks in ((7, 3, 2), (7, 2, 2), (7, 6, 2), (7, 3, 3), (5, 4, 3), (5, 2, 3), (5, 4, 4), (5, 2, 4)):
        for f in range(0, 4):
            v = p * blocks + f
            if v <= 21:
                G[f"frob{p}_{d}x{blocks}_f{f}"] = combine([orbit_action(agl1(p, d), 0, pt)] * blocks, f)
    # GL(3,2) = PSL(2,7): points, lines, Sylow-7 (8), flags (21)
    gp, gl = gl32()
    both = [tuple(a) + tuple(7 + x for x in b) for a, b in zip(gp, gl)]   # on 14
    els = closure(gp)
    assert len(els) == 168
    s7 = cyc_sub(next(h for h in els if order(h) == 7))
    a_pts = orbit_action(gp, 0, pt)
    a_lin = orbit_action(gl, 0, pt)
    a_syl = orbit_action(gp, s7, subgroup_conj(els))
    for f in range(0, 8):
        if 14 + f <= 21:
            G[f"psl27_pl_f{f}"] = combine([a_pts, a_lin], f)
            G[f"psl27_pp_f{f}"] = combine([a_pts, a_pts], f)
        if 15 + f <= 21:
            G[f"psl27_p8_f{f}"] = combine([a_pts, a_syl], f)
    G["psl27_ppp"] = combine([a_pts, a_pts, a_pts])
    G["psl27_plp"] = combine([a_pts, a_lin, a_pts])
    # with polarity (order 336) on points + lines
    pol = list(range(7, 14)) + list(range(7))
    for f in range(0, 8):
        if 14 + f <= 21:
            v = 14 + f   # raw labels: point p and line with normal p are both index p-1
            G[f"psl27pol_pl_f{f}"] = (v, [list(g) + list(range(14, v)) for g in both] + [pol + list(range(14, v))])
    # flags of the Fano plane (21): point p on line with normal u iff <p,u> = 0
    flags = [(p, u) for p in range(1, 8) for u in range(1, 8) if bin(p & u).count("1") % 2 == 0]
    fi = {fl: i for i, fl in enumerate(flags)}
    G["psl27_flags"] = (21, [[fi[(a[p - 1] + 1, b[u - 1] + 1)] for (p, u) in flags] for a, b in zip(gp, gl)])
    # A5 / S5 on 5, 6 (Sylow-5), 10 (pairs), 15, 20
    for name, gens in (("a5", [(1, 2, 0, 3, 4), (0, 1, 3, 4, 2)]), ("s5", sym(5))):
        els = closure([tuple(g) for g in gens])
        s5 = cyc_sub(next(h for h in els if order(h) == 5))
        acts = {5: orbit_action(gens, 0, pt), 6: orbit_action(gens, s5, subgroup_conj(els)),
                10: orbit_action(gens, frozenset((0, 1)), st)}
        if name == "a5":
            acts[15] = orbit_action(gens, (1, 0, 3, 2, 4), conj)
            acts[20] = orbit_action(gens, (1, 2, 0, 3, 4), conj)
            acts[12] = orbit_action(gens, (1, 2, 3, 4, 0), conj)
        for combo in ((5, 10), (6, 10), (5, 6, 6), (15,), (5, 15), (6, 15), (20,), (10, 10), (6, 6, 6),
                      (5, 5, 5), (5, 5, 6), (12,), (12, 6), (5, 12), (6, 12)):
            if all(c in acts for c in combo):
                for f in range(0, 4):
                    v = sum(combo) + f
                    if 13 <= v <= 21:
                        G[f"{name}_{'_'.join(map(str, combo))}_f{f}"] = combine([acts[c] for c in combo], f)
    # affine groups over F_16, F_8, F_9
    for d in (1, 3, 5, 15):
        for f in range(0, 3):
            G[f"agl16_{d}_f{f}"] = combine([orbit_action(gf_affine(16, 0b10011, d), 0, pt)], f)
    for d in (1, 7):
        a8 = orbit_action(gf_affine(8, 0b1011, d), 0, pt)
        for f in range(0, 6):
            G[f"agl8_{d}x2_f{f}"] = combine([a8, a8], f)
    for d in (1, 2, 4, 8):
        a9 = orbit_action(agl_f9(d), 0, pt)
        for f in range(0, 4):
            G[f"agl9_{d}x2_f{f}"] = combine([a9, a9], f)
        for f in range(5, 13):
            G[f"agl9_{d}_f{f}"] = combine([a9], f)
    # S3 x GL(3,2) on 3 x 7 (subgroups of the automorphism group of the 147)
    s3 = sym(3)
    for nm, A, B in (("s3", s3, gp), ("z3", [s3[1]], gp), ("s3f21", s3, agl1(7, 3)), ("z3f21", [s3[1]], agl1(7, 3)),
                     ("s3z7", s3, agl1(7, 1))):
        gens = [tuple(a[i] * 7 + x for i in range(3) for x in range(7)) for a in A] + \
               [tuple(i * 7 + b[x] for i in range(3) for x in range(7)) for b in B]
        G[f"{nm}_x_7"] = (21, [list(g) for g in gens])
    return G


if __name__ == "__main__":
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    G = build()
    k = 0
    for name, (v, gens) in G.items():
        gens = [list(map(int, g)) for g in gens]
        assert all(sorted(g) == list(range(v)) for g in gens), name
        if 13 <= v <= 21 and gens:
            json.dump({"v": v, "generators": gens}, open(os.path.join(out, name + ".json"), "w")); k += 1
    print(k, "groups")
