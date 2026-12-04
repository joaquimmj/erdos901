#!/usr/bin/env python3
"""Classical transitive groups as generator JSONs (format of search/orbits.py), written to groups/.
PSL(2,p) on p+1 points (p prime, point p = infinity), AGL(1,p) and Frobenius Z_p x| Z_k on p points,
Singer cycle of PG(2,4) and its normaliser Z21 x| Z3 on 21 points."""
import json, os
import designs as d


def psl2(p):
    inf = p; g = next(a for a in range(2, p) if all(pow(a, (p - 1) // q, p) != 1 for q in range(2, p) if (p - 1) % q == 0 and all(q % r for r in range(2, q))))
    t = [(x + 1) % p for x in range(p)] + [inf]
    m = [g * g * x % p for x in range(p)] + [inf]
    s = [inf if x == 0 else (-pow(x, p - 2, p)) % p for x in range(p)] + [0]
    return p + 1, [t, m, s]


def frob(p, k):
    """Z_p x| Z_k (k | p-1): x -> x+1, x -> a x with a of order k."""
    a = next(a for a in range(2, p) if pow(a, k, p) == 1 and all(pow(a, j, p) != 1 for j in range(1, k)))
    return p, [[(x + 1) % p for x in range(p)], [a * x % p for x in range(p)]]


def singer21(frobenius):
    pts, L = d.pg2(4)
    # Singer cycle: multiplication by a primitive element of GF(64) is awkward; use a line-preserving
    # permutation of order 21 found from the full collineation group instead.
    import groups as G
    gens = G.aut(21, L)
    import itertools, random
    rnd = random.Random(1)
    def mul(a, b): return [a[b[i]] for i in range(21)]
    def order(a):
        x, k = a, 1
        while x != list(range(21)): x = mul(a, x); k += 1
        return k
    x = list(range(21))
    while True:
        x = mul(gens[rnd.randrange(len(gens))], x)
        if order(x) == 21: break
    if not frobenius: return 21, [x]
    # the Frobenius x -> x^2 of GF(4) normalises a Singer group: search an element of order 3 normalising <x>
    C = [list(range(21))]
    for _ in range(20): C.append(mul(x, C[-1]))
    Cs = {tuple(c) for c in C}
    y = list(range(21))
    for _ in range(200000):
        y = mul(gens[rnd.randrange(len(gens))], y)
        if order(y) == 3:
            inv = [0] * 21
            for i, j in enumerate(y): inv[j] = i
            if tuple(mul(mul(y, x), inv)) in Cs: return 21, [x, y]
    raise RuntimeError("no normaliser element found")


if __name__ == "__main__":
    os.makedirs("groups", exist_ok=True)
    todo = {f"psl2_{p}": (lambda p=p: psl2(p)) for p in (11, 13, 17, 19, 23)}
    todo.update({f"agl1_{p}": (lambda p=p: frob(p, p - 1)) for p in (19, 23, 29, 31)})
    todo.update({"frob_23_11": lambda: frob(23, 11), "frob_29_7": lambda: frob(29, 7), "frob_29_14": lambda: frob(29, 14),
                 "frob_31_5": lambda: frob(31, 5), "frob_31_10": lambda: frob(31, 10), "frob_31_15": lambda: frob(31, 15),
                 "frob_19_9": lambda: frob(19, 9), "frob_19_6": lambda: frob(19, 6),
                 "singer21": lambda: singer21(False), "singer21_frob": lambda: singer21(True)})
    import groups as G
    for name, f in todo.items():
        v, gens = f()
        json.dump({"v": v, "generators": gens}, open(f"groups/{name}.json", "w"))
        print(name, v, G.order(v, gens))
