#!/usr/bin/env python3
"""Automorphism groups (generators on the points) of incidence structures, via igraph/bliss.
Usage: python3 groups.py NAME  -> writes groups/NAME.json in the format of search/orbits.py."""
import json, os, sys
import igraph
import designs as d


def aut(v, blocks, fixed_sets=()):
    """Generators of the group of permutations of 0..v-1 preserving `blocks` and each set in fixed_sets."""
    B = [sorted(b) for b in blocks]
    edges = [(p, v + j) for j, b in enumerate(B) for p in b]
    color = [0] * v + [1] * len(B)
    for k, S in enumerate(fixed_sets):          # mark each fixed set with a coloured gadget vertex
        for T in (S if isinstance(S, list) else [S]):   # a list of sets shares one colour (may be permuted)
            g = len(color); color.append(2 + k)
            edges += [(p, g) for p in T]
    G = igraph.Graph(n=len(color), edges=edges)
    gens = [list(p[:v]) for p in G.automorphism_group(color=color)]
    return gens or [list(range(v))]


def order(v, gens, cap=10**7):
    seen = {tuple(range(v))}; frontier = list(seen)
    while frontier and len(seen) < cap:
        nxt = []
        for x in frontier:
            for g in gens:
                y = tuple(g[i] for i in x)
                if y not in seen: seen.add(y); nxt.append(y)
        frontier = nxt
    return len(seen)


def build(name):
    pts, L = d.pg2(4)
    H = d.meets(L, 6, {0, 2})
    if name == "pgaml34": return 21, aut(21, L)
    if name == "hyp_aut": return 21, aut(21, H)
    if name == "pgaml34_pt": return 21, aut(21, L, [{0}])
    if name == "pgaml34_line": return 21, aut(21, L, [L[0]])
    if name == "pgaml34_hyp": return 21, aut(21, L, [H[0]])
    if name == "pgaml34_baer": return 21, aut(21, L, [d.meets(L, 7, {1, 3})[0]])
    B = d.meets(L, 7, {1, 3}); P = next([a, b, c] for a in B for b in B if not a & b
                                          for c in B if not (a | b) & c)
    if name == "baer3": return 21, aut(21, L, P)
    if name == "baer3set": return 21, aut(21, L, [P])
    if name == "hyp_pt": return 21, aut(21, L, [H[0], {min(set(range(21)) - H[0])}])
    if name == "line_pt": return 21, aut(21, L, [L[0], {min(L[0])}])
    if name == "line_line": return 21, aut(21, L, [L[0], L[1]])
    if name == "hyp_line": return 21, aut(21, L, [H[0], next(l for l in L if not l & H[0])])
    raise SystemExit(f"unknown {name}")


if __name__ == "__main__":
    name = sys.argv[1]
    v, gens = build(name)
    print(name, "v", v, "order", order(v, gens))
    os.makedirs("groups", exist_ok=True)
    json.dump({"v": v, "generators": gens}, open(f"groups/{name}.json", "w"))
