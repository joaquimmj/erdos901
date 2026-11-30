#!/usr/bin/env bash
# Sanity tests for the checker and constructions. Must all pass before any search.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 - <<'EOF'
import sys; sys.path.insert(0, ".")
from hg import *
from itertools import combinations
def check(name, H, expect_non2col):
    r = proper_coloring(H) is None
    assert r == expect_non2col, f"FAIL {name}"
    print(f"ok  {name:32s} E={len(H):5d} non-2-col={r}")
check("triangle (m(2)=3)", triangle(), True)
check("triangle minus edge", triangle()[:2], False)
check("Fano (m(3)=7)", fano(), True)
for i in range(7):
    check(f"Fano minus edge {i}", fano()[:i] + fano()[i+1:], False)
check("K_9^(5) all 5-sets of 9", complete(5), True)
check("all 5-sets of 8 (v too small)", [frozenset(e) for e in combinations(range(8),5)], False)
P = abbott_moser_product(triangle(), fano())
assert len(P) == 147 and all(len(e) == 6 for e in P)
check("Abbott-Moser 2x3 (m(6)<=147)", P, True)
Q = abbott_hanson(fano(), 5)
assert len(set(Q)) == 51 and all(len(e) == 5 for e in Q) and set(Q) == set(read_edges("constructions/aht51.txt"))
check("Abbott-Hanson 5 from Fano (m(5)<=51)", Q, True)
check("Abbott-Hanson minus an edge", Q[:-1], False)
# S(5,6,12)-like sanity: a 6-set and its complement as the only edges -> 2-colourable
check("two complementary 6-sets", [frozenset(range(6)), frozenset(range(6,12))], False)
# groups: automorphisms of the 23-edge witness, and CEGAR with given groups
import json, subprocess, tempfile
sys.path.insert(0, "search")
from orbits import automorphisms, load_group, elements
ST = read_edges("constructions/seymour_toft.txt")
check("Seymour-Toft (m(4)=23)", ST, True)
A = automorphisms(ST, 11)
assert len(A) == 144
assert sorted({tuple(sorted({g[x] for g in A})) for x in range(11)}) == [(0,1,2,3), (4,5,6), (7,8,9,10)]
assert set(elements(*load_group("groups/seymour_toft_144.json"))) == set(A)
assert len(elements(*load_group("groups/fano_psl27.json"))) == 168
print("ok  Aut(Seymour-Toft) has order 144, orbits 4+3+4")
for n, v, g, want in [(3, 7, "fano_psl27", 7), (4, 11, "seymour_toft_144", 23), (4, 11, "blocks_3_4d4", 23)]:
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([sys.executable, "search/cegar.py", "--n", str(n), "--v", str(v), "--group-file",
                        f"groups/{g}.json", "--time", "120", "--out", d], check=True, capture_output=True)
        r = json.load(open(f"{d}/n{n}_v{v}_{g}_s0.json"))
    assert r["status"] == "optimal" and r["edges"] == want, r
    print(f"ok  CEGAR n={n} v={v} group {g}: optimum {want}")
# LNS must remove a redundant edge added to Fano
with tempfile.TemporaryDirectory() as d:
    write_edges(fano() + [frozenset({0, 1, 2})], d + "/h.txt")
    subprocess.run([sys.executable, "search/lns.py", "--file", d + "/h.txt", "--wmin", "3", "--wmax", "5",
                    "--time", "5", "--step-time", "10", "--out", d], check=True, capture_output=True)
    assert proper_coloring(read_edges(d + "/lns_s0_E7.txt")) is None
print("ok  LNS reduces Fano + 1 edge back to 7 edges")
# direct local search must rediscover a 7-edge 3-uniform hypergraph on 7 vertices
with tempfile.TemporaryDirectory() as d:
    subprocess.run([sys.executable, "search/anneal.py", "--n", "3", "--v", "7", "--edges", "7",
                    "--time", "60", "--out", d], check=True, capture_output=True)
    assert proper_coloring(read_edges(d + "/anneal_n3_v7_s0_E7.txt")) is None
print("ok  local search finds 7 edges for n=3")
# join optimiser: 23 for n=4 (Seymour-Toft is triangle + 4 pairs + 11 edges), and the descent script
with tempfile.TemporaryDirectory() as d:
    subprocess.run([sys.executable, "search/join.py", "--n", "4", "--r", "2", "--w", "8", "--time", "120", "--out", d],
                   check=True, capture_output=True)
    assert proper_coloring(read_edges(d + "/join_n4_r2_w8_E23.txt")) is None
    out = subprocess.run(["bash", "search/descend.sh", "3", "7", "9", "0", "90", d], capture_output=True, text=True).stdout
    assert "m(3,7) <= 7" in out, out
print("ok  join optimum 23 for n=4; descent gives m(3,7) <= 7")
# weighted products (general and symmetric), exact repairs, SAT pruning
run = lambda *a: subprocess.run([sys.executable, *a], check=True, capture_output=True, text=True).stdout
assert "cost 1163" in run("search/wprod.py", "--n", "8", "--weights", "5,3,3,1,1,1,1,1,1")
assert "cost 421" in run("search/sym.py", "--n", "7", "--heavy", "5", "--pairs", "7")
assert "0 repairs" in run("search/repair.py", "constructions/aht51.txt", "--group", "groups/aht51_aut.json", "--radius", "1")
with tempfile.TemporaryDirectory() as d:
    open(d + "/f.txt", "w").write("0 1 2\n0 3 4\n0 5 6\n1 3 5\n1 4 6\n2 3 6\n2 4 5\n0 1 3\n")
    assert "seed 0: 7 edges" in run("search/prune.py", d + "/f.txt", "--out", d)
print("ok  weighted products 1163 and 421, no radius-1 repair of the 51, pruning finds the Fano plane")
print("ALL TESTS PASSED")
EOF
