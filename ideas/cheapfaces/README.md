# Components with cheap tied faces (workflow breakthrough-hunt, round 2)

Negative result: no improvement for n = 6..8 (shapes checked below). Code in this folder; logs in `logs/`.

## Lemma: common-colour faces (generalises the round-1 containment faces)

A component (V; C, F): C is u-uniform, F is w-uniform (w < u), both on V. It may enter some skeleton sets
through C (weight u, cost |C|) and others through F (weight w, cost |F|) with ONE colour per component,
as long as **every 2-colouring of V has a colour c in which C and F are both monochromatic**.

That holds iff (i) C is non-2-colourable, (ii) F is non-2-colourable, and (iii) every transversal of F
contains an edge of C (equivalently, every transversal of C contains an edge of F).
Proof: a colouring (R, B) fails iff each class is independent in C or in F. If both are C-independent, C is
2-coloured; if both are F-independent, F is 2-coloured. In the mixed case, one class is an F-transversal
that contains no edge of C.

Consequences: τ(F) ≥ u, and |C| ≥ the number of minimal transversals of F of size exactly u (each of
them must be an edge of C). Containment (round 1, `tau.py`) is a special case. A component with
several faces needs the condition for all of them together; containment faces get that for free.

## Face tables found (all exact and brute-force checked over every colouring)

| component | face | containment (round 1) | common colour (`cface.py`) |
|---|---|---|---|
| triangle (3) | 1 | 2 | 2 |
| Fano (7) | 2 | 7 | 7 |
| Fano (7) | 1 | 3 | 3 |
| Seymour–Toft (23) | 3 | 15 | **14** |
| Seymour–Toft (23) | 2 | 7 | 7 |
| Seymour–Toft (23) | 1 | 4 | 4 |

Joint search (`pairs.py`, exact CP-SAT over all colourings; `cface.py` with a fixed small F):

- (u, w) = (3, 2), v = 7: Pareto front |C| + |F| = 14: (10, 4), (9, 5), (8, 6), (7, 7). |F| = 3 is
  infeasible (τ(F) ≥ 3 forces at least 4 edges). Same front at v = 8 for |F| = 4 (|C| = 10). For F =
  triangle + edge, C5 or K4, the cheapest C has 10 edges with up to 4 extra vertices.
- (u, w) = (4, 3): |F| ≥ 8 (the only 7-edge non-2-colourable triple system is Fano, τ = 3). With F = Fano
  plus a disjoint triple (8 edges), the cheapest C has **26** edges (10 and 11 vertices, optimal). Fano
  plus a triple meeting it: infeasible (τ = 3).

## Skeleton sweeps (`fsweep.py`)

`--table optimistic` gives every weight-u component every face w < u at the LOWER BOUND cost
max(m(w), u) (|F| ≥ τ(F) ≥ u by the lemma). That cost cannot be reached, but it shows which shapes could
gain at all:

- n = 6: no gain even with optimistic faces (`logs/opt_n6.log`, every shape with ≤ 8 components and weights ≤ 6).
- n = 7: optimistic 373 (`logs/opt2_n7.log`). n = 8: optimistic 1029 (`logs/opt2_n8.log`, ≤ 8 components,
  stopped partway through p = 8). **Every** optimistic gain goes through a Fano with a 2-face of cost 3.
  The lemma rules that out: τ(F) ≥ 3 forces |F| ≥ 4, and the exact front is |C| + |F| = 14.

Realistic types (`types_real.json`: containment tables of the triangle, Fano, Seymour–Toft, AHT 51 and the
147 product, the common-colour 14-face of Seymour–Toft, the (3, 2) front and the (4, 3) pair (26, 8)),
with `--table none` (plain components keep no faces), shapes with 1 or 2 face-type members:
- n = 7, ≤ 7 components: best 421 (no gain), `logs/real_n7.log`.
- n = 8, ≤ 6 components: best 1163 (no gain), `logs/real_n8.log`; also the n = 8 record shape
  (5, T, T', 1^k) for T and T' among all weight-3 types, k = 5..7: best 1163, a tie with plain Fanos.
- n = 6: no gain a fortiori (the optimistic table contains every realistic option).

(A first realistic run had a bug: plain components silently kept the optimistic faces. Those logs were
deleted, and `--table` now defaults to `none`.)

## Files
- `fsweep.py`: face-skeleton ILP (generalises `../overlap/wfaces.py`; knapsack DP for set costs, face
  types as `{w: cost}` dicts). Self-check: the n = 8 record shape without faces gives 1163.
- `cface.py`: cheapest common-colour face of a fixed hypergraph (CEGAR: HiGHS + CaDiCaL), brute-force check.
- `pairs.py`: joint (C, F) Pareto search (CP-SAT, every colouring), brute-force check.
- `types_real.json`: face types used in the realistic sweep.
