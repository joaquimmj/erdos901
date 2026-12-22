# 43 edges: incomplete

**Nothing follows yet for m(5) >= 44.** `python3 check43.py certs/c_*_43*.json` prints `THEOREM NOT PROVED` and what is missing.

L = sum over the pairs of vertices of codegree^2, an integer in 0..18490 (SPEC43.md, 1.5). "Exact" = certificate in `certs/`, accepted by `check43.py`.

| v | exact | not excluded so far (values z > 0 in floating point: relaxation WITHOUT the new blocks) |
|---|---|---|
| 17, 18, 19, 20, 27, 28, 29 | everything | |
| 21 | L <= 1250 | L >= 1251: z up to 5.9e-7 |
| 22 | L <= 1050 | L >= 1051: z up to 2.1e-6 |
| 23 | L <= 900 and L >= 1351 | 901..1350: being computed with the new blocks |
| 24 | L <= 900 and L >= 1501 | 901..1500: z between 1.0e-7 (1351..1500) and 1.9e-6 with the strongest settings |
| 25 | L <= 1000 and L >= 1251 | 1001..1250: being computed with the new blocks |
| 26 | L <= 820 and L >= 901 | 821..900: z about 4e-8 |

Strongest settings: narrow intervals of L, three-vertex cover cuts with three numbers of red vertices, weighted pair counting (branch `batch/m43b`).

## New: Gram blocks for pairs of edges with labelled vertices (SPEC43.md 4.7)

For an ordered k-tuple x of vertices (k <= 4) let N_p(x) be the number of ordered pairs of edges with a given pattern p at x. The matrix sum_x N_p(x) N_q(x) is positive semidefinite for every hypergraph, it is a function of the counts of 4-tuples of edges, and it was missing from the relaxation.
In floating point it makes a case infeasible that nothing else had closed: v = 25, L in 975..1049, z 1.28e-7 -> -4.8e-8, with one more three-vertex cover cut (checked on sampled vectors only, so far). All open cases are being recomputed with it (branch `batch/m43b`). The first certificates that use it are accepted by `check43.py`: v = 25, 801..900 and 901..1000; v = 23, 1351..1500.
`test_pp.py` compares the formula in `check43.py` with the definition on random hypergraphs.

Seven certificates (v = 25: 0..800; v = 26: 0..750, 751..790, 791..820, 901..930, 931..960, 961..1050) use weighted pair counting, condition (iv) of SPEC43.md 3.6: the optional field "w" of a cover row. `test_weighted.py` tests it against its definition on random hypergraphs and tests `cover43.cpp` against brute force. This condition was not part of the reviews of the 42-edge proof; one separate AI review of it and one of the blocks 4.7 found no error (no human review). The margin of 901..930 is small (-3.1e-8 in the scale of the table) but exact.

z > 0 only means that this relaxation cannot exclude the case. It does not say that a hypergraph exists.

## Tried on the open cases, without success (floating point, scripts in `../solver`)

- Products of all pairs of linear inequalities in the intersection numbers N_j (`rlt.py`; v = 25, L in 975..1049): z 8.281e-7 -> 8.279e-7.
- Edge-criticality, usable because 42 edges are excluded: for every edge e and x in e some edge meets e exactly in x (`crit.py`): none of the 385 rows is violated.
- Cover cuts with four free vertices (`h4.py`; v = 24, sampled): the largest possible violation tends to 0.
- Cover cuts rooted at one edge, degree 3 (`rooted.py`; v = 25): one free vertex (14 positions) and two free vertices (18 positions): none violated.
- Weighted pair counting for the cover vectors: v = 26, L <= 900: z 1.25e-7 -> 1.05e-7.
- Splitting on all the intersection numbers. v = 25, |N_j - 43 c_j| <= 4 with c = (6.13, 30.87, 2.14, 1.98, 0.88), new three-vertex cover cuts with 9, 10 and 11 red vertices (sampled search) until none was found: z 5.51e-7 -> 5.29e-7, still feasible. So no split on the N_j closes v = 25 with these cuts.
  (An earlier version of this page gave 2.8e-7 "with new cuts". That number was only the cap 1.73e-8 w^2 that the rows of the box put on z; `BXS` in `brsolve.py` and `boxz.py` remove it. The rows of a split on L cap z in the same way, so the values in the table compare badly between intervals; their signs are not affected.)
- v = 26 looks different: for L in 850..899 a second split on N_4 (window of width 8 around the optimum) gives z = -1.4e-7 (`split2.py`). One window only, not a proof, and no use for m(5) >= 44 while v = 23, 24, 25 are open.
