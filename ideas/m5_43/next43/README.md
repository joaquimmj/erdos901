# 43 edges: incomplete

**Nothing follows yet for m(5) >= 44.** `python3 check43.py certs/c_*_43*.json` prints `THEOREM NOT PROVED` and what is missing.

L = sum over the pairs of vertices of codegree^2, an integer in 0..18490 (SPEC43.md, 1.5). "Exact" = certificate in `certs/`, accepted by `check43.py`.

| v | exact | not excluded so far (best value z > 0 in floating point) |
|---|---|---|
| 17, 18, 19, 27, 28, 29 | everything | |
| 20 | L <= 1250 | L >= 1251: running |
| 21 | L <= 1250 | L >= 1251: running |
| 22 | L <= 1050 | L >= 1051: running |
| 23 | L <= 900 and L >= 1501 | 901..1500: z up to 1.8e-6 |
| 24 | L <= 900 and L >= 1501 | 901..1500: z up to 1.8e-6 (1251..1500 running) |
| 25 | L >= 1251 (L <= 800 excluded in floating point only) | 801..1250: z up to 9e-7; with three cover sizes and weighted pair counting still 3.8e-7 on 801..900 |
| 26 | L >= 1051 (700..799 and 950..1049 excluded in floating point only) | 800..949: z about 1e-7; L < 700 not run separately |

z > 0 only means that this relaxation cannot exclude the case. It does not say that a hypergraph exists.

## Tried on the open cases, without success (floating point, scripts in `../solver`)

- Products of all pairs of linear inequalities in the intersection numbers N_j (`rlt.py`; v = 25, L in 975..1049): z 8.281e-7 -> 8.279e-7.
- Edge-criticality, usable because 42 edges are excluded: for every edge e and x in e some edge meets e exactly in x (`crit.py`): none of the 385 rows is violated.
- Cover cuts with four free vertices (`h4.py`; v = 24, sampled): the largest possible violation tends to 0.
- Cover cuts rooted at one edge, degree 3 (`rooted.py`; v = 25): one free vertex, all 14 positions tried: none violated (>= +0.28). Two free vertices: only 3 positions tried: none violated (>= +0.07).
- Weighted pair counting for the cover vectors: v = 26, L <= 900: z 1.25e-7 -> 1.05e-7.
- A box of half-width 4 on all N_j at the hardest point found, with new cuts (`box.py`; v = 25): z stays at 2.8e-7.
