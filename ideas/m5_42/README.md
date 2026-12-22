# m(5) >= 42: every 5-uniform hypergraph with 41 edges is 2-colourable

**Claim.** Every family of at most 41 five-element sets has a 2-colouring of the points with no set of a single colour. So m(5) >= 42.

**Status.** Computer-assisted proof with exact rational certificates. The certificates are accepted by a checker written from the specification alone,
without access to the code that produced them. It has not been peer reviewed and is not formalised in Lean.

## Check it

    python3 check41.py --threads 4 certs/c_*_41.json

Python 3.9 or later (standard library) and a C++17 compiler. About 10 minutes; v = 23 takes most of it. Expected last line:
`THEOREM PROVED: v = 17..29 all accepted, hence m(5) >= 42`, exit code 0. `python3 test_check41.py` runs the tests of the checker.

## How the proof works

1. *Reduction.* A counterexample with the fewest vertices has every pair of vertices in an edge, hence at most 29 vertices. Smaller ones are padded to 17 vertices. So 13 cases remain: v = 17, ..., 29.
2. *Unknowns.* T[o] counts the ordered quadruples of edges of each intersection type (at most 1062 types up to order).
3. *Inequalities* satisfied by every hypergraph that is not 2-colourable: averages over random cuts, squares (positive semidefinite blocks), a chain colouring argument, and *local cover* inequalities:
   colour s random vertices red, leave h <= 3 free and colour the rest blue. The numbers of edges that are of one colour outside the free set must block all 2^h completions, so any polynomial of degree <= 4
   that is nonnegative on all blocking count vectors has a nonnegative mean.
4. *Certificate.* For each v, a nonnegative rational combination of these inequalities has a negative upper bound: contradiction.

Full statements and proofs: `SPEC41.md`.

## Values (each must be negative; scaled by 2^-100)

| v | value | | v | value |
|---|---|---|---|---|
| 17 | -8.79e-3 | | 24 | -1.51e-6 |
| 18 | -8.01e-3 | | 25 | -4.23e-6 |
| 19 | -1.20e-3 | | 26 | -6.95e-4 |
| 20 | -9.80e-5 | | 27 | -8.64e-4 |
| 21 | -6.19e-5 | | 28 | -3.28e-3 |
| 22 | -1.88e-5 | | 29 | -3.77e-3 |
| 23 | -2.68e-5 | | | |

The margins are small for v = 24 and 25, but the arithmetic is exact, so size does not matter for validity. Only v = 25 uses rows with exp and ln; the checker bounds them with rational numbers rounded in the safe direction.

## Files

`check41.py`, `cover41.cpp` checker; `test_check41.py` its tests; `certs/` certificates; `make/` producer and its own evaluator; `solver/` floating-point search (needs the scripts of `../m5_38`).

## Credit

m(5) >= 41 (40 edges) was announced by J. Aziz on 14 December 2026 (github.com/johnaziz23/property-b-41), with a Lean proof; this proof does not use that result. The use of quadruple counts, greedy paths and panel squares comes from that work.
The chain colouring argument goes back to Cherkashin and Kozik. The upper bound m(5) <= 51 is classical.
