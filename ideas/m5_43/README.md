# m(5) >= 43: every 5-uniform hypergraph with 42 edges is 2-colourable

**Claim.** Every family of at most 42 five-element sets has a 2-colouring of the points with no set of a single colour. So m(5) >= 43.

**Status.** Computer-assisted proof with exact rational certificates. All 20 files were accepted together by `check42.py`. It has not been reviewed by a mathematician and is not formalised in Lean.
It does not settle the value of m(5) (known: m(5) <= 51), nor Erdős problem 901 on the growth of m(n).

## Check it

    python3 check42.py --threads 4 certs/c_*_42*.json

Python 3.9 or later (standard library) and a C++17 compiler. It takes about half an hour on four cores, mostly for the cover rows with three free vertices. Expected last line:
`THEOREM PROVED: v = 17..29 all accepted, hence m(5) >= 43 (SPEC42.md, section 1)`, exit code 0.
`python3 test_branch.py` and `python3 test_pairs.py` test the parts that are new since the 41-edge proof.

## How the proof works

The method is that of `../m5_42` (41 edges): counts T of ordered quadruples of edges by intersection type, inequalities that hold for every hypergraph that is not 2-colourable, and for each number of vertices v = 17, ..., 29
a nonnegative rational combination of them that is contradictory. Two things are new:

1. *Pair counting in the cover rows* (SPEC42, 3.6 (iii)). Every pair of vertices lies in an edge and an edge covers at most 6 pairs between two disjoint sets, which bounds how many edges can miss a colour class.
2. *Case split* (SPEC42, 1.5 and 3.8). L = the sum over all pairs of vertices of codegree^2 is one integer for one hypergraph. The linear and semidefinite conditions also allow averages of different hypergraphs; the rows
   (L-a)(b-L) >= 0, (L-a)N_j >= 0, (b-L)N_j >= 0 on an interval a <= L <= b remove such averages. It is used for v = 23 (4 intervals) and v = 24 (5 intervals); without it both cases stayed open.

Full statements and proofs: `SPEC42.md`.

## Values (each must be negative; scaled by 2^-100)

| v | L | value | | v | L | value |
|---|---|---|---|---|---|---|
| 17 | all | -5.49e-03 | | 24 | 0 to 900 | -4.14e-05 |
| 18 | all | -4.58e-03 | | 24 | 901 to 1050 | -2.55e-06 |
| 19 | all | -3.79e-06 | | 24 | 1051 to 1250 | -1.33e-06 |
| 20 | all | -1.10e-05 | | 24 | 1251 to 1500 | -1.73e-05 |
| 21 | all | -3.71e-06 | | 24 | 1501 to 17640 | -1.57e-04 |
| 22 | all | -1.33e-06 | | 25 | all | -2.07e-06 |
| 23 | 0 to 950 | -4.55e-05 | | 26 | all | -3.57e-06 |
| 23 | 951 to 1100 | -7.53e-06 | | 27 | all | -3.34e-04 |
| 23 | 1101 to 1300 | -3.76e-06 | | 28 | all | -1.99e-03 |
| 23 | 1301 to 17640 | -1.39e-05 | | 29 | all | -2.88e-03 |

The margins are small for several orders, but the arithmetic is exact, so size does not matter for validity. No certificate uses the rows with exp and ln (3.7).

## What was checked, and what was not

- A second evaluator, written by an AI agent told to use `SPEC42.md` alone and not the checker, gives the same exact fraction for all 20 files.
- Three adversarial passes (by AI agents) on the pair-counting condition and two on the case split (one on the mathematics, one on the program) found no error. No false certificate was accepted among about 85 forged files.
- The same agent verified every cover row (14 distinct polynomials) again with its own exhaustive exact enumeration, up to 7e10 vectors for one polynomial: no violation. Both enumerations follow the same principle (section 6 of the SPEC).
- Replayed on two machines: macOS arm64 (Python 3.9, clang) and Linux x86-64 (Python 3.12, gcc, 31 minutes; workflow `verify-m5-43`).
- An earlier version of the search program accepted some cover rows with three free vertices without really testing them. That was found, the results concerned were withdrawn and recomputed. `check42.py` tests every cover row itself and does not use that program.
- Weak point to keep in mind: both programs implement `SPEC42.md`. If an inequality stated there were wrong, equal values would not show it; that rests on the proofs in the SPEC and on their reviews.
- **Not done:** review by a mathematician, formal proof.

## Files

`check42.py`, `cover42.cpp` checker; `test_*.py` tests of the new parts; `certs/` certificates (`c_v_42.json`, or `c_v_42_a.json` for the case starting at L = a); `make/` producer with its own evaluator;
`solver/` floating-point search (needs the scripts of `../m5_38`); `audit/` scripts of the reviews; `next43/` partial certificates for 43 edges, which prove nothing yet about m(5).

## Credit

m(5) >= 41 (40 edges) was announced by J. Aziz on 14 December 2026 (github.com/johnaziz23/property-b-41), with a Lean proof; this proof does not use that result. The use of quadruple counts, greedy paths and panel squares comes from that work.
The chain colouring argument goes back to Cherkashin and Kozik. The upper bound m(5) <= 51 is classical.
