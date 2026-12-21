# Lower bounds for m(5) from edge quadruples

Status on 22 December 2026.

| Statement | State |
|---|---|
| m(5) >= 38 (no non-2-colourable 5-graph with 37 edges) | exact certificates in `certs/`, checked by `check_m5_38.py`; see `SPEC.md` |
| 41 edges impossible for v = 17..22 and 24..29 | **floating point only**, not proved |
| 41 edges, v = 23 | **open**: the relaxation is still feasible (margin about 4.6e-7) |

So m(5) >= 42 is **not** established here. It needs v = 23, then exact certificates and an independent check.
The local cover cuts used for v = 21, 22, 24, 25 are priced over every admissible configuration, but in floating point.

John Aziz claims m(5) >= 41 (github.com/johnaziz23/property-b-41, 14 December 2026). The path rows (`path.py`) and
the panel blocks (`panel.py`) use ideas from sections 5 and 6 of that work.

## Main files

- `l4e.py`, `gen4.cpp`: types of edge quadruples and base rows.
- `sdp2.py`: semidefinite solver. `l11.py` to `l15.py`: drivers, the last one with all families.
- `psd2.py`, `loc.py`, `panel.py`, `blocks3.py`, `cube.py`, `seg.py`: matrix blocks. `path.py`, `path2.py`, `integ.py`: rows.
- `cover3.py`: local cover cuts for one or two free vertices. `cover4.py` to `cover6.py`: three free vertices, in progress.
- `covreal.py`, `*_test.py`: tests against real non-2-colourable examples and brute force.
- `float41/`: `cb_v_41.pkl`, `cf_v_41.pkl` are floating-point duals with negative bound; `pf_23_41.pkl` is the current point at v = 23.
- `audit1/`, `audit2/`, `redteam/`, `k38/`, `refute41/`: scripts of the internal checks, kept as they were run.

The scripts write caches to `g4/`, which is not stored here. Paths may need adjusting.
