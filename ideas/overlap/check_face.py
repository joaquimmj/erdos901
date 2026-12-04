"""Explicit check of the tied-face lemma: n=6, components A=AHT51 (face: 15 triples, same vertices),
B, C = Fano copies; skeleton sets {A,B} (A through its face), {A,C} (face), {B,C}.  Also the control
with an UNTIED face (a separate 15-triple copy on new vertices) must be 2-colourable."""
from itertools import product
from merge_repad import read, non2col
A = read("aht51.txt"); F = read("aht51_face3.txt"); fano = read("fano.txt")
B = [frozenset(x + 17 for x in e) for e in fano]; C = [frozenset(x + 24 for x in e) for e in fano]
assert all(any(f <= e for f in F) for e in A)
H = [f | b for f, b in product(F, B)] + [f | c for f, c in product(F, C)] + [b | c for b, c in product(B, C)]
H = set(H); assert all(len(e) == 6 for e in H)
print("tied face, edges", len(H), "non-2-colourable:", non2col(list(H)))
F2 = [frozenset(x + 40 for x in f) for f in F]       # same face, but on its own vertices (not tied to A)
H2 = {f | b for f, b in product(F, B)} | {f | c for f, c in product(F2, C)} | {b | c for b, c in product(B, C)}
print("untied control, edges", len(H2), "non-2-colourable:", non2col(list(H2)))
