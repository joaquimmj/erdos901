#!/usr/bin/env python3
"""Write the window lists used in the second round (structured large windows + random edge unions)."""
import os, random, sys
sys.path.insert(0, "/home/user/erdos901"); import hg
HERE = os.path.dirname(os.path.abspath(__file__))
rng = random.Random(1)


def rand_windows(H, k, size, nedges):
    v = max(map(max, H)) + 1; out = []
    while len(out) < k:
        W = set()
        for e in rng.sample(H, nedges): W |= e
        if len(W) > size: continue
        W |= set(rng.sample([x for x in range(v) if x not in W], size - len(W)))
        out.append(sorted(W))
    return out


def dump(L, path):
    with open(path, "w") as f:
        for w, l in L: f.write(",".join(map(str, sorted(set(w)))) + " # " + l + "\n")


H = hg.read_edges("/home/user/erdos901/constructions/wprod1163.txt")
A, B, C, S = list(range(17)), list(range(17, 24)), list(range(24, 31)), list(range(31, 37))
L = [(B + C + S, "BC+all singles"), (A + S[:3], "A+s345"), (A + S[:4], "A+s3456"), (A + S[2:], "A+s5678")]
L += [(w, "rand2e18") for w in rand_windows(H, 8, 18, 2)] + [(w, "rand3e19") for w in rand_windows(H, 6, 19, 3)]
dump(L, os.path.join(HERE, "data/w1163b.txt"))
H = hg.read_edges(os.path.join(HERE, "data/p147.txt"))
F1, F2, F3 = list(range(7)), list(range(7, 14)), list(range(14, 21))
L = [(F1 + F2 + F3[:5], "F1F2+5"), (F1 + F2 + F3[:6], "F1F2+6"), (F1[:6] + F2[:6] + F3[:6], "6+6+6")]
L += [(w, "rand3e17") for w in rand_windows(H, 8, 17, 3)] + [(w, "rand4e18") for w in rand_windows(H, 6, 18, 4)]
dump(L, os.path.join(HERE, "data/w147b.txt"))
