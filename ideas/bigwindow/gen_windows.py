#!/usr/bin/env python3
"""Write the window lists (w1163.txt for the n=8 record, w21568.txt for the n=11 one)."""
import os, random
HERE = os.path.dirname(os.path.abspath(__file__))
rng = random.Random(5)


def dump(L, name):
    with open(os.path.join(HERE, name), "w") as f:
        for w, l in L: f.write(",".join(map(str, sorted(set(w)))) + " # " + l + "\n")


# n=8, constructions/wprod1163.txt: A = 51-edge 5-graph, B, C = Fano, six singles
A, B, C, S = list(range(17)), list(range(17, 24)), list(range(24, 31)), list(range(31, 37))
L = [(A + S, "A+S6"), (A + S[:5], "A+s31-35"), (A + S[1:], "A+s32-36"), (A + [31, 32, 33, 35, 36], "A+s31,32,33,35,36"),
     (A + B, "A+B"), (A + S[:3] + B[:3], "A+s31-33+B3"), (A + [31, 32, 35, 17, 18, 19], "A+s31,32,35+B3"),
     (B + C + S + [0], "BCS+a0"), (B + C + S + [0, 1], "BCS+a01"), (B + C + S + [0, 1, 2], "BCS+a012")]
for k in range(4):
    L.append((A[:12 + k] + rng.sample(B + C + S, 10 - k), "Apart+rand22"))
for k in range(4):
    L.append((B + C + S + rng.sample(A, 2 + k % 2), "BCS+randA"))
dump(L, "w1163.txt")

# n=11, constructions/wprod21568.txt: A1, A2 = 51-edge 5-graphs, F1..F4 = Fano, singles 62, 63
A1, A2 = list(range(17)), list(range(17, 34))
F = [list(range(34 + 7 * i, 41 + 7 * i)) for i in range(4)]
L = [(F[1] + F[2] + F[3] + [62, 63], "F234+ss"), (F[0] + F[2] + F[3] + [62, 63], "F134+ss"),
     (F[1] + F[2] + F[3] + [62, 63, 34], "F234+ss+f1"), (F[1] + F[2] + F[3] + [62, 63, 0], "F234+ss+a1")]
dump(L, "w21568.txt")
