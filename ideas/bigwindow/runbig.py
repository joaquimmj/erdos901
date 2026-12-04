#!/usr/bin/env python3
"""Large structured windows (unions of product components) with blockwin + the product oracle.
Usage: runbig.py log.jsonl [time]"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from blockwin import run, parse_blocks, read_edges
from prodext import make_oracle

C = "/home/user/erdos901/constructions/"
JOBS = [  # (file, product blocks of H, window blocks, label)
    ("wprod1163.txt", "0-16,17-23,24-30,31,32,33,34,35,36", "0-16,17-23,24-30", "n8 A+B+C"),
    ("wprod21568.txt", "0-16,17-33,34-40,41-47,48-54,55-61,62,63", "0-16,41-47,48-54", "n11 A1+F2+F3"),
    ("wprod21568.txt", "0-16,17-33,34-40,41-47,48-54,55-61,62,63", "0-16,17-33,62", "n11 A1+A2+s"),
    ("wprod21568.txt", "0-16,17-33,34-40,41-47,48-54,55-61,62,63", "0-16,17-33,62,63", "n11 A1+A2+ss"),
    ("wprod21568.txt", "0-16,17-33,34-40,41-47,48-54,55-61,62,63", "0-16,34-40,41-47,48-54,55-61", "n11 A1+F1234"),
    ("wprod1163.txt", "0-16,17-23,24-30,31,32,33,34,35,36", "0-16,17-23,31,32,33,34,35,36", "n8 A+B+S"),
]
tl = float(sys.argv[2]) if len(sys.argv) > 2 else 800
for f, prod, win, label in JOBS:
    H = read_edges(C + f); blocks = parse_blocks(win)
    print("window", label, flush=True)
    rep = run(H, blocks, tl, log=lambda *x: print(*x, flush=True),
              ext=make_oracle(H, parse_blocks(prod), sorted(x for b in blocks for x in b)))
    rep.update(label=label, blocks=win)
    if rep["status"] == "IMPROVED":
        from symwin import sat_check
        from hg import write_edges
        Ws = set(x for b in blocks for x in b)
        H2 = [e for e in H if not e <= Ws] + [frozenset(e) for e in rep.pop("new")]
        rep["verified"] = len(set(H2)) == len(H2) and sat_check(H2)
        print("!!! IMPROVED", len(H2), "SAT non-2-col:", rep["verified"], flush=True)
        if rep["verified"]: write_edges(H2, os.path.join(os.path.dirname(sys.argv[1]), f"improved_E{len(H2)}.txt"))
    with open(sys.argv[1], "a") as fh: fh.write(json.dumps(rep) + "\n")
