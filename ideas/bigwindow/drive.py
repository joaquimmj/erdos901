#!/usr/bin/env python3
"""Run symwin.run over windows (one per line: comma-separated vertices, optional '# label').
Usage: drive.py H.txt windows.txt log.jsonl [time] [product blocks, e.g. 0-16,17-23,31: exact oracle instead of SAT]"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from symwin import run, read_edges
from blockwin import parse_blocks
from prodext import make_oracle
H = read_edges(sys.argv[1]); n = len(H[0]); tl = float(sys.argv[4]) if len(sys.argv) > 4 else 800
for line in open(sys.argv[2]):
    if not line.strip(): continue
    ws, _, label = line.partition("#")
    W = [int(x) for x in ws.split(",")]
    print("window", label.strip(), W, flush=True)
    ext = make_oracle(H, parse_blocks(sys.argv[5]), sorted(W)) if len(sys.argv) > 5 else None
    rep = run(H, W, n, tl, log=lambda *x: print(*x, flush=True), ext=ext)
    rep.update(label=label.strip(), window=W)
    with open(sys.argv[3], "a") as f: f.write(json.dumps(rep) + "\n")
