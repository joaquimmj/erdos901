#!/usr/bin/env python3
"""Run window.run over a list of windows; log one JSON line each; save any improvement.
Usage: drive.py H.txt windows.txt log.jsonl [time_per_window]
windows.txt: one window per line, comma-separated vertices, optional '# label'."""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from window import run, sat_non2col, read_edges, write_edges

Hf, Wf, logf = sys.argv[1:4]
tl = float(sys.argv[4]) if len(sys.argv) > 4 else 600
H = read_edges(Hf); n = len(H[0])
for line in open(Wf):
    if not line.strip(): continue
    ws, _, label = line.partition("#")
    W = [int(x) for x in ws.split(",")]
    D = [e for e in H if e <= set(W)]
    t0 = time.time()
    print(f"window {label.strip()} {W}", flush=True)
    rep = run(H, W, D, n, tl, log=lambda *x: print(*x, flush=True))
    rep.update(label=label.strip(), window=W, seconds=round(time.time() - t0, 1))
    if rep["status"] == "IMPROVED":
        H2 = [e for e in H if e not in set(D)] + [frozenset(e) for e in rep["new"]]
        rep["verified"] = len(set(H2)) == len(H2) and sat_non2col(H2)
        out = os.path.join(os.path.dirname(logf), f"improved_E{len(H2)}.txt")
        if rep["verified"]: write_edges(H2, out); print("!!! IMPROVED", out, flush=True)
    print(json.dumps({k: v for k, v in rep.items() if k != "new"}), flush=True)
    with open(logf, "a") as f: f.write(json.dumps(rep) + "\n")
