#!/usr/bin/env python3
"""writes jobs.txt for run.sh: (skeleton line, components flattened) x subgroups x seeds"""
M, S = "../../results/wprod/merged.txt", "seeds.txt"
cfgs = [(M, 1, "0"), (M, 1, "1"), (M, 1, "1,1"), (M, 7, "2"), (M, 7, "0"), (M, 7, "2,2"),
        (S, 1, "0"), (S, 1, "0,0"), (S, 2, "0"), (S, 2, "0,2"), (S, 3, "0"), (S, 4, "_"),
        (M, 19, "9"), (M, 19, "5"), (M, 8, "4"), (M, 8, "3"), (M, 20, "1"), (M, 20, "8"),
        (M, 20, "4"), (M, 21, "1"), (M, 21, "6")]
with open("jobs.txt", "w") as f:
    for sub in (0, 3, 2):
        for seed in ((0,) if sub == 0 else (0, 1)):
            for c in cfgs: f.write(f"{c[0]} {c[1]} {c[2]} {sub} {seed}\n")
