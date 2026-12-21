#!/usr/bin/env python3
"""Floating test: is an n-uniform non-2-colourable, PAIR-COVERED hypergraph with exactly K edges on v vertices excluded?
Usage: pairs_scan.py n v K [w1] [w3]"""
import sys,time; from lpn import LP
a=list(map(int,sys.argv[1:])); n,v,K=a[:3]; w1,w3=(a[3:]+[1,0][len(a)-3:])[:2]; t=time.time(); M=LP(n,v,w1,w3,pairs=True)
print(f"pairs n={n} v={v} K={K}: margin {M.dual(K)[0]:.2e} {M.status} rows={len(M.R)} {time.time()-t:.0f}s",flush=True)
