#!/usr/bin/env python3
"""Root of the smallest possible degree d = (v-1)/(n-1): the edges through x partition the other vertices, so codeg(x,y) = 1 for every y and every
row with a form r<j> is an equality.  Floating rooted LP.  Usage: tight.py n v K [w=0]"""
import sys, os
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import numpy as np
from xlp import RLP
n,v,K=map(int,sys.argv[1:4]); w=int(sys.argv[4]) if len(sys.argv)>4 else 0; d=(v-1)//(n-1); assert d*(n-1)==v-1
M=RLP(n,v,K,d,w); q=[j for j,t in enumerate(M.tags) if t[0]!="U" and any(f in("r1",) for f in t.split(":")[0].split(","))]
M.R=np.vstack([M.R,-M.R[q]]); M.tags+=["-"+M.tags[j] for j in q]; M.act=np.r_[np.arange(0,len(M.R),max(1,len(M.R)//1500))]
z,l,mu=M.run(); print(f"n={n} v={v} K={K} d={d} w={w} (tight root): margin {z:.2e}","EXCLUDED (floating)" if z<-1e-8 else "open","support",len(l),flush=True)
