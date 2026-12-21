#!/usr/bin/env python3
"""joint.py with the greedy cuts of ../triples_lp/blue2.py in every block (root placed first, maximum degree dmax).
Usage: jblue.py n v K dmax [w=0] [--th=1.0] [--rounds=30]"""
import sys, os, time
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import numpy as np
from joint import Joint
import xlp; sys.modules["rlp"]=xlp                      # blue2 only needs the indexing of the unknowns
sys.path.append(H+"/../triples_lp")
from blue2 import Blue2
class JB(Joint):
    def add(s,i,rows,tags):
        R=np.c_[rows[:,0],rows[:,1:]*s.sv]; sc=np.abs(R).max(1); A=(R/sc[:,None])@s.Z[i]; s.A[i]=np.vstack([s.A[i],A]); s.sc[i]=np.r_[s.sc[i],sc]; s.keep[i]=np.r_[s.keep[i],np.arange(len(rows))+10**6+len(s.cut[i])]; s.cut[i]+=list(zip(rows,tags))
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; o=dict(x[2:].split("=") for x in sys.argv[1:] if x[:2]=="--" and "=" in x); n,v,K,D=a[:4]; w=a[4] if len(a)>4 else 0; t0=time.time(); K=float(o.get("K",K)); K=int(K) if K==int(K) else K
    low=-(-(v-1)//(n-1)); J=JB(n,v,K,list(range(low,D+1)),w,dmax=D,fam=o.get("fam","all"),verb=True); J.cut=[[] for _ in J.B]; G=[Blue2(b.M,D) for b in J.B]
    for g in G: g.th=float(o.get("th",1))
    print("setup %.0fs"%(time.time()-t0),flush=True)
    for r in range(int(o.get("rounds",30))):
        t1=time.time(); lo,hi=J.solve(tol=1e-7); t2=time.time(); vals=[]; nc=0
        if hi<0: print("round",r,"t* [%.1e,%.1e]"%(lo,hi),"EXCLUDED (floating)","%.0fs"%(time.time()-t0),flush=True); break
        for i,(g,z) in enumerate(zip(G,J.z)):
            if z[0]<1e-7: vals.append(np.nan); continue
            e,x=g.cuts(z[1:]/z[0]*J.sv); vals.append(g.last)
            if len(e): J.add(i,np.array(e),x); nc+=1
        print("round",r,"t* [%.1e,%.1e]"%(lo,hi),"shares"," ".join("%.2f"%z[0] for z in J.z),"blue sums"," ".join("%.3f"%x for x in vals),"cuts",nc,"solve %.0fs cuts %.0fs total %.0fs"%(t2-t1,time.time()-t2,time.time()-t0),flush=True)
        if not nc: print("open: no violated cut"); break
