#!/usr/bin/env python3
"""LP on edge quadruples (rows of q4.cpp).  Usage: qlp.py n v K [w] [fam] [-v]   margin < 0 = K edges excluded on v vertices (floating point)"""
import subprocess, os, sys, tempfile, time
from math import comb
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+"/../triples_lp")
from rlp import RLP
class QLP(RLP):
    def __init__(s,n,v,w=0,fam="ABXYZ",parts=1):
        s.n,s.v=n,v
        with tempfile.TemporaryDirectory() as D:
            ps=[subprocess.Popen([H+"/q4",str(n),str(v),str(w),D+"/r",fam,str(p),str(parts)],stderr=subprocess.DEVNULL) for p in range(parts)]
            for p in ps: assert p.wait()==0
            f=open(D+"/r.types").read().split("\n"); N=s.N=int(f[0]); s.L={m:[] for m in range(1,5)}
            for l in f[1:]:
                if l: q=list(map(int,l.split())); s.L[q[0]].append((tuple([0]+q[2:]),q[1]))
            s.tags=[];R=[]
            for p in range(parts): s.tags+=open(D+f"/r.{p}.tag").read().split(); R.append(np.fromfile(D+f"/r.{p}.bin").reshape(-1,N+2))
            s.G=np.vstack(R)
    def setK(s,K):
        s.K=K; N=s.N; s.eq=[]; U=[]; s.tags=s.tags[:len(s.G)]; e=np.zeros(N+1); e[0]=-1; e[1+s.L[1][0][1]]=1./K; s.eq.append(("E1",e)); eq={}
        for m in (2,3,4):
            base={t:i for t,i in s.L[m-1]}; h=1<<(m-1)
            for t,i in s.L[m]:
                b=tuple(t[q]+t[q|h] if 0<q<h else 0 for q in range(16)); e=eq.setdefault((m,b),np.zeros(N+1)); e[1+i]+=1
                if m==4:
                    cap=comb(s.v-sum(b),t[h])*np.prod([float(comb(b[q],t[q|h])) for q in range(1,h)])
                    if cap<K: u=np.zeros(N+1); u[1+i]-=1; u[1+base[b]]+=cap; U.append(u); s.tags.append("U:"+",".join(map(str,t[1:])))
            for (mm,b),e in eq.items():
                if mm==m: e[1+base[b]]-=K; s.eq.append((f"L{m}:"+",".join(map(str,b[1:])),e/K))
        s.R=np.vstack([np.c_[s.G[:,0]+K*s.G[:,1],s.G[:,2:]]]+([np.array(U)] if U else [])); s.act=None; s.h=None; return s
if __name__=="__main__":
    a=[x for x in sys.argv[1:] if x!="-v"]; n,v,K=map(int,a[:3]); w=int(a[3]) if len(a)>3 else 0; t=time.time(); M=QLP(n,v,w,a[4] if len(a)>4 else "ABXYZ"); g=time.time()-t
    while 1:
        z,l,mu=M.setK(K).run(verb="-v" in sys.argv); print(n,v,K,"w",w,"rows",len(M.R),"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open","gen %.0fs total %.0fs"%(g,time.time()-t),flush=True)
        if z>-1e-8: break
        K+=1
