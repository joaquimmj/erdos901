#!/usr/bin/env python3
"""LP with gen.cpp + gen3.cpp (+ gen5.cpp with --pairs) rows, HiGHS.  bound(n,v,w): smallest K not excluded (floating point).
Usage: lp3.py n v [w] [K0] [--pairs]"""
import subprocess, os, sys
from math import comb
import numpy as np, highspy
from scipy.sparse import csc_matrix
H=os.path.dirname(os.path.abspath(__file__)); can=lambda t:(t[0],)+tuple(sorted(t[1:]))
class LP:
    def __init__(s,n,v,w=1,pairs=False):
        s.n,s.v=n,v; out=subprocess.run([H+"/gen",str(n),str(v),str(n)],capture_output=True,text=True).stdout.split("\n")
        N=s.N=int(out[0]); s.ty=[tuple(map(int,l.split())) for l in out[1:N+1]]; s.id={t:i for i,t in enumerate(s.ty)}
        s.tags=[];rows=[]
        for l in out[N+1:]:
            if l: f=l.split(); s.tags.append(f[0]); rows.append([0.,float(f[1])]+list(map(float,f[2:])))
        if w>=0:
            for l in subprocess.run([H+"/gen3",str(n),str(v),str(w)],capture_output=True,text=True).stdout.split("\n"):
                if l: f=l.split(); s.tags.append(f[0]); rows.append(list(map(float,f[1:])))
        if pairs:
            for l in subprocess.run([H+"/gen5",str(n),str(v),str(w)],capture_output=True,text=True).stdout.split("\n"):
                if l: f=l.split(); s.tags.append(f[0]); rows.append(list(map(float,f[1:])))
        s.i0=max(0,2*n-v); s.ot=[(p,q,r,t) for p in range(n+1) for q in range(n+1-p) for r in range(n+1) for t in range(n+1) if can((p,q,r,t)) in s.id]
        Nv=s.Nv=lambda i:s.id[can((i,0,0,n-i))]
        for t in s.ot:
            i=t[0]+t[1]; b=comb(i,t[0])*comb(n-i,t[2])*comb(n-i,t[3])*comb(v-2*n+i,n-t[0]-t[2]-t[3])
            if b<70: e=np.zeros(N+2); e[2+s.id[can(t)]]-=1; e[2+Nv(i)]+=b; s.tags.append("U:%d,%d,%d,%d"%t); rows.append(list(e))
        s.R=np.array(rows)
    def dual(s,K):
        """min margin; returns (margin, {tag: multiplier}) with sum lam*row <0 when margin<0"""
        n,N=s.n,s.N; A=s.R[:,2:]*K*K; c=s.R[:,0]+s.R[:,1]*K; sc=np.maximum(np.abs(A).max(1),np.abs(c)); sc[sc==0]=1; A=A/sc[:,None]; c=c/sc
        eq=[]; e=np.zeros(N); e[s.Nv(n)]=K; eq.append(("E1",e,-1.,K)); e=np.zeros(N)
        for i in range(s.i0,n+1): e[s.Nv(i)]+=1
        eq.append(("E2",e,-1.,K*K))
        for i in range(s.i0,n+1):
            e=np.zeros(N)
            for t in s.ot:
                if t[0]+t[1]==i: e[s.id[can(t)]]+=1
            e[s.Nv(i)]-=K; eq.append(("L:%d"%i,e/K,0.,K**3))
        m=len(A); C=csc_matrix(np.vstack([np.hstack([A.T,np.array([e[1] for e in eq]).T]),np.r_[np.ones(m),np.zeros(len(eq))][None]]))
        h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
        for k in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(k,1e-10)
        lp=highspy.HighsLp(); lp.num_col_=m+len(eq); lp.num_row_=N+1; lp.col_cost_=np.r_[c,[e[2] for e in eq]]
        lp.col_lower_=np.r_[np.zeros(m),np.full(len(eq),-1e30)]; lp.col_upper_=np.full(m+len(eq),1e30); lp.row_lower_=np.full(N+1,-1e30); lp.row_upper_=np.r_[np.zeros(N),1.]
        lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=C.indptr,C.indices,C.data; h.passModel(lp); h.run()
        x=np.array(h.getSolution().col_value); y=-np.array(h.getSolution().row_dual)[:N]
        mult={s.tags[j]:x[j]/sc[j] for j in range(m) if x[j]>1e-13}; mult.update({e[0]:x[m+j]/e[3] for j,e in enumerate(eq)})
        return h.getObjectiveValue(),mult,y*K*K
def bound(n,v,w,K=None,pairs=False):
    M=LP(n,v,w,pairs); K=K or 5
    while M.dual(K)[0]<-1e-8: K+=1
    return M,K
if __name__=="__main__":
    pr="--pairs" in sys.argv; a=[int(x) for x in sys.argv[1:] if x!="--pairs"]; w=a[2] if len(a)>2 else 1; M,K=bound(a[0],a[1],w,a[3] if len(a)>3 else None,pr)
    print(("pair-covered " if pr else "")+f"m({a[0]},{a[1]}) >= {K}  w={w} rows={len(M.R)} margin(K-1)={M.dual(K-1)[0]:.2e}",flush=True)
