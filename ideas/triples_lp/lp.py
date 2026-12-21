#!/usr/bin/env python3
"""LP bound on m(n,v) from gen.cpp rows: smallest K for which the LP is feasible.
Usage: lp.py n v [--smin s] [--K k0]"""
import argparse, subprocess, os, sys
from math import comb
import numpy as np, highspy
ap=argparse.ArgumentParser(); ap.add_argument("n",type=int); ap.add_argument("v",type=int); ap.add_argument("--smin",type=int)
ap.add_argument("--K",type=int); a=ap.parse_args(); n,v=a.n,a.v; smin=a.smin if a.smin is not None else n
out=subprocess.run([os.path.join(os.path.dirname(os.path.abspath(__file__)),"gen"),str(n),str(v),str(smin)],capture_output=True,text=True).stdout.split("\n")
N=int(out[0]); ty=[tuple(map(int,l.split())) for l in out[1:N+1]]; id={t:i for i,t in enumerate(ty)}
rows=[l.split() for l in out[N+1:] if l]; R=np.array([[float(x) for x in r[1:]] for r in rows]); tags=[r[0] for r in rows]
can=lambda t:(t[0],)+tuple(sorted(t[1:]))
Nv=lambda i:id[can((i,0,0,n-i))]
def nfix(t):   # number of e3 for a fixed ordered pair, ordered type t=(n123,n12,n13,n23)
    i=t[0]+t[1]; n3=n-t[0]-t[2]-t[3]; return comb(i,t[0])*comb(n-i,t[2])*comb(n-i,t[3])*comb(v-2*n+i,n3)
ot=[(p,q,r,s) for p in range(n+1) for q in range(n+1-p) for r in range(n+1) for s in range(n+1) if can((p,q,r,s)) in id]
def rowsK(K):
    A=[];lo=[];hi=[]
    # unknowns scaled: y = T/K^3 handled by row scaling only
    for r in R: A.append(r[1:]); lo.append(-r[0]*K); hi.append(np.inf)
    e=np.zeros(N); e[Nv(n)]=1; A.append(e); lo.append(K); hi.append(K)
    e=np.zeros(N)
    for i in range(max(0,2*n-v),n+1): e[Nv(i)]+=1
    A.append(e); lo.append(K*K); hi.append(K*K)
    for i in range(max(0,2*n-v),n+1):
        e=np.zeros(N)
        for t in ot:
            if t[0]+t[1]==i: e[id[can(t)]]+=1
        e[Nv(i)]-=K; A.append(e); lo.append(0); hi.append(0)
    for t in ot:                                   # e3 is chosen at most once
        i=t[0]+t[1]; c=nfix(t); 
        if c<K: e=np.zeros(N); e[id[can(t)]]-=1; e[Nv(i)]+=c; A.append(e); lo.append(0); hi.append(np.inf)
    return np.array(A),np.array(lo,float),np.array(hi,float)
def solve(K,extra=None,sense=None):
    A,lo,hi=rowsK(K)
    if extra is not None and len(extra): A=np.vstack([A,extra]); lo=np.r_[lo,np.zeros(len(extra))]; hi=np.r_[hi,np.full(len(extra),np.inf)]
    # elastic form: maximise slack t<=1 added to every inequality normalised row
    sc=np.abs(A).max(1); sc[sc==0]=1; cs=np.full(N,float(K*K)); A=A*cs; s2=np.abs(A).max(1); s2[s2==0]=1; A=A/s2[:,None]; lo=lo/s2; hi=hi/s2
    h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
    for k in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(k,1e-9)
    from scipy.sparse import csc_matrix
    M=csc_matrix(A); lp=highspy.HighsLp(); lp.num_col_,lp.num_row_=N,len(A); lp.col_cost_=np.zeros(N) if sense is None else sense*cs
    lp.col_lower_=np.zeros(N); lp.col_upper_=np.full(N,1e30); lp.row_lower_,lp.row_upper_=lo,hi
    lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=M.indptr,M.indices,M.data
    h.passModel(lp); h.run(); st=h.modelStatusToString(h.getModelStatus())
    return st, (np.array(h.getSolution().col_value)*cs if st=="Optimal" else None)
if __name__=="__main__":
    s=v//2; per=comb(v-n,s-n)+comb(v-n,v-s-n); count=-(-comb(v,s)//per); K=a.K or count
    print(f"n={n} v={v}: {N} variables, {len(R)} rows; counting bound {count}",flush=True)
    while True:
        st,x=solve(K); 
        if st!="Infeasible": break
        K+=1
    print(f"  LP: first K not excluded = {K} ({st}); m({n},{v}) >= {K} [floating point]",flush=True)
