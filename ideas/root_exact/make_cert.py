#!/usr/bin/env python3
"""From the support of a floating dual solution to a certificate file: the rows are recomputed exactly by check_root.Case, a small LP on
the support gives the multipliers in that normalisation, and they are written as decimal strings.  The proof is check_root.py."""
import sys, os, json
import numpy as np, highspy
from fractions import Fraction as Fr
from scipy.sparse import csc_matrix
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from check_root import Case, can, check
def translate(tag):
    """tag of rgen.cpp -> (forms, root bits, cells)"""
    k,rb,c=tag.split(":"); rb=int(rb); out=[]
    for i,f in enumerate(k.split(",")):
        if f[0]=="x": assert int(f[1:])==(rb>>(2-i)&1); out.append("x")
        elif f[0] in"rh": out.append(f[0])
        else: out.append(f)
    return out,rb,list(map(int,c.split(",")))
def all_equalities(C):
    e=[f"S,{m}" for m in C.M]
    for a in C.M:
        for b in C.M:
            if a>b: continue
            e.append(f"T,{a},{b}"); e+=[f"L,{a},{b},{c},{i}" for c in C.M for i in C.rng(a,b)]
            if a<b: e+=[f"Y,{a},{b},{i}" for i in C.rng(a,b)]
    return e
def small_lp(A,c,B,e,tol=1e-10):
    """min lam.c+mu.e : lam.A+mu.B<=0, lam>=0, sum lam<=1 (rows are scaled inside)"""
    s=np.maximum(np.abs(A).max(1),np.abs(c)); A=A/s[:,None]; c=c/s; q=np.abs(B).max(1); B=B/q[:,None]; e=e/q; m,N=A.shape
    M=csc_matrix(np.vstack([np.hstack([A.T,B.T]),np.r_[np.ones(m),np.zeros(len(B))][None]])); h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
    for k in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(k,tol)
    lp=highspy.HighsLp(); lp.num_col_=m+len(B); lp.num_row_=N+1; lp.col_cost_=np.r_[c,e]; lp.col_lower_=np.r_[np.zeros(m),np.full(len(B),-1e30)]; lp.col_upper_=np.full(m+len(B),1e30)
    lp.row_lower_=np.full(N+1,-1e30); lp.row_upper_=np.r_[np.zeros(N),1.]; lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=M.indptr,M.indices,M.data
    h.passModel(lp); h.run(); x=np.array(h.getSolution().col_value); return h.getObjectiveValue(),np.maximum(x[:m],0)/s,x[m:]/q
def write(path,C,rows,U,claim=""):
    """rows: list of (forms,rb,cells); U: list of ordered types.  returns the result of the exact check"""
    ty=sorted(set(can(t) for t in C.types)); idx={t:i for i,t in enumerate(ty)}; K2=float(C.K**2)
    vec=lambda r: np.array([float(r.get(t,0))*K2 for t in ty])
    R=[C.row(*r) for r in rows]+[C.urow(tuple(t)) for t in U]; E=all_equalities(C); Q=[C.equality(t) for t in E]
    z,l,mu=small_lp(np.array([vec(r) for r,_ in R]),np.array([float(k) for _,k in R]),np.array([vec(r) for r,_ in Q]),np.array([float(k) for _,k in Q]))
    f=lambda x:"%.15e"%x; d=dict(n=C.n,v=C.v,K=C.K)
    if C.d is not None: d["d"]=C.d
    d["dmin"]=C.dmin
    if C.dmax is not None: d["dmax"]=C.dmax
    d["rows"]=[[r[0],r[1],r[2],f(x)] for r,x in zip(rows,l) if x>0]; d["U"]=[[list(t),f(x)] for t,x in zip(U,l[len(rows):]) if x>0]; d["eq"]={t:f(x) for t,x in zip(E,mu) if x}
    with open(path,"w") as g: g.write("{"+",\n".join('"%s":%s'%(k,"[\n"+",\n".join(json.dumps(q) for q in x)+"]" if k in("rows","U") else json.dumps(x)) for k,x in d.items())+"}\n")
    return z,check(path)[0]
