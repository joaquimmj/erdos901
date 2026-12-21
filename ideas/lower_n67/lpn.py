#!/usr/bin/env python3
"""Triple LP for m(n,v), n = 6, 7, 8 (floating point search; the proof is ../triples_lp/check_cert.py, run on certs/).
Rows come from the unmodified ../triples_lp/gen.cpp and gen3.cpp, with cut sizes kept within w1 (gen) and w3 (gen3) of v/2.
Usage: lpn.py n v [w1] [w3] [--cert] [--from K0]   prints one line; --cert writes certs/cert_n_v_K.json"""
import subprocess, os, sys, json, time
from math import comb
from fractions import Fraction as Fr
import numpy as np, highspy
from scipy.sparse import csc_matrix
H=os.path.dirname(os.path.abspath(__file__)); can=lambda t:(t[0],)+tuple(sorted(t[1:]))
def counting(n,v): s=v//2; return -(-comb(v,n)//(comb(s,n)+comb(v-s,n)))
class LP:
    def __init__(s,n,v,w1=2,w3=1,ub=1000,pairs=False):
        assert v<=63, "gen.cpp tables stop at 63"
        s.n,s.v=n,v; smin=max(n if v>=2*n else v-n, v//2-w1) if v>=2*n else v//2
        out=subprocess.run([H+"/gen",str(n),str(v),str(smin)],capture_output=True,text=True).stdout.split("\n")
        N=s.N=int(out[0]); s.ty=[tuple(map(int,l.split())) for l in out[1:N+1]]; s.id={t:i for i,t in enumerate(s.ty)}
        s.tags=[];rows=[]
        for l in out[N+1:]:
            if l: a,b=l.split(" ",1); s.tags.append(a); rows.append(np.r_[0.,np.fromstring(b,sep=" ")])
        if w3>=0:
            for l in subprocess.run([H+"/gen3",str(n),str(v),str(w3)],capture_output=True,text=True).stdout.split("\n"):
                if l: a,b=l.split(" ",1); s.tags.append(a); rows.append(np.fromstring(b,sep=" "))
        if pairs:       # rows valid only when every pair of vertices is covered (gen5.cpp); check_cert.py does NOT know them
            for l in subprocess.run([H+"/gen5",str(n),str(v),str(max(w3,0))],capture_output=True,text=True).stdout.split("\n"):
                if l: a,b=l.split(" ",1); s.tags.append(a); rows.append(np.fromstring(b,sep=" "))
        s.i0=max(0,2*n-v); s.ot=[(p,q,r,t) for p in range(n+1) for q in range(n+1-p) for r in range(n+1) for t in range(n+1) if can((p,q,r,t)) in s.id]
        Nv=s.Nv=lambda i:s.id[can((i,0,0,n-i))]
        for t in s.ot:
            i=t[0]+t[1]; b=comb(i,t[0])*comb(n-i,t[2])*comb(n-i,t[3])*comb(v-2*n+i,n-t[0]-t[2]-t[3])
            if b<ub and t[2]<=n: e=np.zeros(N+2); e[2+s.id[can(t)]]-=1; e[2+Nv(i)]+=b; s.tags.append("U:%d,%d,%d,%d"%t); rows.append(e)
        R=np.array(rows)
        # natural size of a row is 1: entries below 1e-12 are rounding noise, and a row of noise must be dropped, never rescaled
        R[np.abs(R)<1e-12]=0; keep=np.abs(R).max(1)>1e-9; s.dropped=int((~keep).sum()); s.R=R[keep]; s.tags=[t for t,k in zip(s.tags,keep) if k]
        s.basis=None
    def dual(s,K):
        n,N=s.n,s.N; A=s.R[:,2:]*K*K; c=s.R[:,0]+s.R[:,1]*K; sc=np.maximum(np.abs(A).max(1),np.abs(c)); A=A/sc[:,None]; c=c/sc
        eq=[]; e=np.zeros(N); e[s.Nv(n)]=K; eq.append(("E1",e,-1.,K)); e=np.zeros(N)
        for i in range(s.i0,n+1): e[s.Nv(i)]+=1
        eq.append(("E2",e,-1.,K*K))
        for i in range(s.i0,n+1):
            e=np.zeros(N)
            for t in s.ot:
                if t[0]+t[1]==i: e[s.id[can(t)]]+=1
            e[s.Nv(i)]-=K; eq.append(("L:%d"%i,e/K,0.,K**3))
        m=len(A); C=csc_matrix(np.vstack([np.hstack([A.T,np.array([e[1] for e in eq]).T]),np.r_[np.ones(m),np.zeros(len(eq))][None]]))
        h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); h.setOptionValue("time_limit",12.)
        for k in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(k,1e-10)
        lp=highspy.HighsLp(); lp.num_col_=m+len(eq); lp.num_row_=N+1; lp.col_cost_=np.r_[c,[e[2] for e in eq]]
        lp.col_lower_=np.r_[np.zeros(m),np.full(len(eq),-1e30)]; lp.col_upper_=np.full(m+len(eq),1e30); lp.row_lower_=np.full(N+1,-1e30); lp.row_upper_=np.r_[np.zeros(N),1.]
        lp.a_matrix_.format_=highspy.MatrixFormat.kColwise; lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=C.indptr,C.indices,C.data; h.passModel(lp)
        if s.basis is not None: h.setBasis(s.basis)
        h.run(); s.status=str(h.getModelStatus()).split(".")[-1]
        for opt in (("simplex_strategy",4),("solver","ipm")):   # HiGHS may cycle on these degenerate LPs: retry cold, another algorithm
            if s.status=="kOptimal": break
            h.clearSolver(); h.setOptionValue(*opt); h.setOptionValue("time_limit",h.getRunTime()+25.); h.run(); s.status=str(h.getModelStatus()).split(".")[-1]
        s.basis=h.getBasis() if s.status=="kOptimal" else None
        x=np.array(h.getSolution().col_value)
        mult={s.tags[j]:x[j]/sc[j] for j in range(m) if x[j]>1e-13}; mult.update({e[0]:x[m+j]/e[3] for j,e in enumerate(eq)})
        return h.getObjectiveValue(),mult
def write(M,K,mult):
    c={}
    for t,x in mult.items():
        x*={"E2":K,"L":K*K}.get(t.split(":")[0],1)      # normalisation of check_cert.py
        q=Fr(x).limit_denominator(10**16)
        if q: c[t]=str(q)
    p=f"{H}/certs/cert_{M.n}_{M.v}_{K}.json"; json.dump(dict(n=M.n,v=M.v,K=K,claim=f"m({M.n},{M.v}) > {K}",mult=c),open(p,"w"),indent=0); return p
if __name__=="__main__":
    a=sys.argv[1:]; cert="--cert" in a; K0=int(a[a.index("--from")+1]) if "--from" in a else None
    if K0: i=a.index("--from"); del a[i:i+2]
    b=[int(x) for x in a if x!="--cert"]; n,v=b[:2]; w1=b[2] if len(b)>2 else 2; w3=b[3] if len(b)>3 else 1
    t0=time.time(); M=LP(n,v,w1,w3); tg=time.time()-t0; ex={}
    def excl(K):
        if K not in ex: ex[K]=M.dual(K)+(M.status,)
        return ex[K][0]<-1e-8
    lo=(K0 or counting(n,v))-1; step=1        # lo: excluded (to be confirmed), gallop up then bisect
    while lo>1 and not excl(lo): lo-=max(1,step); step*=2
    hi=lo+1; step=1
    while excl(hi): lo=hi; hi+=step; step*=2
    while hi-lo>1:
        m=(lo+hi)//2
        if excl(m): lo=m
        else: hi=m
    print(f"n={n} v={v} count={counting(n,v)} LP: m>={lo+1} margin({lo})={ex[lo][0]:.2e} margin({hi})={ex[hi][0]:.2e} rows={len(M.R)} N={M.N} dropped={M.dropped} w=({w1},{w3}) {ex[lo][2]}/{ex[hi][2]} gen={tg:.1f}s total={time.time()-t0:.1f}s",flush=True)
    if cert: print(write(M,lo,ex[lo][1]))
