#!/usr/bin/env python3
"""Find a Farkas certificate (floating LP), round it to integers, write cert_n_v_K.json.
The proof is check_cert.py, which shares no code with this file or gen.cpp.
Usage: certify.py n v K"""
import sys, json, subprocess, os
from math import comb
import numpy as np, highspy
from scipy.sparse import csc_matrix
n,v,K=map(int,sys.argv[1:4]); H=os.path.dirname(os.path.abspath(__file__))
can=lambda t:(t[0],)+tuple(sorted(t[1:]))
out=subprocess.run([H+"/gen",str(n),str(v),str(n)],capture_output=True,text=True).stdout.split("\n")
N=int(out[0]); ty=[tuple(map(int,l.split())) for l in out[1:N+1]]; id={t:i for i,t in enumerate(ty)}
tags=[];A=[];c=[]                                     # row . y + const, y = T/K^2 ; >= 0
for l in out[N+1:]:
    if l: f=l.split(); tags.append(f[0]); r=np.array(f[2:],float)*K; A.append(r); c.append(float(f[1]))
ot=[(p,q,r,t) for p in range(n+1) for q in range(n+1-p) for r in range(n+1) for t in range(n+1) if can((p,q,r,t)) in id]
Nv=lambda i:id[can((i,0,0,n-i))]
for t in ot:
    i=t[0]+t[1]; b=comb(i,t[0])*comb(n-i,t[2])*comb(n-i,t[3])*comb(v-2*n+i,n-t[0]-t[2]-t[3]); e=np.zeros(N); e[id[can(t)]]-=K; e[Nv(i)]+=b*K
    if b<K: tags.append("U:%d,%d,%d,%d"%t); A.append(e); c.append(0.)
eq=[]
e=np.zeros(N); e[Nv(n)]=K; eq.append(("E1",e,-1.)); e=np.zeros(N)
for i in range(max(0,2*n-v),n+1): e[Nv(i)]+=1
eq.append(("E2",e,-1.))
for i in range(max(0,2*n-v),n+1):
    e=np.zeros(N)
    for t in ot:
        if t[0]+t[1]==i: e[id[can(t)]]+=1
    e[Nv(i)]-=K; eq.append(("L:%d"%i,e/K,0.))
A=np.array(A); c=np.array(c); sc=np.maximum(np.abs(A).max(1),np.abs(c)); sc[sc==0]=1; A/=sc[:,None]; c/=sc
m=len(A); B=np.array([e for _,e,_ in eq]); d=np.array([x for _,_,x in eq])
# dual LP: lam>=0, mu free, lam.A+mu.B <= 0 (coef of y), sum(lam)<=1, minimise lam.c+mu.d
C=csc_matrix(np.vstack([np.hstack([A.T,B.T]),np.r_[np.ones(m),np.zeros(len(eq))][None]]))
h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); h.setOptionValue("dual_feasibility_tolerance",1e-10); h.setOptionValue("primal_feasibility_tolerance",1e-10)
lp=highspy.HighsLp(); lp.num_col_=m+len(eq); lp.num_row_=N+1; lp.col_cost_=np.r_[c,d]; lp.col_lower_=np.r_[np.zeros(m),np.full(len(eq),-1e30)]; lp.col_upper_=np.full(m+len(eq),1e30)
lp.row_lower_=np.full(N+1,-1e30); lp.row_upper_=np.r_[np.zeros(N),1.]; lp.a_matrix_.format_=highspy.MatrixFormat.kColwise
lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=C.indptr,C.indices,C.data; h.passModel(lp); h.run()
x=np.array(h.getSolution().col_value); print(f"n={n} v={v} K={K}: margin {h.getObjectiveValue():.3e}")
if h.getObjectiveValue()>-1e-8: sys.exit("no certificate")
from fractions import Fraction as Fr
D=10**14; cert={}
for j in range(m):
    if x[j]>1e-13: cert[tags[j]]=str(Fr(x[j]/sc[j]).limit_denominator(D))
# undo the scalings used above: rows were multiplied by K (y=T/K^2, constants divided by K)
for j,(t,_,_) in enumerate(eq): cert[t]=str(Fr(x[m+j]).limit_denominator(D))
json.dump(dict(n=n,v=v,K=K,claim=f"m({n},{v}) > {K}",mult=cert),open(f"{H}/certs/cert_{n}_{v}_{K}.json","w"),indent=0); print("written, rows used:",len(cert))
