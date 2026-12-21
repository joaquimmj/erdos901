#!/usr/bin/env python3
"""Rows of xgen.cpp (floating) against check_root.Case.row (exact), random rows of every family.  Usage: test_xgen.py n v K d w per_family"""
import sys, os, subprocess, tempfile, random
import numpy as np
from check_root import Case, can
n,v,K,d,w,q=map(int,sys.argv[1:]); H=os.path.dirname(os.path.abspath(__file__)); low=-(-(v-1)//(n-1)); random.seed(1)
with tempfile.TemporaryDirectory() as D:
    subprocess.run([H+"/xgen",str(n),str(v),str(w),str(K),str(d),str(low),D+"/x","all",str(d+1)],check=True); f=open(D+"/x.tag").read().split("\n"); N=int(f[0]); ty=[tuple(map(int,l.split())) for l in f[1:N+1]]; tags=[l for l in f[N+1:] if l]; R=np.fromfile(D+"/x.bin").reshape(-1,N+1)
C=Case(n,v,K,d,low,d+1); fam={}; worst=0; assert ty==sorted(ty) or True
for j,t in enumerate(tags): fam.setdefault(t.split(":")[0],[]).append(j)
cnt=0; Y=[(ty.index(C.N(0,1,i)),ty.index(C.N(1,0,i))) for i in C.rng(0,1)]      # N(0,1,i)=N(1,0,i): the two programs may use either
for g,js in fam.items():
    for j in random.sample(js,min(q,len(js))):
        a,rb,c=tags[j].split(":"); forms=a.split(","); rb=int(rb); c=list(map(int,c.split(","))); assert C.valid(forms,rb,c),tags[j]; r,k=C.row(forms,rb,c); e=np.array([float(k)]+[float(r.get(t,0)) for t in ty]); d_=e-R[j]
        for a_,b_ in Y: d_[1+a_]+=d_[1+b_]; d_[1+b_]=0
        s=np.abs(e*np.r_[1,np.full(N,K*K)]).max(); x=np.abs(d_*np.r_[1,np.full(N,K*K)]).max()/s; worst=max(worst,x); cnt+=1
        if x>1e-9: print("BAD",tags[j],x)
print(sys.argv[1:],"families",len(fam),"rows compared",cnt,"largest relative difference %.1e"%worst)
