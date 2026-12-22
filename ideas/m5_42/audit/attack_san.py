"""cover41.cpp under address + undefined-behaviour sanitizers (signed overflow traps) on the real polynomials; and trick certificates"""
import json, subprocess, os, copy, tempfile; from fractions import Fraction as F; from direct import ck, here, num
exe={"san":here+"/cover_san","o2":here+"/cover_o2"}
def run(which,h,N,exch,p):
    ck._helper[:]=[exe[which],None]; q=ck.cov_symmetrised(h,exch,p); size=lambda e: sum(abs(x>>e)*N**len(k) for k,x in q.items()); e=0
    while size(e)>=2**62: e+=1
    return ck.cov_test(h,N,exch,p),"shift",e,"128-bit size 2^%.1f"%(__import__("math").log2(size(0)))
for v in range(21,26):
    for i,r in enumerate(json.load(open(here+"/../certs/c_%d_41.json"%v))["rows"]):
        if r["f"]!="cov": continue
        h,s=r["h"],r["s"]; X=type("X",(),{"v":v,"K":41}); N=ck.cov_N(X,h,s); p=[(tuple(k),num(x)) for k,x in r["p"]]; n=N if h<3 else 9
        print("v",v,"row",i,"h",h,"N",N,"sanitizer run at N",n,run("san",h,n,2*s==v-h,p),flush=True)
