#!/usr/bin/env python3
"""Certificate for check_joint.py: potential nu from joint.py (floating), rounded so that its sum over the roots is exactly zero, then one
rooted LP per degree d = lo..K-1 with the extra row nu.T >= 0, whose multipliers are recomputed on exact rows.
Usage: joint_cert.py n v K hi [w=0]      (degrees > hi are treated without the joint LP, but may use nu)"""
import sys, os, time, json
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); sys.path.insert(0,H+"/../triples_lp")
import numpy as np
from fractions import Fraction as Fr
from joint import Joint
from rlp import RLP
from check_root import Case, can
from check_joint import region_root, check
from make_cert import translate, all_equalities, small_lp
def potential(J):
    n,v=J.n,J.v; ty=J.B[0].ty; cl={}
    for i,t in enumerate(ty): u,g=region_root(n,v,t); cl.setdefault(u,[]).append((i,g))
    nu=J.nu[1:]/J.sv; big=np.abs(J.nu[1:]).max(); out={}
    for u,q in cl.items():
        q.sort(key=lambda x:-x[1]*0-abs(nu[x[0]])); i0,g0=q[-1]; s=Fr(0)
        for i,g in q[:-1]: x=Fr("%.10e"%nu[i]); out[ty[i]]=x; s+=g*x
        out[ty[i0]]=-s/g0
    return out
def case(n,v,K,a,w,nu,low):
    M=RLP(n,v,K,a,w,True,d0=low); k=np.abs(M.R[:,1:]).max(1)>=1e-9; M.R=M.R[k]; M.tags=[t for t,q in zip(M.tags,k) if q]; e=np.zeros(M.N+1)
    for t,x in nu.items(): e[1+M.id[t]]=float(x)
    M.R=np.vstack([M.R,e]); M.tags.append("NU"); M.act=np.r_[np.arange(0,len(M.R)-1,max(1,len(M.R)//800)),len(M.R)-1]
    z,l,mu=M.run()
    if z>-1e-9: return z,None
    C=Case(n,v,K,a,low); rows=[translate(x) for x in l if x[0] not in"UN"]; U=[tuple(map(int,x[2:].split(","))) for x in l if x[0]=="U"]; use="NU" in l
    ty=sorted(set(can(t) for t in C.types)); K2=float(K*K); vec=lambda r: np.array([float(r.get(t,0))*K2 for t in ty])
    R=[C.row(*r) for r in rows]+[C.urow(t) for t in U]+([(nu,0)] if use else []); E=all_equalities(C); Q=[C.equality(t) for t in E]
    z2,lam,m=small_lp(np.array([vec(r) for r,_ in R]),np.array([float(c) for _,c in R]),np.array([vec(r) for r,_ in Q]),np.array([float(c) for _,c in Q])); f=lambda x:"%.15e"%x
    return z2,dict(d=a,rows=[[r[0],r[1],r[2],f(x)] for r,x in zip(rows,lam) if x>0],U=[[list(t),f(x)] for t,x in zip(U,lam[len(rows):]) if x>0],eq={t:f(x) for t,x in zip(E,m) if x},nu=f(lam[-1]) if use else "0")
if __name__=="__main__":
    n,v,K,hi=map(int,sys.argv[1:5]); w=int(sys.argv[5]) if len(sys.argv)>5 else 0; low=-(-(v-1)//(n-1)); t0=time.time(); J=Joint(n,v,K,list(range(low,hi+1)),w,verb=True); r=J.solve(); print("joint t* [%.2e,%.2e]"%r,"%.0fs"%(time.time()-t0),flush=True)
    if r[1]>-1e-8: sys.exit("no joint certificate")
    nu=potential(J); cases=[]; os.makedirs(H+"/certs",exist_ok=True); p=f"{H}/certs/joint_{n}_{v}_{K}.json"
    for a in range(low,K):
        z,c=case(n,v,K,a,w,nu,low); print("degree",a,"margin %.2e"%z,"" if c else "FAILED","%.0fs"%(time.time()-t0),flush=True)
        if c: cases.append(c)
    with open(p,"w") as g:
        g.write('{"n":%d,"v":%d,"K":%d,"dmin":%d,\n"nu":[\n'%(n,v,K,low)+",\n".join(json.dumps([list(t),str(x)]) for t,x in nu.items() if x)+'],\n"cases":[\n'+",\n".join('{"d":%d,"nu":"%s","rows":[\n'%(c["d"],c["nu"])+",\n".join(map(json.dumps,c["rows"]))+'],\n"U":'+json.dumps(c["U"])+',\n"eq":'+json.dumps(c["eq"])+"}" for c in cases)+"]}\n")
