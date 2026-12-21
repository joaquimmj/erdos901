"""Usage: drv.py v K0 K1 fams [reps] [unbalance]: scan K in [K0,K1], report theta (>0 = K edges excluded, floating point)."""
import sys, time, os, itertools, pickle
import numpy as np
from fam import *; from ipm import IPM; from orb import orbits
def repl(mx,c=4): return tuple("".join(map(str,r)) for r in sorted(itertools.product(range(3),repeat=c),key=sum) if sum(r)<=mx)
def setup(v,fams,mx=1,ub=0,ty=None):
    F=Fam(v); h=v//2; hs=[h-u for u in range(ub+1)]; S=";".join(f"{v-s},{s}" for s in hs)
    D=";".join(f"{v-s-t+x},{s-x},{t-x},{x}" for i,s in enumerate(hs) for t in hs[i:] for x in range(max(0,s+t-v),t+1) if not(s==t and x==t) and not (2*s==v and 2*x<t) and not (2*t==v and 2*x<s))
    D2=";".join(f"{v-s-t+x},{s-x},{t-x},{x}" for s in hs for t in hs for x in range(max(0,s+t-v),t+1) if not(s==t and x==t) and not (2*s==v and 2*x<t) and not (2*t==v and 2*x<s))
    f1=("m1",1); f2=("m1",2); f3=("m1",3); g1=("m2",1); g2=("m2",2)
    if "c" in fams: F.addrows("c",3,2,S,(f1,))
    if "I" in fams: [F.addrows("I",2,2,S,f) for f in ((f1,f2),(f2,f3))]
    if "Q" in fams: [F.addrows("Q3",1,4,D2,f) for f in ((f1,f2,g1),(f2,f3,g1))]; [F.addrows("Q4",0,4,D,f) for f in ((f1,f2,g1,g2),(f1,f2,g2,("m2",3)),(f2,f3,g1,g2))]
    if "X" in fams: F.addrows("X",2,4,D,(f1,g1))
    if "T" in fams or "U" in fams:
        O=orbits(v,3); h1=("m4",1); O3=sorted({tuple(c[sum((j>>b&1)<<q for b,q in enumerate(p))] for j in range(8)) for c in O for p in ((0,1,2),(1,0,2),(2,1,0))}); st=lambda L: ";".join(",".join(map(str,c)) for c in L)
        if "T" in fams: [F.addrows("T",1,8,st(O[i:i+20]),(f1,g1,h1)) for i in range(0,len(O),20)]
        if "U" in fams: F.addrows("U",0,8,st(O3),(f1,f2,g1,h1)); F.addrows("U",0,8,st(O3),(f2,f3,g1,h1))
    if "P" in fams: F.addblock("P",2,1,str(v),(),tuple("".join(map(str,r)) for r in itertools.product(range(3),repeat=4) if sum(r)<=max(3,mx)))
    if "L" in fams: F.addblock("L",1,2,S,(f1,),repl(mx))
    if "D" in fams: F.addblock("D",0,4,D,(f1,g1),repl(mx))
    if "E" in fams: F.addblock("D2",0,4,D2,(f1,f2),repl(mx))
    F.flags=S if "F" in fams else None
    return F
def caps(F,K):
    T=F.ty; seen={}; g3={g:i for i,g in enumerate(T.L[3])}; pos={}; acc={}
    P3=T.P[3].toarray()
    for i,g in enumerate(T.L[4]): 
        t=tuple(g[q-1]+g[q+7] for q in range(1,8)); a=tuple(g[q+7] for q in range(1,8)); c0=F.v-sum(t); W=comb(c0,g[7])
        for x,y in zip(t,a): W*=comb(x,y)
        if W<K-3: r=W*P3[g3[t]]; r[T.id4[i]]-=(K-3)*T.w4[i]; k=tuple(np.round(r,7)); seen.setdefault(k,(("b",)+g,r))
    return list(seen.values())
def skip(key,v):
    if key[0]=="L": z=int(key[1].split(";")[key[4]].split(",")[1]); return key[6]*2<=5 and 2*z==v
    return False
def system(F,K,cap=True):
    R=[(k,r) for k,r in F.getrows(K)]+(caps(F,K) if cap else []); keys=[];A=[]
    for k,r in R:
        m=abs(r).max()
        if m<1e-9 or r.min()>=-1e-10*m: continue
        keys.append((k,m)); A.append(r/m)
    A=np.array(A).reshape(-1,F.ty.T); ky,ix=np.unique(np.round(A,9),axis=0,return_index=True); A=A[ix]; keys=[keys[i] for i in ix]
    B=[b for b in F.getblocks(K) if not skip(b[0],F.v)]+(flag2(F.ty,2,F.flags,K) if F.flags else [])
    return keys,A,B
if __name__=="__main__":
    v,K0,K1=map(int,sys.argv[1:4]); fams=sys.argv[4]; mx=int(sys.argv[5]) if len(sys.argv)>5 else 1; ub=int(sys.argv[6]) if len(sys.argv)>6 else 0; t=time.time()
    F=setup(v,fams,mx,ub); F.compute(int(os.environ.get("W","4"))); print("gen",round(time.time()-t),"s",flush=True)
    for K in range(K0,K1+1):
        keys,A,B=system(F,K); print(f"v {v} K {K} fams {fams} reps {mx} unb {ub}: rows {len(A)} blocks {len(B)} dims {sum(len(b[1]) for b in B)} max {max([len(b[1]) for b in B]+[0])} {time.time()-t:.0f}s",flush=True)
        lb,th,res=IPM(A,[b[3] for b in B],F.ty.T).solve(verb="V" in os.environ); print(f"RESULT v {v} K {K} {fams} {mx} {ub} lb {lb:.3e} theta<= {th:.3e} {'EXCLUDED' if lb>0 else 'open'} {time.time()-t:.0f}s",flush=True)
        if lb<=0: break
        os.makedirs("out",exist_ok=True); pickle.dump(dict(v=v,K=K,keys=keys,lam=res[0],p=res[2],B=[(b[0],b[1],b[2]) for b in B],X=res[1]),open(f"out/sol_{v}_{K}_{fams}{mx}{ub}.pkl","wb"))
