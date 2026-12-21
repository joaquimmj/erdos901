# cube.py: cube blocks, see cube.cpp for the definition.  jobs: (h,s,i,j,c1,c2)
import numpy as np, os, subprocess
def default(v):
    a=v//2; J=[(0,a,0,0,1,2),(0,a,0,0,1,1),(0,a,0,0,2,3),(0,a-1,0,0,1,2)]
    J+=[(1,(v-1)//2,0,1,1,1),(1,(v-1)//2,0,0,1,2),(1,(v-1)//2-1,0,1,1,1)]
    s=(v-1)//2; J+=[(2,q,i,j,1,1) for q in (s-1,) for i,j in ((1,2),(0,3),(0,1),(1,3))]+[(2,s-1,1,1,1,2),(2,s-1,0,0,1,2)]
    return J
class Cube:
    def __init__(s,M,jobs=None,thr=4):
        v,K=M.v,M.K; jobs=jobs or default(v); ps=[]; s.blk=[]; s.M=M; fns=[]; pid=os.getpid()
        def wait():
            for p,f in ps: assert p.wait()==0; os.rename(f+f".{pid}",f)
            ps.clear()
        for h,sz,i,j,c1,c2 in jobs:
            fn=f"g4/cube_{v}_{h}_{sz}_{i}_{j}_{c1}_{c2}.bin"; fns.append(fn)
            if not os.path.exists(fn): ps.append((subprocess.Popen(["./cube",M.fn+".ot"]+[str(q) for q in (v,h,sz,i,j,c1,c2)]+[fn+f".{pid}"]),fn))
            if len(ps)>=thr: wait()
        wait(); dt=np.dtype([("a","i4"),("b","i4"),("i","i4"),("p","f4"),("c","f8")])
        for jb,fn in zip(jobs,fns): d=np.fromfile(fn,dt); k=np.unique(np.r_[d["a"],d["b"]]); s.blk.append((("cube",)+tuple(jb),k,np.searchsorted(k,d["a"]),np.searchsorted(k,d["b"]),d["c"].copy(),d["i"].copy()))
def low(blk,T):
    o=[]
    for name,k,A,B,co,i in blk:
        m=len(k); X=np.bincount(A*m+B,co*T[i],m*m).reshape(m,m); X=(X+X.T)/2; d=np.sqrt(np.maximum(np.diag(X),1e-9*np.diag(X).max()+1e-300)); o.append((round(float(np.linalg.eigvalsh(X/d/d[:,None])[0]),5),m,name))
    return sorted(o,key=lambda q:q[0])
def brute(E,v,job):
    """direct enumeration for small v"""
    from itertools import permutations,combinations; h,s,i,j,c1,c2=job; X={}; cnt=0
    for fr in permutations(range(v),h):
        rest=[x for x in range(v) if x not in fr]
        for R in combinations(rest,s):
            R=set(R); cnt+=1; f=[]
            for q in (i,j): S=R|{fr[t] for t in range(h) if q>>t&1}; f.append(sum(set(e)<=S or not(set(e)&S) for e in E))
            w=(f[0]-c1)*(f[1]-c2); p=[(len(set(e)&R)<<h)|sum(1<<t for t in range(h) if fr[t] in e) for e in E]
            for a in p:
                for b in p: X[a,b]=X.get((a,b),0)+w
    return {k:q/cnt for k,q in X.items()}
if __name__=="__main__":
    import sys,time,pickle; from l4e import *; import gold
    rng=np.random.default_rng(3)
    for v,K in ((9,6),(10,7)):
        F=set()
        while len(F)<K: F.add(tuple(sorted(int(q) for q in rng.choice(v,5,replace=False))))
        F=sorted(F); M=LP4(v,K); T=gold.Tvec(M,F)
        for job in ((0,4,0,0,1,2),(1,4,0,1,1,1),(2,3,1,2,1,1),(2,3,1,1,2,3),(2,4,0,3,1,1)):
            P=Cube(M,[job]); n,k,A,B,co,i=P.blk[0]; X=np.bincount(A*len(k)+B,co*T[i],len(k)**2).reshape(len(k),-1); X=(X+X.T)/2; Y=brute(F,v,job); Z=np.array([[Y.get((a,b),0) for b in k] for a in k]); print("brute",v,K,job,"max diff",np.abs(X-Z).max(),"max",np.abs(Z).max(),flush=True)
    E,v=gold.toft(); F=[tuple(sorted(e)) for e in E]
    for seed in (0,1):
        if seed: F,v=gold.split(F,v,seed); F=[tuple(sorted(e)) for e in F]
        M=LP4(v,len(F)); t=time.time(); P=Cube(M); print("real",v,len(F),low(P.blk,gold.Tvec(M,F))[:3],f"[{time.time()-t:.0f}s]",flush=True)
