# seg.py: segment panels, definition in seg.cpp.  jobs: tuples of cell sizes (red, free segments..., blue)
import numpy as np, os, subprocess
class Seg:
    def __init__(s,M,jobs,thr=4):
        v=M.v; ps=[]; s.blk=[]; s.M=M; fns=[]; pid=os.getpid()
        def wait():
            for p,f in ps: assert p.wait()==0; os.rename(f+f".{pid}",f)
            ps.clear()
        for D in jobs:
            assert sum(D)==v; fn=f"g4/seg_{'_'.join(map(str,D))}.bin"; fns.append(fn)
            if not os.path.exists(fn): ps.append((subprocess.Popen(["./seg",M.fn+".ot",str(v),fn+f".{pid}"]+[str(q) for q in D]),fn))
            if len(ps)>=thr: wait()
        wait(); dt=np.dtype([("a","i4"),("b","i4"),("i","i4"),("p","f4"),("c","f8")])
        for D,fn in zip(jobs,fns): d=np.fromfile(fn,dt); k=np.unique(np.r_[d["a"],d["b"]]); s.blk.append((("seg",)+tuple(D),k,np.searchsorted(k,d["a"]),np.searchsorted(k,d["b"]),d["c"].copy(),d["i"].copy()))
def brute(E,v,D):
    from itertools import permutations; X={}; cnt=0; cell=[c for c,d in enumerate(D) for _ in range(d)]; m=len(D)
    for pi in permutations(range(v)):
        pos=[0]*v; cnt+=1
        for p,x in enumerate(pi): pos[x]=p
        P=[sorted(pos[x] for x in e) for e in E]; b=-1+sum(cell[p[-1]]==0 or cell[p[0]]==m-1 for p in P)+sum(1 for p in P for q in P if p[-1]==q[0] and 0<cell[q[0]]<m-1)
        if b: 
            k=[sum(6**cell[t] for t in p if cell[t]<m-1) for p in P]
            for a in k:
                for c in k: X[a,c]=X.get((a,c),0)+b
    return {k:q/cnt for k,q in X.items()}
if __name__=="__main__":
    import sys,time,pickle; from l4e import *; import gold; from cube import low; rng=np.random.default_rng(3)
    if sys.argv[1]=="t":
        for v,K in ((8,4),):
            F=set()
            while len(F)<K: F.add(tuple(sorted(int(q) for q in rng.choice(v,5,replace=False))))
            if v==9: F=set(list(F)[:3])|{(0,1,2,3,4),(4,5,6,7,8)}
            F=sorted(F); K=len(F); M=LP4(v,K); T=gold.Tvec(M,F)
            for D in ((2,v-4,2),(1,3,v-5,1)) if v==8 else ((2,3,2,2),):
                P=Seg(M,[D]); n,k,A,B,co,i=P.blk[0]; X=np.bincount(A*len(k)+B,co*T[i],len(k)**2).reshape(len(k),-1); X=(X+X.T)/2; Y=brute(F,v,D); Z=np.array([[Y.get((a,b),0) for b in k] for a in k]); print("brute",v,K,D,"max diff",np.abs(X-Z).max(),"max",np.abs(Z).max(),"missing",sum(abs(q) for (a,b),q in Y.items() if a not in k or b not in k),flush=True)
        E,v=gold.toft(); F=[tuple(sorted(e)) for e in E]; M=LP4(v,51); P=Seg(M,[(5,7,5),(3,11,3)]); print("real",low(P.blk,gold.Tvec(M,F)))
    else:
        for v in (25,23):
            M=LP4(v,41,1); T=np.maximum(pickle.load(open(f"g4/pd_{v}_41.pkl","rb"))["x"],0)*M.col; t=time.time(); J=[((v-h)//2,h,v-h-(v-h)//2) for h in range(3,20,2)]; P=Seg(M,J); L=low(P.blk,T); print(v,f"[{time.time()-t:.0f}s]"); [print("  ",q) for q in L[:9]]
            for b in P.blk[:9]: print("   h",b[0][2],"E[B]",round((b[4]*T[b[5]]).sum()/41**2,4),end=";")
            print(flush=True)
