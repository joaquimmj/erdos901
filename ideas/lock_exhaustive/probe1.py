"""One-link probe: random covering links of a vertex of maximum degree d.  usage: probe1.py v d seed [stop?]"""
import sys,random,time
from resid import *
def randlink(W,d,rng,k=4,maxcod=9):
    """random d distinct k-sets covering W points (balanced: deal a shuffled multiset, repeat until valid)"""
    while True:
        pts=list(range(W))+[rng.randrange(W) for _ in range(d*k-W)]; rng.shuffle(pts); B={tuple(sorted(pts[k*i:k*i+k])) for i in range(d)}
        if len(B)==d and all(len(set(b))==k for b in B): return [(1,b) for b in sorted(B)]
if __name__=="__main__":
    v,d,seed=map(int,sys.argv[1:4]); K=37; rng=random.Random(seed); F=randlink(v-1,d,rng); t0=time.time()
    dl=-(-(v-1)//4); R=Resid(v-1,F,dlo=dl,dhi=d,pair=True); print("v",v,"d",d,"link",[e for _,e in F],"cols",R.k,"setup %.0fs"%(time.time()-t0),flush=True)
    z=R.solve(add=80,verb=True,tl=float(sys.argv[4]) if len(sys.argv)>4 else 45,stop=K-d+1e-3); print("tau >= %.4f  need > %d ext %.3f"%(z,K-d,R.frac),"EXCLUDED" if z>K-d else "open","%.0fs"%(time.time()-t0))
