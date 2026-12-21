# covreal.py: on real non-2-colourable pair-covering hypergraphs the cover cuts must never be violated; also brute-force the moment vector and the bound Nmax
import sys,itertools; from l4e import *; from cover3 import *; import gold
E,v=gold.toft(); F0=[tuple(sorted(e)) for e in E]; rng=np.random.default_rng(3)
for seed in (0,1,3):
    F,w=(F0,v) if not seed else gold.split(F0,v,seed); F=[tuple(sorted(e)) for e in F]; K=len(F); M=LP4(w,K); T=gold.Tvec(M,F); cod=np.zeros((w,w),int)
    for e in F:
        for a,b in itertools.combinations(e,2): cod[a,b]+=1; cod[b,a]+=1
    low=min(cod[a,b] for a in range(w) for b in range(a)); sys.stdout.write(f"real v={w} K={K} min codegree {low}\n")
    for h,sz in ((1,None),(1,(w-1)//2-1),(2,None),(2,(w-2)//2-1)):
        N=K-(-(-(sz or (w-h)//2)*(w-h-(sz or (w-h)//2))//6)); C=Cov(M,h,sz,Nmax=min(N,24 if h==2 else 99)); r=C.cut(T,tmax=40); mx=0; mn=1e9
        for _ in range(4000):
            p=rng.permutation(w); fr=[int(q) for q in p[:h]]; R=set(int(q) for q in p[h:h+C.s]); X=np.zeros(C.nc,int)
            for e in F:
                o=set(e)-set(fr); m=sum(1<<t for t in range(h) if fr[t] in e)
                if o<=R: X[m]+=1
                elif not o&R: X[C.nc//2+m]+=1
            mx=max(mx,X.sum()); val=C.phi(X[None])[0]@r[1]; mn=min(mn,val)
        print(f"  h={h} s={C.s} proven total<= {N} (used {C.N}) largest seen {mx}  violation {r[0]:.2e}  smallest polynomial value seen {mn:.2e}",flush=True)
