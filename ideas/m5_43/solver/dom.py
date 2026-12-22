# dom.py: pair-counting domain for the cover vectors.  s red, b blue, h free, all pairs covered, K edges.
# For a partial colouring g of the free vertices (R' = red + free coloured red, B' likewise) every pair R'xB' is covered, one edge covers at most 6 of them,
# so sum over the edges that miss blue or miss red of (6 - |e∩R'||e∩B'|) <= 6K - |R'||B'|.   g empty gives total <= K - sb/6.
import numpy as np, itertools
def domain(h,s,b,K):
    H=1<<h; G=[]; r=[]
    for g in itertools.product((0,1,2),repeat=h):              # 0 uncoloured, 1 red, 2 blue
        A=sum(1<<i for i in range(h) if g[i]==1); B=sum(1<<i for i in range(h) if g[i]==2); row=[]
        for side in (0,1):
            for U in range(H):
                a=5-bin(U).count("1"); x=bin(U&A).count("1"); y=bin(U&B).count("1"); x,y=(x+a,y) if side==0 else (x,y+a); row.append(6-x*y)
        G.append(row); r.append(6*K-(s+bin(A).count("1"))*(b+bin(B).count("1")))
    G=np.array(G); assert G.min()>=0; return G,np.array(r)
def inside(X,G,r): return (X.astype(np.int32)@G.T<=r).all(1)
if __name__=="__main__":            # brute force: random 5-uniform hypergraphs with all pairs covered satisfy every inequality, for random colourings
    rng=np.random.default_rng(0); n=0; tight=10**9
    for t in range(300):
        v=int(rng.integers(9,14)); E=set(); P={p for p in itertools.combinations(range(v),2)}
        while P:
            p=list(P)[rng.integers(len(P))]; rest=[x for x in range(v) if x not in p]; best=max((tuple(sorted(p+tuple(rng.choice(rest,3,replace=False)))) for _ in range(30)),key=lambda e: sum(q in P for q in itertools.combinations(e,2))); E.add(best); P-=set(itertools.combinations(best,2))
        K=len(E)
        for _ in range(60):
            h=int(rng.integers(1,4)); s=int(rng.integers(1,v-h)); o=rng.permutation(v); F,S,B=list(o[:h]),set(o[h:h+s]),set(o[h+s:]); X=np.zeros((1,2<<h),int)
            for e in E:
                U=sum(1<<i for i in range(h) if F[i] in e)
                if not B&set(e): X[0,U]+=1
                elif not S&set(e): X[0,(1<<h)+U]+=1
            G,r=domain(h,s,v-h-s,K); sl=r-X[0]@G.T; assert (sl>=0).all(); tight=min(tight,sl.min()); n+=1
    print("placements",n,"smallest slack",tight)
