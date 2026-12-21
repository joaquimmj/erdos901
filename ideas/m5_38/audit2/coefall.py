# every ordered 2-,3-,4-type: concrete edges are built, P enumerated, conditions of SPEC section 4 tested literally on sets; compared with the coefficient vectors of rig.py / chaine.py (k=1..4) and k=0
import sys, os, itertools, numpy as np; from math import comb
os.chdir(".."); sys.path.insert(0,os.getcwd()); import rig; from types import SimpleNamespace as NS
def light(v):
    fn=f"g4/b{v}_37_0"; ty=np.loadtxt(fn+".ty",dtype=int); o=np.fromfile(fn+".ot",dtype=np.int32).reshape(-1,18); M=NS(v=v,K=37,N=len(ty),ot={r:(o[o[:,0]==r,1:17],o[o[:,0]==r,17]) for r in (1,2,3,4)}); M.one=M.ot[1][1][0]; return M
for v in (19,20,21,22,23,24,25,26):
    M=light(v)
    # list of ordered types complete, orbit index = orbit under the 24 permutations; r-types = 4-types with repeated last edge
    m4,i4=M.ot[4]; S={tuple(m[1:]):i for m,i in zip(m4,i4)}; assert len(S)==len(m4)
    dp={(0,0,0,0,0):1}
    for s in range(1,16):
        nd={}
        for st,c in dp.items():
            for q in range(6):
                t=tuple(st[i]+(q if s>>i&1 else 0) for i in range(4))+(st[4]+q,)
                if max(t[:4])>5 or t[4]>v: break
                nd[t]=nd.get(t,0)+c
        dp=nd
    n=sum(c for t,c in dp.items() if t[:4]==(5,5,5,5)); orb={}
    perms=[[sum(1<<p[j] for j in range(4) if s>>j&1) for s in range(16)] for p in itertools.permutations(range(4))]
    for m,i in S.items():
        for p in perms:
            q=[0]*16
            for s in range(1,16): q[p[s]]=m[s-1]
            assert S[tuple(q[1:])]==i
        orb.setdefault(i,min(tuple((lambda q:q)([m[p.index(s)-1] for s in range(1,16)])) for p in perms))
    assert len(set(orb.values()))==len(orb)==M.N
    def rep(m,r):  # last edge repeated
        q=[0]*16
        for s in range(1,1<<r): q[s|(sum(1<<j for j in range(r,4)) if s>>(r-1)&1 else 0)]+=m[s]
        return tuple(q[1:])
    for r in (1,2,3): assert all(S[rep(m,r)]==i for m,i in zip(*M.ot[r]))
    print(f"v={v}: ordered 4-types {len(S)} (independent count {n}), orbits {len(orb)}; repeated-edge reading of 1,2,3-types ok",end="; ",flush=True); assert n==len(S)
    if v not in (19,20): print(); continue
    sets=lambda m,r: (lambda b: [frozenset(x for s,x in b if s>>j&1) for j in range(r)])([(s,(s,c)) for s in range(1,1<<r) for c in range(m[s])])
    for k in range(5):
        O=rig.Ord(M,k,4); A={n:np.zeros_like(getattr(O,n)) for n in ("Cj","S1","S2","dA","dF","dd")}; c5=comb(5,k)
        def Ps(e0): return [frozenset(p) for p in itertools.combinations(sorted(e0),k)] if k else [frozenset()]
        # for k=0 there is no e0: r-types of (f,e1,e2) are used
        for r in (2,3,4):
            if k==0 and r==4: continue
            for m,i in zip(*M.ot[r]):
                X=sets(m,r); 
                if k: e0,Y=X[0],X[1:]
                else: e0,Y=frozenset(),X
                for P in Ps(e0):
                    if len(Y)==1:
                        f=Y[0]; j=len(f&e0)
                        if f!=e0 and not f&P: A["Cj"][j,i]+=1/c5; A["dF"][j,i]+=len(f-e0)/c5
                        if j<5 and not (f&e0)-P: A["dA"][j,i]+=len(f-e0)/c5
                    elif len(Y)==2:
                        f,e=Y; j=len(f&e0); a=len(e&e0)
                        if f!=e0 and not f&P and not (e&e0)-P:
                            if len(e&f)==1 and not e&f&e0: A["S1"][j,a,i]+=1/c5
                            if e!=e0: A["dd"][a,j,i]+=len((e&f)-e0)/c5
                    elif len(Y)==3:
                        f,e,g=Y; j=len(f&e0)
                        if j<=3 and f!=e0 and not f&P and len(e&f)==1 and len(g&f)==1 and e&f!=g&f and not (e&f&e0) and not (g&f&e0) and not (e&e0)-P and not (g&e0)-P: A["S2"][j,len(e&e0),len(g&e0),len((e&g)-e0),i]+=1/c5
        if not k: A["Cj"][0,M.one]=1; A["dA"][0,M.one]=A["dF"][0,M.one]=5
        print(f"k={k} gap {max(abs(A[n]-getattr(O,n)).max() for n in A):.1e}",end="  ",flush=True)
    print()
