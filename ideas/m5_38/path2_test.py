# path2_test.py: tests of path2.py.  a = exact enumeration of all permutations against a direct evaluation of the definition; o = every single order on a real example; b = rows on real examples; m = saved points
import sys,time,pickle,itertools,random; from fractions import Fraction; from math import comb,factorial; import numpy as np
from path2 import Path2; from path_test import stub,examples
met=[0,0,0]
def digits(n): return [(F,h) for f in range(1,min(n,5)+1) for F in itertools.combinations(range(n),f) for h in range(6-f)]
def direct(E,order,Ecell,nr,nf,ch,cap2):
    """right side of the inequality for ONE order (list of vertices: permanently red, free, permanently blue), straight from the definition; ch = {(F,h): option}"""
    pos={x:k for k,x in enumerate(order)}; c=Fraction(0)
    for B in E:
        p=sorted(pos[x] for x in B)
        if p[-1]<nr or p[0]>=nr+nf: c+=1; continue
        if p[0]<nr: continue
        F=[k for k in p if k<nr+nf]; h=sum(1 for k in p if k>=nr+nf and order[k] in Ecell); k=ch[tuple(a-nr for a in F),h]
        N=lambda a: sum(1 for A in E if A&B=={order[a]} and all(pos[u]<a for u in A if u!=order[a]))
        if k<len(F): n=N(F[k]); av=sum(1 for a in range(F[k]) if order[a] not in B); cap=min(comb(av,4),cap2); met[0]+=n>1; c+=n-(Fraction(n*(n-1),cap) if n else 0)
        elif k<len(F)+comb(len(F),2): x,y=list(itertools.combinations(F,2))[k-len(F)]; n=N(x)*N(y); met[1]+=n>0; c+=n
        else: met[2]+=1; c+=1
    return c
def rnd(D,rng,mx=6,lo=0):
    while 1:
        b=[rng.randint(0,d) for d in D]; w=[q for q in (0,1) for _ in range(rng.randint(0,D[q]-b[q]))]; rng.shuffle(w)
        if 0<len(w)<=mx and sum(b)>=lo and len(w)>=min(lo,2): break
    P=digits(len(w)); return tuple(b),tuple(w),{(F,h):rng.randint(0,len(F)+comb(len(F),2)) for F,h in P},P
def order(c,b,w):
    u=list(b); o=list(c[0][:b[0]])+list(c[1][:b[1]])
    for q in w: o.append(c[q][u[q]]); u[q]+=1
    return o+list(c[0][u[0]:])+list(c[1][u[1]:])
def orders(c,b,w):
    """all distinguishable arrangements: (red set, sequence of free vertices, blue set) of each cell; they are equally likely"""
    L=[]
    for r in (0,1):
        f=w.count(r); L.append([R+u+tuple(x for x in c[r] if x not in R+u) for R in itertools.combinations(c[r],b[r]) for u in itertools.permutations([x for x in c[r] if x not in R],f)])
    for a in itertools.product(*L): yield order(a,b,w)
def dense(v,K,rng):
    """edges with many blockers: B and edges meeting B in one vertex, plus one random edge"""
    B=rng.sample(range(v),5); C=[x for x in range(v) if x not in B]; S={tuple(sorted(B)),tuple(sorted(rng.sample(range(v),5)))}; X=rng.sample(B,3)
    while len(S)<K: S.add(tuple(sorted([rng.choice(X)]+rng.sample(C,4) if rng.random()<.8 else rng.sample(range(v),5))))
    return sorted(S)
def test_exact(nE=1):
    rng=random.Random(int(sys.argv[2]) if len(sys.argv)>2 else 1); worst=0; n=0; t=time.time(); sizes=[]
    while time.time()-t<40:
        v=rng.choice((9,10,10,11) if nE else (9,10)); K=rng.choice((7,8)); D=(v-5,5) if nE else (v,0); E=dense(v,K,rng); M,T=stub(E,v); P=Path2(M); S=[frozenset(e) for e in E]; b,w,ch,L=rnd(D,rng,5,4)
        if np.prod([factorial(D[r])//factorial(b[r])//factorial(D[r]-b[r]-w.count(r)) for r in (0,1)])>(6000 if nE else 31000): continue
        tot=Fraction(0)
        for e in (E if nE else [()]):
            N=0; s=Fraction(0)
            for o in orders(([x for x in range(v) if x not in e],list(e)),b,w): s+=direct(S,o,set(e),sum(b),len(w),ch,K-(-(-(v-1)//4)))-1; N+=1
            tot+=s/N
        r=P.row(nE,b,w,"".join("%x"%ch[x] for x in L)); worst=max(worst,abs(r@T-float(tot))); n+=1; sizes.append((v,round(float(tot),3)))
    print(f"(a) nE={nE}: {n} random (hypergraph,b,word,choice), largest gap {worst:.1e}, terms met: Q with N>=2: {met[0]}, N_x N_y>0: {met[1]}, constant 1: {met[2]}; values {sizes[:25]} [{time.time()-t:.0f}s]"); assert worst<1e-9 and min(met)>100 and n>10
def test_orders():
    import gold; E,v=gold.toft(); S=[frozenset(e) for e in E]; rng=random.Random(3); K=len(E); out=[]
    for _ in range(1500):
        e=rng.choice(E); c=[[x for x in range(v) if x not in e],list(e)]; [rng.shuffle(x) for x in c]; b,w,ch,_=rnd((v-5,5),rng,9)
        if rng.random()<.5: ch={k:rng.randint(0,len(k[0])-1) for k in ch}
        out.append(direct(S,order(c,b,w),set(e),sum(b),len(w),ch,K-4))
    print(f"(o) toft: right side for {len(out)} single orders with random words and choices: min {float(min(out))}, equal to 1 in {sum(x==1 for x in out)} cases, below 5 in {sum(x<5 for x in out)}"); assert min(out)>=1
def test_real():
    g=np.random.default_rng(3)
    for M,E,T in examples():
        t=time.time(); P=Path2(M); lo={nE:round(P.best(nE,T,width=30,top=3)[0][0]/(T[M.one] if nE else 1),4) for nE in (0,1)}; assert min(lo.values())>=1-1e-9; n=0; worst=np.inf
        for k in range(4):                               # rows separated against wrong points
            U=T*g.random(M.N)*(.2 if k%2 else .5); U[M.one]=M.K
            for nE in (0,1):
                for val,p in P.best(nE,U,width=20,top=3):
                    r=P.row(*p); n+=1; assert abs(r@U-(val-(M.K if nE else 1)))<1e-7*M.K; worst=min(worst,r@T/(M.K if nE else 1)); neg=r@U
        print(f"(b) v={M.v} K={M.K}: least average count found at T(H), by nE: {lo}; {n} rows optimised at 4 wrong points, smallest row.T(H)/#E = {worst:.4f} [{time.time()-t:.0f}s]",flush=True); assert worst>=-1e-9
def measure():
    from lp4 import LP4
    for K in (41,40):
        M=LP4(23,K,1); T=np.maximum(pickle.load(open(f"g4/path2_pt{K}.pkl","rb"))["x"],0)*M.col; t=time.time(); P=Path2(M); t1=time.time(); c=P.cuts(T); t2=time.time(); print(f"K={K}: set-up {t1-t:.2f}s cuts {t2-t1:.2f}s, {len(c)} rows")
        for r,_,p in c: print(f"   nE={p[0]} row.T/K {r@T/K:+.5f}  scaled {r@T/np.abs(r*M.col).max():.2e}  b={p[1]} word={''.join(map(str,p[2]))}"); assert np.array_equal(r,P.row(*p))
if __name__=="__main__": dict(a=test_exact,z=lambda: test_exact(0),o=test_orders,b=test_real,m=measure)[sys.argv[1]]()
