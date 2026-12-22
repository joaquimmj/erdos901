"""order rows of the v=25 certificate: c0,c1,c2 recomputed in floating point from the text (cell weights by Gauss quadrature of (1-t2)^(3-j)),
tangent inequality on random n, and the final bound against the simulated probability that the first two vertices of f are both forced."""
import json, os, math, random, numpy as np; from direct import ck, num, here, F
C=json.load(open(here+"/../certs/c_25_41.json")); gx,gw=np.polynomial.legendre.leggauss(6); gx=(gx+1)/2; gw=gw/2; rng=np.random.default_rng(3); worst=0; slack=9
def tan(L,t):
    k=math.exp(-L); A=1-k*(1+L); return A,[1-A if e==0 or t==1 else -k*math.log1p(-t**e) for e in range(5)]
for R in [r for r in C["rows"] if r["f"]=="ord"]:
    G,k=R["G"],R["k"]; L1,L2=[[[float(num(z)) for z in l] for l in R[n]] for n in("L1","L2")]; kd=R["kind"]; ex=ck.ord_coeffs(G,*[[[num(z) for z in l] for l in R[n]] for n in("L1","L2")],kd)
    print("ord k",k,"G",G,"kinds used",{j:sorted(set("".join(kd[j]))) for j in range(4)},"L max",max(map(max,L1)),max(map(max,L2)))
    for _ in range(3000):
        j=rng.integers(0,4); a=rng.integers(0,G); L=L1[j][a]; t=(a+1)/G; A,B=tan(L,t); n=rng.integers(0,12,5)*(rng.random(5)<.6); lhs=1-math.prod((1-t**e)**int(n[e]) for e in range(5)); assert lhs<=A+sum(b*x for b,x in zip(B,n))+1e-12
        xA,xB=ck.tangent(num(R["L1"][j][a]),F(int(a)+1,G)); assert abs(xA/ck.ONE_-A)<1e-12 and all(abs(p/ck.ONE_-q)<1e-12*(1+q) for p,q in zip(xB,B))
    for j in range(4):
        c0=0; c1=np.zeros(5); c2={}
        for a in range(G):
            A1,B1=tan(L1[j][a],(a+1)/G)
            for b in range(a,G):
                t2=(b+gx)/G; W=(gw*(1-t2)**(3-j)*((1/G) if a<b else (t2-a/G))).sum()/G; K=kd[j][a][b-a]
                if K=="0": c0+=W; continue
                if K=="1": c0+=W*A1; c1+=[W*B1[4-i] for i in range(5)]; continue
                A2,B2=tan(L2[j][b],(b+1)/G); c0+=W*A1*A2
                for i in range(5):
                    c1[i]+=W*(B1[4-i]*A2+A1*B2[4-i])
                    for i2 in range(5):
                        for z in range(5-i2): c2[i,i2,z]=c2.get((i,i2,z),0)+W*(B1[4-i]*B2[4-i2]+((a+1)/G)**(4-i)*max(B2[4-i2-z]-B2[4-i2],0))
        d=max([abs(c0-float(ex[0][j]))/(1+c0)]+[abs(c1[i]-float(ex[1][j][i]))/(1+c1[i]) for i in range(5)]+[abs(x-float(ex[2][j][q]))/(1+x) for q,x in c2.items()]); worst=max(worst,d)
    c0=c1=0
    for a in range(G): A,B=tan(L1[4][a],(a+1)/G); c0+=A/G; c1=c1+np.array(B[::-1])/G
    worst=max(worst,abs(c0-float(ex[0][4])),max(abs(c1-np.array([float(x) for x in ex[1][4]])))); print("  largest relative gap of c0,c1,c2 to my floating evaluation %.1e"%worst)
    # simulation: v=25, e0={0..4}, P given, f with j points in e0-P; forcing edges at y1,y2 random or built to overlap
    for trial in range(300):
        j=int(rng.integers(0,4)); e0=list(range(5)); P=set(rng.choice(5,k,replace=False).tolist()); out=[x for x in e0 if x not in P]
        if len(out)<j: continue
        free=list(range(5,25)); ff=free[:5-j]; y1,y2=ff[:2]; f=set(ff)|set(out[:j]); oth=free[5-j:]; pool=[x for x in oth[:int(rng.integers(5,len(oth)+1))]]
        def mk(y):
            i=int(rng.integers(0,min(len(P),4)+1)) if rng.random()<.6 else 0; return frozenset([y]+rng.choice(sorted(P),i,replace=False).tolist()+rng.choice(pool,4-i,replace=False).tolist()) if i or len(pool)>=4 else None
        E1={e for e in (mk(y1) for _ in range(int(rng.integers(0,14)))) if e}; E2={e for e in (mk(y2) for _ in range(int(rng.integers(0,14)))) if e}
        i_=lambda e: len(e&set(e0)); ub=2*float(ex[0][j])+sum(float(ex[1][j][i_(e)]) for e in E1|E2)
        for e in E1:
            for g in E2: z=len((e&g)-set(e0)); ub+=float(ex[2][j].get((i_(e),i_(g),z),0))+float(ex[2][j].get((i_(g),i_(e),z),0))
        n=100000; T=rng.random((n,25)); T[:,e0]=2; T[:,sorted(P)]=-1; T1,T2=T[:,y1],T[:,y2]; rest=ff[2:]; first=np.ones(n,bool)
        for x in rest: first&=(T[:,x]>T1)&(T[:,x]>T2)
        fo=lambda y,Es: np.any([np.all([T[:,x]<T[:,y] for x in e if x!=y],0) for e in Es],0) if Es else np.zeros(n,bool)
        p=(first&fo(y1,E1)&fo(y2,E2)).mean(); se=math.sqrt(max(p*(1-p),1/n)/n); slack=min(slack,(ub-p)/se); assert p<=ub+5*se,(p,ub,j,E1,E2)
print("300 simulated configurations per row: probability <= bound, smallest (bound - probability)/standard error %.2f"%slack)
