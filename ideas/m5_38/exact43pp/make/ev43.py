"""ev41.py cert.json : exact value of a certificate of SPEC41.md (integers and Fractions only; the one floating-point use is a guard against int64 overflow).
Blocks are vectorised over all ordered types with integer numerators over one common denominator; rows use ref41.py.  `python ev41.py test v` compares every block and cov formula with ref41.py.
The positivity test of the cover polynomials is in mk41.py (posall), not here."""
import sys,os,json; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..")); import numpy as np
from ref41 import *; from functools import lru_cache; from collections import defaultdict
FIELDS={"P":"a c","D":"a r","C":"a r","dist":"m","path":"i b w","cov":"h s p","ord":"k G L1 L2 kind","br":"t j","sp":"p q","A":"d R","B0":"","B1":"","loc":"s e R mode","G1":"d n","panel":"h s","pp":"k"}
def num(x):
    if type(x) not in(int,str): raise ValueError("inexact number")
    return Q(x)
def split(a,b=24):
    """object or int64 array -> signed limbs base 2^b (int64)"""
    s=np.where(a<0,-1,1).astype(np.int64); a=abs(a); o=[]
    while True:
        o.append((a&((1<<b)-1)).astype(np.int64)*s); a=a>>b
        if not a.any(): return o
class Space:
    def __init__(s,v,K=41):
        s.v,s.K=v,K; s.dmin=-(-(v-1)//4); L=[[(v,)]]
        for r in range(4): L.append([x for m in L[r] for x in extend(m)])
        s.L=L; ix={}; s.canon={}
        for m in L[4]: s.canon[m]=ix.setdefault(canon(m),len(ix))
        s.N=len(ix); s.reps=list(ix); s.O=[None]+[np.array([s.canon[lift(m)] for m in L[r]]) for r in(1,2,3,4)]; s.M=[None]+[np.array(L[r],np.int64) for r in(1,2,3,4)]; s.one=s.canon[lift((v-5,5))]; s.ub=[ff(K,distinct(m)) for m in s.reps]; s.d=np.array([distinct(m) for m in s.reps])
        want={17:(15759,1056),18:(15784,1060),19:(15790,1061)}.get(v,(15791,1062))
        if v>=17: assert [len(x) for x in L]==[1,1,6,150,want[0]] and s.N==want[1]
        s.blk={}; s.locc={}
    def eq(s,sig):
        c=np.zeros(s.N,object)
        for m in extend(sig): c[s.canon[m]]+=1
        c[s.canon[lift(sig)]]-=s.K; return c
    # ---------------------------------------------------------------- blocks: (keys, A, B, orbit, integer coefficient, denominator)
    def pack(s,x,y,o,w,den):
        """x,y integer key codes"""
        assert np.abs(w.astype(float)).sum()<2.**62; g=w!=0; x,y,o,w=x[g],y[g],o[g],w[g]; k,q=np.unique(np.r_[x,y],return_inverse=True); q=q.ravel(); n=len(k); A,B=q[:len(x)],q[len(x):]; u,j=np.unique((np.minimum(A,B)*n+np.maximum(A,B))*s.N+o,return_inverse=True); c=np.zeros(len(u),np.int64); np.add.at(c,j.ravel(),w); g=c!=0; u,c=u[g],c[g]
        return k,u//s.N//n,u//s.N%n,u%s.N,c,den
    def block(s,b):
        key=json.dumps({k:b[k] for k in sorted(b) if k!="Y"})
        if key not in s.blk: s.blk[key]=getattr(s,"b_"+b["f"])(b)
        return s.blk[key]
    def pairs(s,d):
        m=s.M[4]; r=m.reshape(-1,4,4); e=r.sum(1); g=(e==np.array(d)).all(1); r=r[g]; return s.O[4][g],r[:,1]+r[:,3],r[:,2]+r[:,3],r[:,3]
    code4=staticmethod(lambda x: x[:,0]+6*x[:,1]+36*x[:,2]+216*x[:,3])
    def b_A(s,b):
        d,R=b["d"],b["R"]; assert tuple(d) in s.L[2] and len(set(R))==len(R) and all(d[q]>=1 for q in R); o,x,y,t=s.pairs(d); w=np.ones(len(o),np.int64); den=1
        for q in R: w*=t[:,q]*d[q]-x[:,q]*y[:,q]; den*=d[q]
        return s.pack(s.code4(x),s.code4(y),o,w,den)
    def b_G1(s,b):
        d,n=b["d"],b["n"]; assert tuple(d) in s.L[2] and all(0<=2*k<=q for k,q in zip(n,d)); o,x,y,t=s.pairs(d); w=np.ones(len(o),np.int64); den=1
        for q in range(4):
            c={k:Kn(n[q],d[q],*k)*ff(d[q],2*n[q]) for k in set(zip(x[:,q].tolist(),y[:,q].tolist(),t[:,q].tolist()))}; assert all(z.denominator==1 for z in c.values()); w*=np.array([int(c[k]) for k in zip(x[:,q].tolist(),y[:,q].tolist(),t[:,q].tolist())]); den*=ff(d[q],2*n[q])
        assert den<2**62; return s.pack(s.code4(x),s.code4(y),o,w,den)
    def b_B0(s,b):
        r=s.M[4].reshape(-1,4,4); return s.pack(r[:,:,3].sum(1),r[:,3].sum(1),s.O[4],np.ones(len(r),np.int64),1)
    def b_B1(s,b):
        r=s.M[4].reshape(-1,4,4); i,j=r[:,:,3].sum(1),r[:,3].sum(1); X=[];Y=[];W=[]
        for p,I in ((0,3),(1,1)):
            for q,J in ((0,3),(1,1)): X.append(2*i+p); Y.append(2*j+q); W.append(s.v*r[:,J,I]-r[:,:,I].sum(1)*r[:,J].sum(1))
        return s.pack(np.concatenate(X),np.concatenate(Y),np.tile(s.O[4],4),np.concatenate(W),s.v)
    def loc(s,sz,e,mode):
        """aggregated (orbit; x,y,t in the four cells; integer weight over C(5,e)C(v-5,s-e))"""
        if (sz,e,mode) in s.locc: return s.locc[sz,e,mode]
        kap=1 if mode==0 or sz==2 else s.dmin; row=[]
        @lru_cache(None)
        def half(m,n,need):
            """m = regions by the bits (J,L,G) on one side of E, n of them in S.  need 1: G-part all in S, 0: none, 2: S only inside G, None: free.  -> [(x,y,t in S, x,y,t outside, weight)]"""
            st={(0,0,0,0):1}
            for u,mu in enumerate(m):
                G=u>>2&1; rg=(mu,) if G and need==1 else (0,) if (G and need==0) or (not G and need==2) else range(mu+1); ns=defaultdict(int)
                for (a,x,y,t),w in st.items():
                    for k in rg:
                        if a+k<=n: ns[a+k,x+k*(u&1),y+k*(u>>1&1),t+k*(u&u>>1&1)]+=w*comb(mu,k)
                st=ns
            X,Y,T=(sum(z for u,z in enumerate(m) if f(u)) for f in (lambda u:u&1,lambda u:u&2,lambda u:u&3==3)); return [(x,y,t,X-x,Y-y,T-t,w) for (a,x,y,t),w in st.items() if a==n and w]
        for r,needs in ((4,(1,0) if mode==0 else (2,)),(3,(None,))):
            for m,o in zip(s.L[r],s.O[r].tolist()):
                for nd in needs:
                    for a in half(m[0::2],sz-e,nd):
                        for b in half(m[1::2],e,nd): row.append((o,a[3],b[3],a[0],b[0],a[4],b[4],a[1],b[1],a[5],b[5],a[2],b[2],a[6]*b[6]*(1 if r==4 else -kap)))
        a=np.array(row,np.int64); k=a[:,0]
        for j in range(1,13): k=k*6+a[:,j]
        u,f,j=np.unique(k,return_index=True,return_inverse=True); w=np.zeros(len(u),np.int64); np.add.at(w,j.ravel(),a[:,13]); g=w!=0; s.locc[sz,e,mode]=r=(a[f][g,:13],w[g]); return r
    def b_loc(s,b):
        z,e,R,mode=b["s"],b["e"],b["R"],b["mode"]; size=(s.v-5-z+e,5-e,z-e,e); assert min(size)>=0 and all(size[q]>=1 for q in R) and len(set(R))==len(R) and (mode==0 or (mode==1 and z in(1,2))); a,w=s.loc(z,e,mode); w=w.copy(); fl=np.abs(w).astype(float); den=comb(5,e)*comb(s.v-5,z-e)
        for q in R: f=a[:,9+q]*size[q]-a[:,1+q]*a[:,5+q]; w=w*f; fl=fl*np.abs(f); den*=size[q]
        assert fl.sum()<2.**62; return s.pack(s.code4(a[:,1:5]),s.code4(a[:,5:9]),a[:,0],w,den)
    def b_panel(s,b):
        h,z,v=b["h"],b["s"],s.v; assert h>=1 and z>=0 and v-h-z>=0; row=[]
        @lru_cache(None)
        def reds(m,n):
            """m = remaining sizes of the regions by the bits (J,L) outside G and H, n red vertices still to place"""
            o=defaultdict(int)
            for a in product(*[range(min(q,n)+1) for q in m]):
                if sum(a)==n: o[a[1]+a[3],a[2]+a[3]]+=comb(m[0],a[0])*comb(m[1],a[1])*comb(m[2],a[2])*comb(m[3],a[3])
            return list(o.items())
        done=[]
        def flush():
            if row: a=np.array(row,np.int64); u,j=np.unique(((a[:,1]<<24|a[:,2])<<12)|a[:,0],return_inverse=True); w=np.zeros(len(u),np.int64); np.add.at(w,j.ravel(),a[:,3]); done.append(np.c_[u&4095,u>>36,u>>12&(1<<24)-1,w]); row.clear()
        for r in (4,3,2):
            for m,o in zip(s.L[r],s.O[r].tolist()):
                if len(row)>1000000: flush()
                if r==4:
                    if sum(m[12:])!=1: continue
                    ev=[([8 if k<j else 4 for k in range(h)],j,4,1) for j in range(h)]
                elif r==3: ev=[([4]*h,None,4,1),([4]*h,None,0,1)]
                else: ev=[([0]*h,None,0,-1)]
                for forb,J,red,sg in ev:
                    st={(m,0,0):sg}
                    for k in range(h):
                        ns=defaultdict(int)
                        for (q,E,F),w in st.items():
                            for u in range(1<<r):
                                if q[u] and (u&12==12 if k==J else not u&forb[k]): ns[q[:u]+(q[u]-1,)+q[u+1:],E|(u&1)<<k,F|(u>>1&1)<<k]+=w*q[u]
                        st=ns
                    for (q,E,F),w in st.items():
                        # now no vertex is left in G&H; regions meeting G (red or blue by the event) and H (blue) are forced
                        if r==4 and any(q[12:]): raise AssertionError
                        R=q[4:8] if red and r>2 else (0,)*4; n=z-sum(R)
                        if n>=0:
                            for (x,y),c in reds(q[:4],n): row.append((o,(x+R[1]+R[3])<<h|E,(y+R[2]+R[3])<<h|F,w*c))
        flush(); a=np.vstack(done); return s.pack(a[:,1],a[:,2],a[:,0],a[:,3],ff(v,h)*comb(v-h,z))
    def b_pp(s,b):
        """pair-pair Gram matrix with k labelled vertices (pp.py computes the integers for the sums N_p + N_p*, hence the division)"""
        import pp; k=b["k"]; M=type("M",(),dict(ot={4:(s.M[4],s.O[4])})); key,A,B,w,o=pp.raw(M,k); w2=np.rint(w).astype(np.int64); assert np.all(w2==w) and w.max()<2**52
        f=np.array([1 if s.swp(x,k)==x else 2 for x in key]); d=f[A]*f[B]; assert np.all(w2%d==0) and all(x<=s.swp(x,k) for x in key); return key,A,B,o,w2//d*np.where(A==B,1,2),1
    @staticmethod
    def swp(p,k):
        r=0
        for j in range(k): r+=(0,2,1,3)[p//6//4**j%4]*4**j
        return p%6+6*r
    def key(s,b,k):
        f=b["f"]
        if f=="pp": x=0; assert len(k[1])==b["k"]; x=k[0]+6*sum(d*4**(b["k"]-1-j) for j,d in enumerate(k[1])); return min(x,s.swp(x,b["k"]))
        if f=="B0": return k
        if f=="B1": return 2*k[0]+k[1]
        if f=="panel": return k[0]<<b["h"]|k[1]
        return k[0]+6*k[1]+36*k[2]+216*k[3]
    def unkey(s,b,k):
        k=int(k); f=b["f"]
        if f=="pp": return [k%6,[k//6//4**(b["k"]-1-j)%4 for j in range(b["k"])]]
        return k if f=="B0" else [k//2,k%2] if f=="B1" else [k>>b["h"],k&(1<<b["h"])-1] if f=="panel" else [k//6**q%6 for q in range(4)]
    def contract(s,B,Z):
        """sum over the entries coef * Z[A,B], Z symmetric object matrix (pack() has added the entries (A,B) and (B,A)); exact integers, to be divided by B[5]"""
        k,A,C,o,w,den=B; out=np.zeros(s.N,object)
        if not len(o): return out
        lb=24 if np.bincount(o).max()<2**14 else 20; assert np.bincount(o).max()<2**(62-2*lb); z=Z[A,C]; wl=split(w,lb); 
        for i,x in enumerate(split(z,lb)):
            for j,y in enumerate(wl): t=np.zeros(s.N,np.int64); np.add.at(t,o,x*y); out+=t.astype(object)*(1<<lb*(i+j))
        return out
    def blockform(s,b):
        B=s.block(b); ix={int(k):i for i,k in enumerate(B[0])}; n=len(ix); r=len(b["Y"]); V=np.zeros((n,r),object); W=np.zeros(r,object); D=1; om=[num(w) for w,_ in b["Y"]]
        for w in om:
            if w<0: raise ValueError("negative weight")
            D=np.lcm.reduce([D,w.denominator],dtype=object) if w.denominator>1 else D
        for l,(w,z) in enumerate(b["Y"]):
            W[l]=int(om[l]*D)
            for k,x in z:
                if type(x) is not int: raise ValueError("vector entry")
                j=ix.get(s.key(b,k))
                if j is not None: V[j,l]+=x
        return s.contract(B,(V*W)@V.T),B[5]*int(D)
    # ---------------------------------------------------------------- rows
    def fold(s,f,L):
        c=np.zeros(s.N,object)
        for m in L:
            x=f(m)
            if x: c[s.canon[lift(m)]]+=x
        return c
    def covW(s,h,z,cls):
        """integer matrix, line = class monomial, column = orbit, over (v)_h C(v-h,s)"""
        den=ff(s.v,h)*comb(s.v-h,z); out=np.zeros((len(cls),s.N),np.int64); F=np.array([[comb(a,b) if b>=0 else 0 for b in range(-25,s.v+1)] for a in range(s.v+1)],np.int64)
        for l,cl in enumerate(cls):
            r=len(cl)
            if r==0: continue                                        # constant: handled by the caller
            m=s.M[r].copy(); w=np.ones(len(m),np.int64)
            for t in range(h): k=sum(1<<j for j in range(r) if cl[j]>>t&1); w*=m[:,k]; m[:,k]-=1
            blue=sum(1<<j for j in range(r) if cl[j]>>h); bad=[k for k in range(1,1<<r) if k&blue and k&~blue]; red=[k for k in range(1,1<<r) if not k&blue]; g=w>0
            if bad: g&=(m[:,bad]==0).all(1)
            n=z-m[:,red].sum(1); np.add.at(out[l],s.O[r][g],w[g]*F[m[g,0],n[g]+25])
        return out,den
    def row(s,r):
        """exact form of a row object as a vector of Fractions (constant folded on ONE)"""
        f=r["f"]; t=lambda k: tuple(r[k]); ext=lambda a: extend(a)+[a]
        if f in "PCD" or f=="dist":
            a=t("a") if f!="dist" else merge(t("m"),(0,1,2)); assert a in s.L[3]
        if f=="P": assert len(r["c"])==8 and all(0<=x<=y for x,y in zip(r["c"],a)); return s.fold(lambda m: row_P(m,a,t("c")),ext(a))
        if f=="D": q,=r["r"]; assert a[q]>0; return s.fold(lambda m: row_D(m,a,q,s.dmin),ext(a))
        if f=="C": i,j=r["r"]; assert a[i]*(a[j]-(i==j))>0; return s.fold(lambda m: row_C(m,a,i,j),ext(a))
        if f=="dist": assert t("m") in s.canon; return s.fold(lambda m: row_dist(m,t("m")),[t("m"),a])
        if f=="path":
            D=(s.v-10+r["i"],5-r["i"],5-r["i"],r["i"]); assert 0<=r["i"]<=5 and len(r["b"])==4 and set(r["w"])<={0,1,2,3} and all(b>=0 and b+r["w"].count(q)<=d for q,(b,d) in enumerate(zip(r["b"],D)))
            return s.fold(lambda m: row_path(m,s.v,r["i"],t("b"),r["w"]),[m for k in(2,3,4) for m in s.L[k]])
        if f=="cov":
            h,z=r["h"],r["s"]; assert h in(1,2,3) and z>=1 and s.v-h-z>=1; W,den=s.covW(h,z,[tuple(k) for k,_ in r["p"]]); c=np.zeros(s.N,object); p=[num(x) for _,x in r["p"]]; D=1
            for x in p: D=D*x.denominator//np.gcd(D,x.denominator)
            for l,x in enumerate(p):
                if len(r["p"][l][0])==0: c[s.one]+=Q(x*D*den,s.K)
                else: c+=W[l].astype(object)*int(x*D)
            return np.array([Q(x)/(D*den) for x in c],object)
        if f=="ord":                                                 # 50-digit decimals, every table entry raised by 1e-35 before the conversion to a fraction (sound because T>=0)
            assert 1<=r["k"]<=4; o={k:r[k] for k in("k","G","L1","L2","kind")}; assert all(Q(x)>=0 for q in o["L1"]+o["L2"] for x in q); c0,c1,c2=ord_tables(o); up=lambda x: Q(x)+Q(1,10**35)
            tb=([up(x) for x in c0],[[up(x) for x in q] for q in c1],[defaultdict(lambda:Q(1,10**35),{k:up(x) for k,x in q.items()}) for q in c2]); return s.fold(lambda m: row_ord(m,r["k"],tb),[m for k in(1,2,3,4) for m in s.L[k]])
        if f=="br":                                                  # case split a<=L<=b: products of the forms L-a, b-L, N_j, written as (coefficients on |e0∩e1|) x (coefficients on |e2∩e3|)
            a,b=s.branch; cc=[0,0,1,3,6,10]; j=r["j"]; e=[int(z==j) for z in range(6)]; assert (r["t"]==0 and j==-1) or (r["t"] in(1,2) and -1<=j<=5)
            if r["t"]==0: q4,q2,q0=[[-x*y for y in cc] for x in cc],[(a+b)*x for x in cc],-a*b
            else:
                g,z=(1,a) if r["t"]==1 else (-1,b)
                q4,q2,q0=(None,[g*x for x in cc],-g*z) if j<0 else ([[g*x*y for y in e] for x in cc],[-g*z*y for y in e],0)
            c=s.fold(lambda m: q2[m[3]],s.L[2]); c=c+(s.fold(lambda m: q4[m[3]+m[7]+m[11]+m[15]][m[12]+m[13]+m[14]+m[15]],s.L[4]) if q4 else 0); c[s.one]+=Q(q0,s.K); return c
        if f=="sp":                                                  # product of two of L-a, b-L, N_4-c, d-N_4, N_0..N_5
            (a,b),(c0,d0)=s.branch,s.branch4; cc=np.array([0,0,1,3,6,10]); E=np.eye(6,dtype=int); G=[(-a,cc),(b,-cc),(-c0,E[4]),(d0,-E[4])]+[(0,e) for e in E]; assert 0<=r["p"]<=3 and r["p"]<r["q"]<=9; (x,u),(y,w)=G[r["p"]],G[r["q"]]; u,w=u.tolist(),w.tolist()
            c=s.fold(lambda m: x*w[m[3]]+y*u[m[3]],s.L[2])+s.fold(lambda m: u[m[3]+m[7]+m[11]+m[15]]*w[m[12]+m[13]+m[14]+m[15]],s.L[4]); c[s.one]+=Q(x*y,s.K); return c
        raise ValueError(f)
def evaluate(C,S=None,detail=False):
    """exact c and VALUE"""
    assert C["format"]==f"m5-{C['K']}/1" and set(C)<={"format","v","K","covering","eq","rows","blocks","branch","branch4"}; S=S or Space(C["v"],C["K"]); S.branch=C.get("branch"); S.branch4=C.get("branch4"); c=np.array([Q(0)]*S.N,object); part=defaultdict(lambda: 0); cov=C["covering"]; assert S.v!=17 or not cov
    for r in C["rows"]+C["blocks"]:
        assert set(r)-({"w"} if r["f"]=="cov" else set())=={"f"}|set(FIELDS[r["f"]].split())|({"Y"} if r["f"] in("A","B0","B1","loc","G1","panel","pp") else {"y"})
        if not cov: assert r["f"] not in("C","D","cov") and not(r["f"]=="loc" and r["mode"]==1),"covering"
    for r in C["rows"]:
        y=num(r["y"]); assert y>=0; x=S.row(r)*y; c=c+x; part[r["f"]]=part[r["f"]]+x
    by=defaultdict(lambda: np.zeros(S.N,object))
    for b in C["blocks"]: x,d=S.blockform(b); by[d]+=x; part[b["f"]]=part[b["f"]]+(np.array([Q(q)/d for q in x],object) if detail else 0)
    for d,x in by.items(): c=c+np.array([Q(q)/d for q in x],object)
    e=np.zeros(S.N,object); assert len({tuple(q) for q,_ in C["eq"]})==len(C["eq"])
    for sig,mu in C["eq"]: assert tuple(sig) in S.L[3]; e=e+S.eq(tuple(sig))*num(mu)
    c=c+e; val=S.K*c[S.one]+sum(x*u for i,(x,u) in enumerate(zip(c,S.ub)) if i!=S.one and x>0); return Q(val),c,part
def test(v,n=60):
    """random types against ref41.py"""
    S=Space(v); rng=np.random.default_rng(v); ot=[m for r in(2,3,4) for m in S.L[r]]; by=defaultdict(list); [by[S.canon[lift(m)]].append(m) for m in ot]; h=v//2; d=tuple(S.L[2][2])
    bl=[(dict(f="B0"),blk_B0),(dict(f="B1"),blk_B1)]+[(dict(f="A",d=list(q),R=R),lambda m,q=q,R=R: blk_A(m,q,R)) for q in S.L[2] for R in([],[1],[0,2],[0,1,2]) if all(q[i] for i in R)]+[(dict(f="G1",d=list(d),n=g),lambda m,g=g: blk_G1(m,d,g)) for g in([1,0,0,0],[2,1,0,0],[1,1,1,0]) if all(2*x<=y for x,y in zip(g,d))]
    bl+=[(dict(f="loc",s=z,e=e,R=R,mode=md),lambda m,z=z,e=e,R=R,md=md: blk_loc(m,v,z,e,R,md,1 if md==0 or z==2 else S.dmin)) for z,e,R,md in((h,2,[0,1],0),(h-1,5,[2],0),(h,0,[],0),(2,1,[0],1),(1,1,[1],1),(1,0,[0,1],1))]+[(dict(f="panel",h=q,s=(v-q)//2),lambda m,q=q: blk_panel(m,v,q,(v-q)//2)) for q in(1,2,3)]
    for b,f in bl:
        B=S.block(b); k=[S.unkey(b,x) for x in B[0]]; assert all(S.key(b,x)==y for x,y in zip(k,B[0])); r=rng.integers(-9,10,(len(k),len(k))); Z=(r+r.T).astype(object)*10**20; Zd={(int(x),int(y)):Z[i,j] for i,x in enumerate(B[0]) for j,y in enumerate(B[0])}; W=S.contract(B,Z)
        kc=lambda q: S.key(b,q); nz=0; small=n if b["f"]!="panel" else 6
        for o in rng.choice(S.N,small,replace=False).tolist()+[S.one]:
            t=sum((x*Zd[kc(p),kc(q)] for m in by[o] for (p,q),x in f(m).items() if x),Q(0)); assert t==Q(W[o])/B[5],(b,o,t,Q(W[o])/B[5]); nz+=t!=0
        print("  ok",b,"entries",len(B[3]),"nonzero comparisons",nz,flush=True)
    for hh,z in((1,h),(2,h-1),(3,h-2)):
        cl=[tuple(rng.integers(0,2<<hh,r).tolist()) for r in(1,2,2,3,3,4,4,4,4,4)]; W,den=S.covW(hh,z,cl)
        for l,q in enumerate(cl): 
            for o in rng.choice(S.N,40,replace=False).tolist()+[S.one]: assert Q(int(W[l,o]),den)==sum(cov_mono(m,hh,z,q) for m in by[o]+([S.L[1][0]] if o==S.one else [])),(hh,z,q,o)
        print("  ok cov",hh,z,flush=True)
if __name__=="__main__":
    if sys.argv[1]=="test": test(int(sys.argv[2]))
    else: val,c,_=evaluate(json.load(open(sys.argv[1]))); print(sys.argv[1],"VALUE",val,"=",float(val),"NEGATIVE" if val<0 else "NOT NEGATIVE")
