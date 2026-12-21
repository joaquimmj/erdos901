"""blocks3.py: more square blocks.  Blocks3(M, groups=("G1","G2","G3"), sizes=None): self.blk (block API), cuts(T)/row(*params) (row API, linear rows of G3).
Everything is homogeneous (no constant): N_J = sum over edges J; a sum over r-tuples of edges is read on the ordered r-types, T3/T2 standing for the 3- and 2-tuple counts.
All coefficients are rational; (u)_n = u(u-1)..(u-n+1), C = binomial.

G1, name ("G1",(d0..d3),(r0..r3)).  Fixed ordered pair (e1,e2), regions r = 0 neither, 1 e1 only, 2 e2 only, 3 both, of sizes d_r.  For edges J,L and region of size d put x=|J∩r|, y=|L∩r|, t=|J∩L∩r| and
    K_n(d;x,y,t) = sum_{a=0..n} (-1)^(n-a) C(n,a) (t)_a (d-x-y+t)_a (x-t)_(n-a) (y-t)_(n-a) / (d)_(2n).
  X[p,q] = sum over (e1,e2), J with occupancy p=(x_0..x_3), L with occupancy q of prod_r K_{n_r}: one entry T[type(e1,e2,J,L)] * prod_r K_{n_r}.
  PSD: choose 2n distinct points u1,w1,..,un,wn of the region uniformly; E prod_i (1_J(u_i)-1_J(w_i))(1_L(u_i)-1_L(w_i)) = 2^n K_n (a pairs contain a common and an exterior point, n-a pairs a J-only and an L-only point), so X is an
  average of Gram matrices.  Orders: 2 <= max n_r, sum n_r <= 3 (max n_r = 1 is psd2.py; K_1 there has the factor d-1 more).  p is dropped when min(x_r,d_r-x_r) < n_r (zero row); (n1,n2) and (n2,n1) give the same matrix up to e1<->e2: one is kept.

G2, name ("G2",s,mark,weight,cell).  S uniform among the s-subsets of V, s = floor(v/2), -1, -2 (sizes=...); mark 0: nothing more; 1: x uniform in V-S; 2: x uniform in S.  Profile p(J) = 2|J∩S| + [x in J].  n_p = number of edges of profile p.
  cell 0: scalar.  cell 1/2: Q_p = sum over J of profile p of the centred indicator of J∩c in R^c, c = S-x / (V-S)-x (x removed when it is marked there).
  weight 0:  E[ m m^T ],  m = (n_p n_q)_{p<=q} (cell 0; doubled for p<q, being counted over ordered pairs of edges) or (Q_p n_q)_{p,q} (cell 1,2).   (1, n_p) add nothing: 1 = (sum n_p)^2/K^2, n_p = n_p (sum n_q)/K on the equalities EQ.)
  weight 1:  E[ w m m^T ], m = (n_p) or (Q_p),  w = n_{|J∩S|=0} + n_{|J∩S|=5} - 1 (mark 0; >= 0 since H is not 2-colourable) or deg(x) - dmin (mark 1,2).
  Coefficient of T[m] (region sizes m_j) = sum over k (k_j vertices of region j in S, sum k_j = s) of prod_j C(m_j,k_j)/C(v,s) * P(x in region j) * kernel, P = (m_j-k_j)/(v-s) or k_j/s, kernel = [w-factor of the third edge] *
  (|J∩L∩c| - |J∩c||L∩c|/|c| for cell 1,2); the constants -1, -dmin are the same sums over 2-types.  Computed by blocks3.cpp.

G3 needs: every hypergraph with K-1 edges is 2-colourable.  Then H - e has a proper colouring; e is its only monochromatic edge in H; recolour x in e: some f is now monochromatic, f contains x, f - x has the other colour, so f∩e = {x}.
  Hence N_x(e) = #{f : f∩e={x}} >= 1 for every edge e and x in e.
  name ("G3",R):  sum over e, x in e of (N_x(e)-1) n n^T, n = sum over J (profile 5[x in J] + |J∩(e-x)|) of the product over cells c in R of the centred indicators of J∩c, cells 0 = e-x (4 points), 1 = V-e (v-5 points).
     T[type(e,f,J,L)] for |e∩f|=1 (x = the common point) with coefficient prod_{c in R}(|J∩L∩c| - |J∩c||L∩c|/|c|);  -m_j times the same for (e,J,L) and x in the region j (inside e, m_j points).
  rows ("tri",sigma,r): sum over ordered (e,e2,e3) of type sigma of sum_{x in r}(N_x(e)-1) = sum over types (e,e2,e3,f), |f∩e|=1, common point in r, of T  -  |r| T3[sigma].
  rows ("prod",i,r,r'): |e∩e2|=i, r,r' in {1 (e only), 3 (both)}: sum over (e,e2), ordered x in r, y in r', x != y of (N_x-1)(N_y-1);   ("sq",i,r): sum over x in r of (N_x-1)(N_x-2).
"""
import numpy as np, itertools, os, subprocess
from math import comb
from path import ff
def kern(n,d,x,y,t): return sum((-1)**(n-a)*comb(n,a)*ff(t,a)*ff(d-x-y+t,a)*ff(x-t,n-a)*ff(y-t,n-a) for a in range(n+1))/ff(d,2*n)
class Blocks3:
    def __init__(s,M,groups=("G1","G2","G3"),sizes=None):
        s.M=M; s.blk=[]; s.rows={}; s.ot={r:(M.ot[r][0].astype(int),M.ot[r][1]) for r in M.ot}
        if "G1" in groups: s.g1()
        if "G2" in groups: s.g2(sizes or [M.v//2-j for j in range(3)])
        if "G3" in groups: s.g3()
    def block(s,name,a,b,co,i):
        if not len(a): return
        k=np.unique(np.r_[a,b]); n=len(k); A,B=np.searchsorted(k,a),np.searchsorted(k,b); u,j=np.unique((np.minimum(A,B)*n+np.maximum(A,B))*s.M.N+i,return_inverse=True); c=np.bincount(j,co); g=np.abs(c)>1e-13; u,c=u[g],c[g]
        if len(u): s.blk.append((name,k,u//s.M.N//n,u//s.M.N%n,c,u%s.M.N))
    def g1(s):
        m,i=s.ot[4]; reg=m[:,:4]+m[:,4:8]+m[:,8:12]+m[:,12:]; x,y,t=m[:,4:8]+m[:,12:],m[:,8:12]+m[:,12:],m[:,12:]; cd=np.array([1,6,36,216])
        for g in np.unique(reg[:,3]):
            j=np.nonzero(reg[:,3]==g)[0]; d=reg[j[0]]
            for n in itertools.product(range(4),repeat=4):
                if max(n)<2 or sum(n)>3 or n[1]<n[2] or any(d[r]<2*n[r] for r in range(4)): continue
                ok=np.all((np.minimum(x[j],d-x[j])>=n)&(np.minimum(y[j],d-y[j])>=n),axis=1); q=j[ok]; co=np.prod([kern(n[r],d[r],x[q,r],y[q,r],t[q,r]) for r in range(4)],axis=0); s.block(("G1",tuple(map(int,d)),n),x[q]@cd,y[q]@cd,co,i[q])
    def g2(s,sizes):
        v=s.M.v; dm=-(-(v-1)//4); tmp=f"g4/bl3_{os.getpid()}"; z=np.vstack([np.c_[np.full(len(s.ot[r][1]),r),s.ot[r][0],s.ot[r][1]] for r in (2,3,4)]).astype(np.int32); z[np.argsort(z[:,17],kind="stable")].tofile(tmp+".ot"); fn={}; ps=[]
        for sz in sizes:
            fn[sz]=f"g4/bl3_{v}_{sz}.bin" if hasattr(s.M,"fn") else f"{tmp}_{sz}.bin"        # a test stub has no fn: not cached
            if not os.path.exists(fn[sz]): ps.append((subprocess.Popen(["./blocks3",tmp+".ot",str(v),str(sz),str(dm),f"{fn[sz]}.{os.getpid()}"]),fn[sz]))
        for p,f in ps: assert p.wait()==0; os.rename(f"{f}.{os.getpid()}",f)
        os.remove(tmp+".ot"); dt=np.dtype([("a","i4"),("b","i4"),("i","i4"),("p","f4"),("c","f8")])
        for sz in sizes:
            with open(fn[sz],"rb") as f:
                for mark,wt,cell in itertools.product(range(3),range(2),range(3)): d=np.fromfile(f,dt,int(np.fromfile(f,"i8",1)[0])); s.block(("G2",sz,mark,wt,cell),d["a"].astype(int),d["b"].astype(int),d["c"],d["i"].astype(int))
            if not hasattr(s.M,"fn"): os.remove(fn[sz])
    def g3(s):
        v,N=s.M.v,s.M.N; m4,i4=s.ot[4]; m3,i3=s.ot[3]; m3=m3[:,:8]; m2,i2=s.ot[2]; bit=lambda q,*b: np.array([all(j>>k&1 for k in b) for j in range(q)]); one=lambda i: np.eye(1,N,i)[0]
        # squares.  (e,f,J,L), x = e∩f ; (e,J,L), x in region j of e
        j=np.nonzero(m4@bit(16,0,1)==1)[0]; m=m4[j]; r=(m*bit(16,0,1)).argmax(1); P=[(m,r>>2&1,r>>3&1,np.ones(len(j)),i4[j],16,2,3)]+[(m3[g],np.full(g.sum(),q>>1&1),np.full(g.sum(),q>>2&1),-m3[g,q].astype(float),i3[g],8,1,2) for q in (1,3,5,7) for g in [m3[:,q]>0]]
        for R in itertools.product((0,1),repeat=2):
            o=[]
            for m,p,q,w,i,n,J,L in P:
                x,y,c=m@bit(n,0,J)-p,m@bit(n,0,L)-q,m@bit(n,0,J,L)-p*q; X,Y=5-x-p,5-y-q; c1=m@bit(n,J,L)-c-p*q
                o.append((5*p+x,5*q+y,w*(c-x*y/4 if R[0] else 1.)*(c1-X*Y/(v-5) if R[1] else 1.),i))
            s.block(("G3",R),*[np.concatenate(z) for z in zip(*o)])
        # linear rows
        g=m4@bit(16,0,3)==1; pt=(m4*bit(16,0,3)).argmax(1)&7; T3={tuple(q):i for q,i in zip(m3,i3)}; acc={}
        for q,p,i in zip(m4[g],pt[g],i4[g]): acc.setdefault((tuple(int(a) for a in q[:8]+q[8:]),int(p)),np.zeros(N))[i]+=1
        for q,i in zip(m3,i3):
            q=tuple(int(a) for a in q)
            if q[2]<q[4]: continue                                                      # e2 <-> e3 gives the same row
            for r in (1,3,5,7):
                if q[r]: s.rows["tri",q,r]=acc.get((q,r),np.zeros(N))-q[r]*one(i)
        g=(m4@bit(16,0,2)==1)&(m4@bit(16,0,3)==1); a,b=(m4*bit(16,0,2)).argmax(1),(m4*bit(16,0,3)).argmax(1); h=m3@bit(8,0,2)==1; c=(m3*bit(8,0,2)).argmax(1)&3; two4,two3=m4@bit(16,0,1),m3@bit(8,0,1)
        for q,i in zip(m2,i2):
            n={1:int(q[1]),3:int(q[3])}; e4,e3=g&(two4==q[3]),h&(two3==q[3]); cnt=lambda r: np.bincount(i3[e3&(c==r)],minlength=N)
            for r,R in ((1,1),(1,3),(3,3)):
                if n[r]*(n[R]-(r==R))>0: s.rows["prod",int(q[3]),r,R]=np.bincount(i4[e4&(a&3==r)&(b&3==R)&(a!=b)],minlength=N)-(n[R]-(r==R))*cnt(r)-(n[r]-(r==R))*cnt(R)+n[r]*(n[R]-(r==R))*one(i)
            for r in (1,3):
                if n[r]: s.rows["sq",int(q[3]),r]=np.bincount(i4[e4&(a&3==r)&(a==b)],minlength=N)-3*cnt(r)+2*n[r]*one(i)
    def row(s,*p): return s.rows[p].copy()
    def cuts(s,T): return [(r.copy(),(p[0],),p) for p,r in s.rows.items() if r@T<-1e-7*np.abs(r*s.M.col).max()]
def mat(b,T): _,k,A,B,co,i=b; n=len(k); X=np.bincount(A*n+B,co*T[i],n*n).reshape(n,n); return (X+X.T)/2
def eig(P,T):                                                                           # [(smallest normalised eigenvalue, how many below -1e-6, size, name)]
    out=[]
    for b in P.blk: X=mat(b,T); dg=np.diag(X); d=np.sqrt(np.maximum(dg,1e-9*P.M.K**4)); w=np.linalg.eigvalsh(X/d/d[:,None]); out.append((w[0],int((w<-1e-6).sum()),len(w),b[0]))
    return sorted(out,key=lambda z:z[0])
# ---------------------------------------------------------------- tests: blocks3.py brute [v,K ...] | real <0|1|3> | point <K>
def direct3(P,E,v):
    """G3 matrices {name: {(p,q): value}} and rows {params: value} straight from the definition"""
    V=range(v); D={b[0]:{} for b in P.blk if b[0][0]=="G3"}; cen=lambda J,c: np.array([(x in J)-len(J&c)/len(c) if x in c else 0 for x in V])
    def dmp(n,p,q,z):
        if n in D: D[n][p,q]=D[n].get((p,q),0)+z
    N=lambda e,x: sum(f&e=={x} for f in E); R={p:0 for p in P.rows}; reg=lambda t: tuple(sum(1 for x in V if sum((x in e)<<j for j,e in enumerate(t))==r) for r in range(1<<len(t)))
    for e in E:
        for x in e:
            cs=(e-{x},frozenset(V)-e); p=[5*(x in J)+len(J&cs[0]) for J in E]
            for Rr in itertools.product((0,1),repeat=2):
                z=np.zeros((10,v*v)); [np.add.at(z,q,np.outer(cen(J,cs[0]) if Rr[0] else np.eye(1,v)[0],cen(J,cs[1]) if Rr[1] else np.eye(1,v)[0]).ravel()) for q,J in zip(p,E)]
                for a,b in itertools.product(set(p),repeat=2): dmp(("G3",Rr),a,b,(N(e,x)-1)*(z[a]@z[b]))
        for f in E:
            i=len(e&f); rg={1:e-f,3:e&f}
            for r,Q in rg.items():
                for x in Q:
                    R["sq",i,r]+=(N(e,x)-1)*(N(e,x)-2)
                    for r2 in (1,3):
                        for y in rg[r2]:
                            if y!=x and ("prod",i,r,r2) in R: R["prod",i,r,r2]+=(N(e,x)-1)*(N(e,y)-1)
            for g in E:
                q=reg((e,f,g))
                for x in e:
                    t=("tri",q,1+2*(x in f)+4*(x in g))
                    if t in R: R[t]+=N(e,x)-1
    return D,R
def brute(cases):
    """every matrix and row against the definition, by enumeration of the points / of S,x / of e,x on small hypergraphs"""
    import random,time; from path_test import stub,rand_edges; rng=random.Random(3); gap={}; cov={}; perm=itertools.permutations
    def cmp(tag,b,T,D):
        k={int(q):j for j,q in enumerate(b[1])}; Y=np.zeros((len(k),)*2)
        for (p,q),z in D.items():
            if p in k and q in k: Y[k[p],k[q]]+=z
            else: assert abs(z)<1e-9,(b[0],p,q,z)                                          # a dropped key must be a zero row
        gap[tag]=max(gap.get(tag,0),np.abs(mat(b,T)-Y).max()); cov[tag]=cov.get(tag,0)+(np.abs(Y).max()>1e-9)
    for v,K in cases:
        E=[frozenset(e) for e in rand_edges(v,K,rng)]; M,T=stub(E,v); P=Blocks3(M); V=range(v); dm=-(-(v-1)//4); D={b[0]:{} for b in P.blk}; dmp=lambda n,p,q,z: D[n].__setitem__((p,q),D[n].get((p,q),0)+z) if n in D else None
        A={e:np.array([x in e for x in V],int) for e in E}; cen=lambda J,c: np.array([(x in J)-len(J&c)/len(c) if x in c else 0 for x in V])
        # G1: average over the ordered point choices of prod of differences, /2^n
        memo={}
        def avg(c,n):
            if (c,n) not in memo:
                U=np.array(list(perm(sorted(c),2*n)),int).reshape(-1,2*n); F=np.stack([np.prod(A[J][U[:,::2]]-A[J][U[:,1::2]],axis=1) for J in E]); memo[c,n]=F@F.T/len(U)/2**n
            return memo[c,n]
        for n in [b[0] for b in P.blk if b[0][0]=="G1"]:
            for e in E:
                for f in E:
                    c=[frozenset(x for x in V if (x in e)+2*(x in f)==r) for r in range(4)]
                    if tuple(map(len,c))!=n[1]: continue
                    G=np.prod([avg(c[r],n[2][r]) for r in range(4) if n[2][r]],axis=0); key=[sum(len(J&c[r])*6**r for r in range(4)) for J in E]
                    for a,b in itertools.product(range(K),repeat=2): dmp(n,key[a],key[b],G[a,b])
        # G2
        Z={}
        for sz in {b[0][1] for b in P.blk if b[0][0]=="G2"}:
            tot=comb(v,sz)
            for S in itertools.combinations(V,sz):
                S=frozenset(S); O=frozenset(V)-S
                for mark,xs in ((0,[None]),(1,O),(2,S)):
                    for x in xs:
                        W=1/tot/len(xs); p=[2*len(J&S)+(x in J) for J in E]; n=np.bincount(p,minlength=12); w=n[[0,10]].sum()-1 if x is None else sum(x in J for J in E)-dm
                        for cell in range(3):
                            if cell:
                                c=(S,O)[cell-1]-{x}
                                if not c: continue
                                Q=np.zeros((12,v)); [np.add.at(Q,q,cen(J,c)) for q,J in zip(p,E)]
                            else: Q=n[:,None].astype(float)
                            f=(Q[:,None]*n[None,:,None]).reshape(144,-1)          # Q_p n_q, key 12p+q
                            if not cell: f=(f.reshape(12,12)+f.reshape(12,12).T)*np.triu(np.ones((12,12)),1)+np.diag(np.diag(f.reshape(12,12))); f=f.reshape(144,1)   # n_p n_q over ordered pairs of edges, key p<=q
                            Z[sz,mark,1,cell]=Z.get((sz,mark,1,cell),0)+W*w*(Q@Q.T); Z[sz,mark,0,cell]=Z.get((sz,mark,0,cell),0)+W*(f@f.T)
        assert all(('G2',)+n in D or np.abs(z).max()<1e-12 for n,z in Z.items())
        for n,z in Z.items(): D[("G2",)+n]={(int(p),int(q)):z[p,q] for p,q in np.argwhere(np.abs(z)>1e-13)}
        # G3
        D3,R=direct3(P,E,v); D.update(D3)
        for b in P.blk: cmp(b[0][0],b,T,D[b[0]])
        mis=max(abs(P.row(*p)@T-z) for p,z in R.items()); gap["rows"]=max(gap.get("rows",0),mis); cov["rows"]=cov.get("rows",0)+sum(z!=0 for z in R.values()); print(f"  v={v} K={K}: blocks {len(P.blk)} rows {len(P.rows)}",flush=True)
    print("largest gap",gap,"nonzero matrices / rows compared",cov); assert max(gap.values())<1e-9
def report(P,T,by):
    e=eig(P,T)
    for t in sorted({by(z[3]) for z in e},key=str): w=[z for z in e if by(z[3])==t]; print("   ",t,f"{len(w)} blocks (largest {max(z[2] for z in w)}), min eigenvalue {w[0][0]:.2e} at {w[0][3]}, {sum(z[1] for z in w)} eigenvalues < -1e-6 in {sum(z[1]>0 for z in w)} blocks",flush=True)
def lin(P,T,K):
    for t in ("tri","prod","sq"):
        w=[(r@T/max(np.abs(r*(r<0))@T,1e-9),r@T,p) for p,r in P.rows.items() if p[0]==t]; print("   rows",t,len(w),"violated",sum(z[2] in [c[2] for c in P.cuts(T)] for z in w),"; most negative value/|negative part|: %.3f, value %.4g at %s"%min(w,key=lambda z:z[0]))
if __name__=="__main__":
    import sys,pickle,time; t=time.time(); by=lambda n: n[0] if n[0]!="G2" else n[0]+(" mark" if n[2] else "")+(" weighted" if n[3] else " moment")+(" vector" if n[4] else "")
    if sys.argv[1]=="brute": brute([tuple(map(int,a.split(','))) for a in sys.argv[2:]] or [(8,5),(9,8),(10,7),(11,6)])
    elif sys.argv[1]=="real":
        from l4e import *; import gold; E,v=gold.toft(); sd=int(sys.argv[2]); E=[tuple(sorted(e)) for e in E]; E,v=gold.split(E,v,sd) if sd else (E,v); M=LP4(v,len(E)); T=gold.Tvec(M,E); t1=time.time(); P=Blocks3(M); t2=time.time(); F=[set(e) for e in E]; Nx=[sum(f&e=={x} for f in F) for e in F for x in e]
        crit=[not gold.noncol(E[:j]+E[j+1:],v) for j in range(len(E))]; print(f"real example v={v} K={len(E)}: set-up {t2-t1:.1f}s; critical: {all(crit)} ({sum(crit)} of {len(E)} edges); min N_x(e) = {min(Nx)}, zero for {Nx.count(0)} of {len(Nx)} pairs"); report(P,T,by); lin(P,T,len(E))
        D,R=direct3(P,[frozenset(e) for e in E],v); g=max(abs(P.row(*p)@T-z)/max(1,abs(z)) for p,z in R.items())
        for b in P.blk:
            if b[0] in D: X=mat(b,T); Y=np.array([[D[b[0]].get((int(p),int(q)),0) for q in b[1]] for p in b[1]]); g=max(g,np.abs(X-Y).max()/np.abs(Y).max())
        print(f"   G3 identity on this example (matrices and {len(R)} rows, relative gap): {g:.1e}"); assert g<1e-9
    else:
        from lp4 import *; K=int(sys.argv[2]); M=LP4(23,K,1); x=pickle.load(open(f"g4/pb_23_{K}.pkl","rb"))["x"]; T=x*M.col; t1=time.time(); P=Blocks3(M); print(f"v=23 K={K}: set-up {time.time()-t1:.1f}s, {len(P.blk)} blocks, {sum(len(b[4]) for b in P.blk)} entries, min x {x.min():.1e}"); report(P,T,by); lin(P,T,K)
        for g in ("G1","G2","G3"): t1=time.time(); Blocks3(M,(g,)); print("  set-up",g,f"{time.time()-t1:.1f}s (cached)")
        from psd2 import Psd2; from loc import Loc
        for q in (Psd2(M),Loc(M,sizes=[11,10])): print("   for comparison",type(q).__name__,eig(q,T)[0])
    print(f"[{time.time()-t:.0f}s]")
