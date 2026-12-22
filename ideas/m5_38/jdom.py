# jdom.py: weighted pair counting for the cover vectors (generalises (iii)).
# Rows q (pairs red-blue; t-red, t-blue, edges at t for each free t; t-t'; red-red; blue-blue; red and blue degree sums): each edge e contributes p_q(e) and the total over the K edges is >= need_q.
# For weights w>=0 with w.p(e) <= M for every edge profile e:  sum over the relevant edges of (M - w.p_c) X_c <= K M - w.need.      (every other edge contributes at most M)
import numpy as np, highspy
from itertools import permutations
from fractions import Fraction as Q
from math import gcd
bc=lambda x: bin(x).count("1"); C2=lambda n: n*(n-1)//2
class J:
    def __init__(s,h,sr,b,K):
        s.h,s.s,s.b,s.K=h,sr,b,K; H=1<<h; v=h+sr+b; dm=-(-(v-1)//4); s.pairs=[(t,u) for t in range(h) for u in range(t)]
        s.pr=lambda U,i,j: [i*j]+[z for t in range(h) for z in ((U>>t&1)*i,(U>>t&1)*j,U>>t&1)]+[(U>>t&1)*(U>>u&1) for t,u in s.pairs]+[C2(i),C2(j),i,j]
        s.need=np.array([sr*b]+[sr,b,dm]*h+[1]*len(s.pairs)+[C2(sr),C2(b),dm*sr,dm*b]); a=[5-bc(U) for U in range(H)]
        s.irr=np.array([s.pr(U,i,a[U]-i) for U in range(H) for i in range(1,a[U])]); s.rel=np.array([s.pr(U,a[U],0) for U in range(H)]+[s.pr(U,0,a[U]) for U in range(H)]); s.n=len(s.need)
        s.lp=highspy.Highs(); s.lp.setOptionValue("output_flag",False); s.lp.setOptionValue("threads",1); inf=highspy.kHighsInf; s.lp.addVars(s.n,np.zeros(s.n),np.full(s.n,inf)); P=np.unique(np.vstack([s.irr,s.rel]),axis=0)
        for r in P: ix=np.nonzero(r)[0].astype(np.int32); s.lp.addRow(-inf,1.,len(ix),ix,r[ix].astype(float))
        s.lp.changeObjectiveSense(highspy.ObjSense.kMaximize); s.W={}      # integer weights found so far -> row
    def row(s,w):
        """integer weights -> (coefficients >=0, right side), exact"""
        w=np.array(w,dtype=np.int64); assert (w>=0).all(); M=int(max((s.irr@w).max(),(s.rel@w).max())); return M-s.rel@w, s.K*M-int(s.need@w)
    def sep(s,X):
        """a weight vector whose inequality X violates, or None"""
        c=(s.need-s.rel.T@X).astype(float); s.lp.changeColsCost(s.n,np.arange(s.n,dtype=np.int32),c); s.lp.run(); z=s.lp.getInfo().objective_function_value+X.sum()-s.K
        if z<1e-7: return None
        w=[Q(float(a)).limit_denominator(60) for a in s.lp.getSolution().col_value]; d=1
        for a in w: d=d*a.denominator//gcd(d,a.denominator)
        w=[max(0,int(a*d)) for a in w]; g,r=s.row(w); return tuple(w) if g@X>r else None
    def orbit(s,w):
        """images under the permutations of the free vertices (and the exchange red-blue if s=b)"""
        w=list(w); out=set(); m=s.h*3+1
        for p in permutations(range(s.h)):
            for sw in ((0,1) if s.s==s.b else (0,)):
                y=[w[0]]+[0]*(s.n-1)
                for t in range(s.h): a=w[1+3*t:4+3*t]; y[1+3*p[t]:4+3*p[t]]=[a[1],a[0],a[2]] if sw else a
                for k,(t,u) in enumerate(s.pairs): y[m+s.pairs.index((max(p[t],p[u]),min(p[t],p[u])))]=w[m+k]
                e=w[-4:]; y[-4:]=[e[1],e[0],e[3],e[2]] if sw else e; out.add(tuple(y))
        return out
    def learn(s,X,G,r,cap=400):
        """add the inequalities violated by the vectors X; returns new (G,r) and the number of vectors removed"""
        n0=len(X); done=0
        while len(X) and done<cap:
            w=s.sep(X[0].astype(int)); done+=1
            if w is None: X=X[1:]; continue
            O=[o for o in s.orbit(w) if o not in s.W]; R=[s.row(o) for o in O]; s.W.update(zip(O,R)); g=np.array([a for a,_ in R]); q=np.array([b for _,b in R]); G=np.vstack([G,g]); r=np.r_[r,q]; X=X[(X.astype(np.int64)@g.T<=q).all(1)]
        return G,r,done
if __name__=="__main__":        # brute force: random hypergraphs with all pairs covered and the degree condition satisfy random weighted inequalities
    import itertools; rng=np.random.default_rng(1); n=0; tight=10**9
    for t in range(200):
        v=int(rng.integers(9,14)); E=set(); P={p for p in itertools.combinations(range(v),2)}
        while P:
            p=list(P)[rng.integers(len(P))]; rest=[x for x in range(v) if x not in p]; best=max((tuple(sorted(p+tuple(rng.choice(rest,3,replace=False)))) for _ in range(30)),key=lambda e: sum(q in P for q in itertools.combinations(e,2))); E.add(best); P-=set(itertools.combinations(best,2))
        for _ in range(6):
            h=int(rng.integers(1,4)); sr=int(rng.integers(1,v-h)); o=rng.permutation(v); F,S,B=list(o[:h]),set(o[h:h+sr]),set(o[h+sr:]); X=np.zeros(2<<h,int); q=J(h,sr,v-h-sr,len(E))
            for e in E:
                U=sum(1<<i for i in range(h) if F[i] in e)
                if not B&set(e): X[U]+=1
                elif not S&set(e): X[(1<<h)+U]+=1
            assert q.sep(X) is None
            for _ in range(40):
                w=rng.integers(0,7,q.n)*(rng.random(q.n)<.4)
                for y in q.orbit(tuple(int(a) for a in w)): g,r=q.row(y); assert g.min()>=0 and g@X<=r; tight=min(tight,r-g@X); n+=1
    print("inequalities checked",n,"smallest slack",tight)
