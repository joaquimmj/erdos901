#!/usr/bin/env python3
"""Local inequality at the first vertex of the all-blue edge, with THIS vertex x as the root of the triple counts.
Greedy colouring along a uniformly random order: red, unless the vertex completes a red edge.  No red edge, so some edge g is all blue.
Let x be its first vertex (position i) and q its second vertex.  Since x is blue, a = #{edges with last vertex x} >= 1; since q is blue it
completes a red edge e; e avoids the blue vertices of g, so e & g = {q} : l_g = #{edges e with last vertex q, e & g = {q}} >= 1.
b = #{edges with first vertex x}.  For polynomials phi_q (degree 2), psi (degree 3) with
   sum_{g first at x} phi_{q(g)}(a,b,l_g) + psi(a,b) >= 1[a >= 1 and some l_g >= 1]   for all integers a,b >= 0, a+b <= deg x, 0 <= l_g <= L
one gets  sum over x of E[left side] >= 1 , and E[left side | position of x] is linear in the triple counts rooted at x."""
import os, sys, numpy as np, highspy
from math import comb, perm
from scipy.sparse import csr_matrix
PM=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(2,0,0),(1,1,0),(0,2,0),(1,0,1),(0,1,1),(0,0,2)]
MON=[(0,0),(1,0),(0,1),(1,1),(2,0),(0,2),(2,1),(1,2),(3,0),(0,3)]
ZONE={"G":4,"A":1,"B":6,"L":3}            # bit 1: before x ; 2: between x and q ; 4: after q
def prob(ks,t,i,q,W,n):
    """probability that a labelled triple of exact type t follows the kinds ks (G first), x at position i, second vertex of g at position q.
    ks without G: q is ignored (kinds A and B only, B: everything after x)"""
    m,a,b,c,d=t; mb=(m>>2&1,m>>1&1,m&1)
    if any(mb[j]!=(ks[j]!="L") for j in range(3)): return 0.
    R={7:a,6:b,5:c,3:d,4:n-mb[0]-a-b-c,2:n-mb[1]-a-b-d,1:n-mb[2]-a-c-d}; al={}
    for J in R:
        z=7
        for j in range(3):
            if J>>(2-j)&1: z&=ZONE[ks[j]]
        al[J]=z
    if ks[0]=="G":
        Z=(i,q-i-1,W-q); must=4; no=0
        for j in (1,2):
            if ks[j]=="L":
                must|=4>>j
                if a+(b if j==1 else c)!=1: return 0.          # e & g = {q}
            elif ks[j]=="A": no|=4>>j
        opts=[J for J in R if J&must==must and not J&no and R[J]>0]
    else: Z=(i,0,W-i); opts=[None]
    tot=0.
    for J0 in opts:
        r=dict(R); w0=1.
        if J0: w0=r[J0]; r[J0]-=1
        st={(0,0,0):w0}
        for J,k in r.items():
            if not k: continue
            z=[h for h in range(3) if al[J]>>h&1]
            if not z: st={}; break
            for h in z[:0]: pass
            ns={}
            for f,w in st.items():
                def rec(p,left,g,ww):
                    if p==len(z)-1:
                        g=list(g); g[z[p]]+=left; g=tuple(g); ns[g]=ns.get(g,0.)+ww; return
                    for u in range(left+1): h=list(g); h[z[p]]+=u; rec(p+1,left-u,h,ww*comb(left,u))
                rec(0,k,f,w)
            st=ns
        for f,w in st.items():
            p=1.
            for h in range(3): p*=perm(Z[h],f[h]) if Z[h]>=f[h] else 0
            if p: tot+=w*p/perm(W,sum(f)+(1 if J0 else 0))
    return tot
class Table:
    """rows for T^(x): self.g[i,q] : 10 x (N+1) (monomials PM summed over g) ; self.u[i] : 10 x (N+1) (monomials MON).  Constants: to be multiplied by deg x
    for the monomial 1 of g[i,q] (column 0); the monomial 1 of u[i] is 1."""
    def __init__(s,M,cache=None):
        from check_root import can
        n,v,W,N=M.n,M.v,M.W,M.N; s.g={}; s.u=[]; p=None if cache is None else "%s/pivot_%d_%d.npz"%(cache,n,v)
        if p and os.path.exists(p):
            z=np.load(p); s.u=list(z["u"]); s.g={tuple(k):r for k,r in zip(z["k"],z["g"])}; return
        ot=[(t,1+M.id[can(t)]) for t in M.ot]; dup=lambda t:(t[0]>>1&1)==(t[0]&1) and t[2]==t[3]==0 and t[4]==n-(t[0]&1)-t[1]; one=lambda t: dup(t) and t[4]==0 and (t[0]>>2)==(t[0]&1)
        for i in range(v):
            U=np.zeros((10,N+1)); U[0,0]=1
            for e,(x,y) in enumerate(MON):
                k="A"*x+"B"*y
                if not k: continue
                full=k*3 if len(k)==1 else k+k[-1] if len(k)==2 else k
                for t,ix in ot:
                    if t[0]!=7 or (len(k)==1 and not one(t)) or (len(k)==2 and not dup(t)): continue
                    U[e,ix]+=prob(full,t,i,None,W,n)
            s.u.append(U)
            for q in range(i+1,v-n+2):
                if not i>=n-1: continue                        # a >= 1 needs n-1 vertices before x
                G=np.zeros((10,N+1)); G[0,0]=comb(W-q,n-2)/comb(W,n-1)
                for e,(x,y,z) in enumerate(PM):
                    k="A"*x+"B"*y+"L"*z
                    if not k: continue
                    full="G"+(k*2 if len(k)==1 else k)
                    for t,ix in ot:
                        if not t[0]>>2 or (len(k)==1 and not dup(t)): continue
                        G[e,ix]+=prob(full,t,i,q,W,n)
                s.g[i,q]=G
        if p: np.savez_compressed(p,u=np.array(s.u),k=np.array(list(s.g)),g=np.array(list(s.g.values())))
class Local:
    """separation for roots of degree d: best local polynomial at position i for given rooted counts"""
    def __init__(s,M,tab,L,nc=None):
        s.M,s.tab,s.d,s.L=M,tab,int(M.d),int(L); v,n=M.v,M.n; s.pos=[i for i in range(v) if any((i,q) in tab.g for q in range(v))]; s.cl={}; s.G={}; s.act={}; s.con={}
        for i in s.pos:
            Q=[q for q in range(v) if (i,q) in tab.g]; k=len(Q) if nc is None else min(nc,len(Q)); s.cl[i]=[list(map(int,x)) for x in np.array_split(Q,k)]; G=[]
            for c in s.cl[i]: R=sum(tab.g[i,q] for q in c).copy(); R[0,0]*=s.d; G.append(R)
            s.G[i]=G
        s.ab=[(a,b) for a in range(s.d+1) for b in range(s.d+1-a)]
    def cons(s,nc):
        """A z >= lo ; z = (phi: 10 per class, psi: 10, mu, nu per (a,b))"""
        if nc in s.con: return s.con[nc]
        r=[];c=[];x=[];lo=[]; m=len(s.ab); o1=10*nc; o2=o1+10; o3=o2+m
        def put(items,b):
            k=len(lo)
            for j,y in items:
                if y: r.append(k);c.append(j);x.append(y)
            lo.append(b)
        for u,(a,b) in enumerate(s.ab):
            psi=[(o1+e,float(a**i*b**j)) for e,(i,j) in enumerate(MON)]
            if b==0: put(psi,0.); continue
            for l in range(s.L+1):
                ph=[float(a**i*b**j*l**h) for i,j,h in PM]
                for q in range(nc):
                    it=[(10*q+e,p) for e,p in enumerate(ph)]; put(it+[(o2+u,-1.)],0.)
                    if l and a: put(it+[(o3+u,-1.)],0.)
            put(psi+[(o2+u,float(b))],0.)
            if a: put(psi+[(o2+u,b-1.),(o3+u,1.)],1.)
        s.con[nc]=(csr_matrix((x,(r,c)),shape=(len(lo),o3+m)),np.array(lo)); return s.con[nc]
    def solve(s,i,t1):
        """t1 = (1,T) average over the roots of degree d.  returns (value, row)"""
        G=s.G[i]; nc=len(G); A,lo=s.cons(nc); m=len(s.ab); nz=A.shape[1]; cost=np.concatenate([R@t1 for R in G]+[s.tab.u[i]@t1,np.zeros(2*m)]); D=float(max(s.d,s.L))
        sc=np.r_[np.tile([D**sum(p) for p in PM],nc),[D**sum(p) for p in MON],np.ones(2*m)]; big=np.r_[np.full(10*nc+10,30.),np.full(2*m,1e3)]
        act=s.act.get(i); act=np.arange(0,len(lo),7) if act is None else act; As=A.multiply(1/sc).tocsr()
        for it in range(40):
            B=As[act]; h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); lp=highspy.HighsLp(); lp.num_col_=nz; lp.num_row_=len(act); lp.col_cost_=cost/sc; lp.col_lower_=-big; lp.col_upper_=big; lp.row_lower_=lo[act]; lp.row_upper_=np.full(len(act),1e30)
            lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=B.indptr,B.indices,B.data; h.passModel(lp); h.run(); x=np.array(h.getSolution().col_value); viol=lo-As@x; bad=np.where(viol>1e-9)[0]; bad=np.setdiff1d(bad,act)
            if not len(bad): break
            if len(bad)>400: bad=bad[np.argsort(-viol[bad])[:400]]
            act=np.union1d(act,bad)
        s.act[i]=act if len(act)<4000 else None; x=x/sc; x[10*nc]+=max(0,(lo-A@x).max())*(s.d+2)+1e-12      # repair: raise the constant of psi
        e=sum(x[10*j:10*j+10]@G[j] for j in range(nc))+x[10*nc:10*nc+10]@s.tab.u[i]; return e@t1,e,x[:10*nc+10]
