#!/usr/bin/env python3
"""Best local inequality for the all-blue edge (see blue.py).  Order with the root x first.  At a pivot position i: a=#edges last at i,
b=#edges first at i, and for each edge g first at i, l_g=#edges last at the second vertex q(g) of g.  If the greedy blue edge g has first
vertex i then a>=1 and l_g>=1.  For any functions with
   sum_{g first at i} phi_{q(g)}(a,b,l_g) + psi(a,b) >= 1[a>=1 and some l_g>=1]    (a+b<=D, 0<=l<=D-1)
the sum over i of the expectations is >= 1.  phi: degree 2, psi: degree 3, so the expectations are linear in the triple counts.
Usage: blue2.py n v K d [w] [-v] (rooted at a vertex of maximum degree d, all pairs covered)"""
import sys, time, os, pickle, numpy as np, highspy
from math import comb, factorial as F
from scipy.sparse import coo_matrix, csr_matrix
from rlp import RLP, can
from rcrit2 import Crit2, MON
from blue import Blue
PM=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(2,0,0),(1,1,0),(0,2,0),(1,0,1),(0,1,1),(0,0,2)]     # a,b,l
KIND={(1,0,0):'A',(0,1,0):'B',(0,0,1):'L'}
ZON={'G':{2},'A':{0},'B':{1,2},'L':{0,1}}
def ways(ks,t,i,q,W,n,mb=None):
    """placements (as position sets) of a labelled triple of exact type t with e_j of kind ks[j]; i, q pivot positions among the W others"""
    m,a,b,c,d=t; one=mb is None; mb=mb or (m>>2&1,m>>1&1,m&1); reg={7:a,6:b,5:c,3:d}
    for j in range(3): reg[4>>j]=n-mb[j]-a-(b+c if j==0 else b+d if j==1 else c+d)
    for j in range(3):
        if one and mb[j] and ks[j] in 'GB': return 0        # one root: x is first
    must_i=sum(4>>j for j in range(3) if ks[j] in 'GAB'); may_i=sum(4>>j for j in range(3) if ks[j]=='L'); must_q=sum(4>>j for j in range(3) if ks[j] in 'GL'); may_q=sum(4>>j for j in range(3) if ks[j]=='B')
    al={r:set.intersection(*[ZON[ks[j]] for j in range(3) if r>>(2-j)&1]) for r in reg}; Z=(i,q-i-1,W-1-q); tot=0
    subs=lambda x:[s for s in range(8) if s&~x==0]
    for x in subs(may_i):
        for y in subs(may_q):
            R=dict(reg); R[must_i|x]-=1; R[must_q|y]-=1
            if min(R.values())<0: continue
            st={Z:1}
            for r,k in R.items():
                if not k: continue
                ns={}; z=sorted(al[r])
                if not z: st={}; break
                for f,w in st.items():
                    for u in (range(k+1) if len(z)==2 else (k,)):
                        g=list(f); ww=w*comb(g[z[0]],u); g[z[0]]-=u
                        if len(z)==2: ww*=comb(g[z[1]],k-u); g[z[1]]-=k-u
                        if ww: g=tuple(g); ns[g]=ns.get(g,0)+ww
                st=ns
            tot+=sum(st.values())
    return tot
def table(M):
    """mom[i,q] = 10 x (N+1) array: sum over g (first i, second q) of the monomials PM"""
    p="/tmp/blue2_%d_%d.pkl"%(M.n,M.v)
    if os.path.exists(p): return pickle.load(open(p,"rb"))
    n,W=M.n,M.W; res={}; T3=[(t,1+M.id[can(t)],z) for t,z in zip(M.ot,Crit2.tot3(M)) if t[0]<4]
    T2=[x for x in T3 if (x[0][0]>>1&1)==(x[0][0]&1) and x[0][2]==x[0][3]==0 and x[0][4]==n-(x[0][0]&1)-x[0][1]]
    for i in range(W-n+1):
        for q in range(i+1,W-n+2):
            R=np.zeros((10,M.N+1)); R[0,0]=comb(W-1-q,n-2)/comb(W,n)        # times (K-d) later
            for e,(x,y,z) in enumerate(PM):
                if x+y+z==1:
                    k=KIND[x,y,z]
                    for t,ix,tt in T2:
                        w=ways('G'+k+k,t,i,q,W,n)
                        if w: R[e,ix]+=w/tt
                elif x+y+z==2:
                    k='A'*x+'B'*y+'L'*z
                    for t,ix,tt in T3:
                        w=ways('G'+k,t,i,q,W,n)
                        if w: R[e,ix]+=w/tt
            res[i,q]=R
    pickle.dump(res,open(p,"wb")); return res
class Blue2:
    verb=False; th=1.0; tol=1e-6
    def __init__(s,M,D=None):
        s.M=M; s.D=D or M.d; s.T={k:np.concatenate([R[:,:1]*(M.K-M.d),R[:,1:]],1) for k,R in table(M).items()}; s.U=Crit2(M,(0,),s.D,cond=False).U[0][1]; W,n=M.W,M.n; D=s.D
        s.ab=[(a,b) for a in range(D+1) for b in range(D+1-a)]; s.piv=list(range(W-n+1)); s.con={}
    def build(s,nc):
        """constraint matrix for nc classes: vars phi(10 nc), psi(10), mu(ab), nu(ab)"""
        if nc in s.con: return s.con[nc]
        r=[];c=[];x=[];lo=[]; m=len(s.ab); o1=10*nc; o2=o1+10; o3=o2+m; k=0
        def put(items,b):
            nonlocal k
            for j,v in items: r.append(k);c.append(j);x.append(v)
            lo.append(b); k+=1
        for u,(a,b) in enumerate(s.ab):
            psi=[(o1+e,float(a**i*b**j)) for e,(i,j) in enumerate(MON)]
            if b==0: put(psi,0.); continue
            for l in range(s.D):
                ph=[float(a**i*b**j*l**h) for i,j,h in PM]
                for q in range(nc):
                    it=[(10*q+e,p) for e,p in enumerate(ph) if p]; put(it+[(o2+u,-1.)],0.)
                    if l and a: put(it+[(o3+u,-1.)],0.)
            put(psi+[(o2+u,float(b))],0.)
            if a: put(psi+[(o2+u,b-1.),(o3+u,1.)],1.)
        A=csr_matrix((x,(r,c)),shape=(k,o3+m)); s.con[nc]=(A,np.array(lo)); return s.con[nc]
    def pivot(s,i,t1):
        qs=sorted(q for j,q in s.T if j==i); nc=len(qs); A,lo=s.build(nc); Ms=[]
        Ms=[s.T[i,q] for q in qs]
        cost=np.concatenate([R@t1 for R in Ms]+[s.U[i+1]@t1,np.zeros(A.shape[1]-10*nc-10)])
        D=float(s.D); sc=np.r_[np.tile([D**sum(p) for p in PM],nc),[D**sum(p) for p in MON],np.ones(A.shape[1]-10*nc-10)]
        h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); lp=highspy.HighsLp(); lp.num_col_=A.shape[1]; lp.num_row_=A.shape[0]; B=A.copy(); B=B.multiply(1/sc).tocsr()
        big=np.where(np.arange(A.shape[1])<10*nc+10,3*sc,50.); lp.col_cost_=cost/sc; lp.col_lower_=-big; lp.col_upper_=big; lp.row_lower_=lo; lp.row_upper_=np.full(len(lo),1e30)
        lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=B.indptr,B.indices,B.data; h.passModel(lp); h.run(); x=np.array(h.getSolution().col_value)/sc
        # repair rounding: recompute mu, nu exactly from phi, then shift psi's constant
        x[10*nc]+=max(0,(lo-A@x).max())*(s.D+2)+1e-11
        e=np.zeros(s.M.N+1)
        for j,R in enumerate(Ms): e+=x[10*j:10*j+10]@R
        e+=x[10*nc:10*nc+10]@s.U[i+1]; return e,x[:10*nc+10]
    def cuts(s,T):
        t1=np.r_[1.,T]; e=np.zeros(s.M.N+1); vals=[]; xs=[]
        for i in s.piv: r,x=s.pivot(i,t1); e+=r; vals.append(r@t1); xs.append(x)
        if s.verb: print("   blue2 sum %.4f"%sum(vals)," ".join("%.3f"%v for v in vals),flush=True)
        s.last=sum(vals); e[0]-=s.th
        return ([e],["J:"+"|".join(",".join("%.12g"%z for z in x) for x in xs)]) if e@t1<-s.tol else ([],[])
if __name__=="__main__":
    t0=time.time(); a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; M=RLP(*a[:4],a[4] if len(a)>4 else 0,True,rootmax=True); G=Blue2(M); G.verb="-v" in sys.argv
    if G.verb: print("setup %.0fs"%(time.time()-t0),flush=True)
    z,l,mu=M.run(cuts=G.cuts); print(*a,"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open","%.0fs"%(time.time()-t0),flush=True)
