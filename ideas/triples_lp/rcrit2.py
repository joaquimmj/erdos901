#!/usr/bin/env python3
"""rcrit.py with the best polynomial at each position.  The root has maximum degree d, so a_i + b_i <= d at every vertex, and
1[a>=1 and b>=1] <= p(a,b) for every polynomial p with p >= the indicator on the integer points a,b>=0, a+b<=d.
 with an edge e0 on positions P:  deg p = 2 ;  without e0 : deg p = 3 (a^2 b etc. are triple counts).
Usage: rcrit2.py n v K d [w] [--pairs] [-v]"""
import sys, time, numpy as np, highspy
from itertools import combinations
from math import comb, factorial as F
from rlp import RLP, can
MON=[(0,0),(1,0),(0,1),(1,1),(2,0),(0,2),(2,1),(1,2),(3,0),(0,3)]
def best(mom,D,deg3):
    """min p.mom over p >= indicator on a+b<=D"""
    m=len(mom); g=[(a,b) for a in range(D+1) for b in range(D+1-a)]; A=np.array([[float(a**i*b**j) for i,j in MON[:m]] for a,b in g]); lo=np.array([float(a>0 and b>0) for a,b in g])
    sc=np.abs(A).max(0); A=A/sc; h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); lp=highspy.HighsLp(); lp.num_col_=m; lp.num_row_=len(g); lp.col_cost_=mom/sc; lp.col_lower_=-3.*sc; lp.col_upper_=3.*sc; lp.row_lower_=lo; lp.row_upper_=np.full(len(g),1e30)
    lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_=np.arange(len(g)+1)*m; lp.a_matrix_.index_=np.tile(np.arange(m),len(g)); lp.a_matrix_.value_=A.ravel(); h.passModel(lp); h.run()
    p=np.array(h.getSolution().col_value)/sc
    viol=max(0,(lo-(A*sc)@p).max()); p[0]+=viol+1e-12; return p
class Crit2:
    verb=False; th=1.0; tol=1e-6
    def __init__(s,M,rs=(0,),D=None,cond=True):
        n,v,W=M.n,M.v,M.W; s.M=M; s.D=D or M.d; C=np.array([[comb(a,b) if a>=b>=0 else 0 for b in range(n+2)] for a in range(v+1)],float); g=lambda A,b: C[A,b] if b>=0 else np.zeros(np.shape(A))
        fr=lambda *a: F(a[0])/np.prod([float(F(q)) for q in a[1:]]) if min(a)>=0 else np.inf
        s.lib=[np.array([[0,1,0,0,0,0.],[0,0,1,0,0,0],[0,0,0,1,0,0]]),None]; s.G=[]; pos=np.arange(v); s.rs=rs
        for r in rs if cond else ():
            for m0 in (0,1):
                n0=n-m0; R=W-n0; P=[p for p in combinations([q for q in range(v) if q!=r],n0)]
                if len(P)>4000: P=[P[j] for j in np.random.default_rng(1).choice(len(P),4000,replace=False)]
                ip=np.zeros((len(P),v),int); ip[np.arange(len(P))[:,None],np.array(P)]=1; lt=np.cumsum(ip,1)-ip; gt=n0-lt-ip
                ql=pos-(pos>r)-lt; qg=W-lt-gt-ip-ql-(pos!=r)*(1-ip); isr=pos==r; bef=(pos>r); aft=(pos<r); Ds=[{} for _ in range(5)]
                def acc(D,ix,X):
                    if X.any(): D[ix]=D.get(ix,0)+X
                for mf in (0,1):
                    nf=n-mf
                    for k in M.ir(m0,mf):
                        d=comb(n0,k)*comb(R,nf-k)
                        for D,L,Q,ok in ((Ds[0],lt,ql,bef),(Ds[1],gt,qg,aft)):
                            X=np.where(ip==1,g(L,k-1)*g(Q,nf-k),g(L,k)*g(Q,nf-k-1))/d
                            acc(D,M.Np(m0,mf,k),X*(~isr) if not mf else np.where(isr,g(L,k)*g(Q,nf-k)/d,X*ok))
                for t in M.ot:
                    mm,a,b,c,d=t
                    if mm>>2!=m0: continue
                    mf,mg=mm>>1&1,mm&1; nf,ng=n-mf,n-mg; ix=M.id[can(t)]; f0,g0=nf-a-b-d,ng-a-c-d; z=fr(n0,a,b,c,n0-a-b-c)*fr(R,d,f0,g0,R-d-f0-g0)
                    # f last at i, g first at i : only the pivot in common
                    if mf and mg: X=isr*g(lt,b)*g(gt,c)*g(ql,f0)*g(qg,g0)/z if a+d==0 else None
                    elif a+d==1:
                        X=np.where((ip==1)==(a==1),g(lt,b)*g(gt,c)*g(ql,f0)*g(qg,g0),0)/z*(~isr)
                        if mf: X=X*bef
                        if mg: X=X*aft
                    else: X=None
                    if X is not None: acc(Ds[2],ix,X)
                    # f and g both last (first) at i
                    for D,L,Q,ok in ((Ds[3],lt,ql,bef),(Ds[4],gt,qg,aft)):
                        m3=lambda L,a,b,c: g(L,a)*g(np.maximum(L-a,0),b)*g(np.maximum(L-a-b,0),c)*(L>=a+b+c)
                        X=np.where(ip==1,m3(L,a-1,b,c)*m3(Q,d,f0,g0) if a else 0.,m3(L,a,b,c)*m3(Q,d-1,f0,g0) if d else 0.)/z*(~isr)
                        if mf or mg: X=X*ok
                        if mf and mg: X=X+isr*m3(L,a,b,c)*m3(Q,d,f0,g0)/z
                        acc(D,ix,X)
                s.G.append((r,m0,M.Np(m0,m0,n0),P,Ds))
        # unconditional moments, list over positions of 10 linear forms [const, coef]
        s.U=[]
        for r in rs:
            tab=[]
            for i in range(v):
                nb=i-(r<i); na=v-1-i-(r>i); piv=int(i!=r); rows=np.zeros((10,M.N+1)); rows[0,0]=1
                side={'L':(nb,r<=i),'F':(na,r>=i)}
                for q,k in ((1,'L'),(2,'F')):
                    nn,rk=side[k]; rows[q,0]+=M.cn[0]*piv*comb(nn,n-1)/comb(W,n)
                    if rk: rows[q,0]+=M.cn[1]*comb(nn,n-1-piv)/comb(W,n-1)
                def ways(ks,t):    # placements of e1,e2(,e3) with kinds ks around position i
                    m,a,b,c,d=t; mb=[m>>2&1,m>>1&1,m&1]; reg={7:a,6:b,5:c,3:d}
                    for j in range(3): reg[4>>j]=n-mb[j]-sum(x for q,x in reg.items() if q in(7,6,5,3) and q&(4>>j))
                    for j,k in enumerate(ks):
                        if mb[j] and not side[k][1]: return 0
                        if not mb[j] and not piv: return 0
                    if piv:
                        if a<1: return 0
                        reg[7]-=1
                    lb,la=nb,na; w=1.
                    for q,x in reg.items():
                        S={ks[j] for j in range(3) if q&(4>>j)}
                        if x and len(S)>1: return 0
                        if S=={'L'}: w*=comb(lb,x); lb-=x
                        elif S=={'F'}: w*=comb(la,x); la-=x
                        elif x: return 0
                        if min(la,lb)<0: return 0
                    return w
                for t,(tt) in zip(M.ot,s.tot3(M)):
                    ix=M.id[can(t)]
                    for q,ks in ((6,'LLF'),(7,'LFF'),(8,'LLL'),(9,'FFF')):
                        w=ways(ks,t)
                        if w: rows[q,1+ix]+=w/tt
                    m,a,b,c,d=t             # pairs: (e1,e2,e2)
                    if (m>>1&1)==(m&1) and b==c==0 and d==n-(m&1)-a:
                        for q,ks in ((3,'LFF'),(4,'LLL'),(5,'FFF')):
                            w=ways(ks,t)
                            if w: rows[q,1+ix]+=w/tt
                tab.append(rows)
            s.U.append((r,tab))
    @staticmethod
    def tot3(M):
        for m,a,b,c,e in M.ot:
            n1,n2,n3=M.n-(m>>2&1),M.n-(m>>1&1),M.n-(m&1); q=[a,b,c,e,n1-a-b-c,n2-a-b-e,n3-a-c-e]; z=F(M.W)
            for x in q+[M.W-sum(q)]: z//=F(x)
            yield float(z)
    def cuts(s,T,num=25):
        rows=[];tags=[]; t1=np.r_[1.,T]
        for r,tab in s.U:
            e=np.zeros(s.M.N+1); e[0]=-s.th; ps=[]
            for i,R in enumerate(tab):
                p=best(R@t1,s.D,True); e+=p@R; ps.append(p)
            s.un=e@t1
            if s.un<-s.tol: rows.append(e); tags.append("H:%d;%s"%(r,";".join(",".join("%r"%x for x in p) for p in ps)))
        s.worst=0; L=s.lib[0]
        for r,m0,i0,P,Ds in s.G:
            V=np.stack([np.full((len(P),s.M.v),T[i0])]+[sum(T[i]*X for i,X in D.items())+np.zeros((len(P),s.M.v)) for D in Ds]); mv=lambda: np.tensordot(L,V,1)
            Q=mv(); val=Q.min(0).sum(1)/T[i0]-s.th; o=np.argsort(val)[:12]; new=[]
            for j in o:                                    # improve the library on the most violated patterns
                for i in range(s.M.v):
                    p=best(V[:,j,i]/T[i0],s.D,False)
                    if p@V[:,j,i]<Q[:,j,i].min()-1e-6*T[i0] and all(np.abs(p-q).max()>1e-7 for q in new[-60:]): new.append(p)
            if new: L=np.vstack([L,new]); Q=mv()
            val=Q.min(0).sum(1)/T[i0]-s.th; ch=Q.argmin(0); o=np.argsort(val)[:num]; s.worst=min(s.worst,val[o[0]])
            for j in o:
                if val[j]>-1e-6: break
                e=np.zeros(s.M.N+1); p=L[ch[j]]; e[1+i0]+=p[:,0].sum()-s.th
                for c,D in enumerate(Ds):
                    for i,X in D.items(): e[1+i]+=X[j]@p[:,c+1]
                rows.append(e); tags.append("G:%d,%d:%s;%s"%(r,m0,",".join(map(str,P[j])),";".join(",".join("%r"%x for x in q) for q in p)))
        s.lib[0]=L[:400] if len(L)<400 else np.vstack([L[:3],L[-397:]])
        if s.verb: print("   uncond %.4f  cond worst %.4f cuts %d lib %d"%(s.un,s.worst,len(rows),len(s.lib[0])),flush=True)
        return rows,tags
if __name__=="__main__":
    t0=time.time(); a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; M=RLP(*a[:4],a[4] if len(a)>4 else 0,"--pairs" in sys.argv,rootmax=True); G=Crit2(M,cond="--u" not in sys.argv); G.verb="-v" in sys.argv
    if G.verb: print("setup %.0fs"%(time.time()-t0),flush=True)
    z,l,mu=M.run(verb=G.verb,cuts=G.cuts); print(*a,"margin %.2e"%z,"EXCLUDED" if z<-1e-8 else "open",len(M.R),"%.0fs"%(time.time()-t0),flush=True)
