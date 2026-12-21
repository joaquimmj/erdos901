#!/usr/bin/env python3
"""Level-2 LP rooted at a witness cut (R,B) (only monochromatic edge: e, inside R).  Symmetrised over Sym(R) x Sym(B).
Unknowns: n_j = #edges with j vertices in R (1<=j<=n-1; n_n=1, n_0=0) and P(j1,j2,x,y) = #ordered pairs f!=g of types j1,j2 with
x common vertices in R and y in B.  Every row is an expectation over placements of a product of two forms >= 0 (exact combinatorics,
floating arithmetic).  mode N any witness ; I |R| maximal ; II |B| maximal.
Usage: wlp2.py n v K mode [r ...]"""
import sys, itertools, time, numpy as np, highspy
from math import comb
from scipy.sparse import csr_matrix
class W2:
    def __init__(s,n,v,K,r,mode="N",nvec=None):
        s.n,s.v,s.K,s.r,s.b,s.mode=n,v,K,r,v-r,mode; b=s.b; s.J=[j for j in range(1,n+1) if j<=r and n-j<=b]
        s.pt=[(j,k,x,y) for j in s.J for k in s.J if j<=k for x in range(max(0,j+k-r),j+1) for y in range(max(0,2*n-j-k-b),n-k+1) if x+y<n and not(j==k==n)]
        s.N=len(s.J)+len(s.pt); s.nj={j:i for i,j in enumerate(s.J)}; s.pi={}
        for i,(j,k,x,y) in enumerate(s.pt): s.pi[j,k,x,y]=s.pi[k,j,x,y]=len(s.J)+i
        s.op=[(j,k,x,y) for j in s.J for k in s.J for x in range(n+1) for y in range(n+1) if (j,k,x,y) in s.pi]
        s.ix=np.array([s.pi[t] for t in s.op]); s.oj=np.array([s.nj[t[0]] for t in s.op]); s.ok=np.array([s.nj[t[1]] for t in s.op])
        s.C=np.array([[comb(i,j) for j in range(n+2)] for i in range(v+2)],float); s.rows=[]; s.tags=[]; s.eq=[]; s.tab={}
        s.d0=-(-(v-1)//(n-1)); s.build(nvec)
    def side(s,m,sz):
        """prob table on a side of size m: [a11,a10,a01] -> vector over s.op of P(f part in A1, g part in A2)"""
        key=(m,sz); u={}
        def P(a11,a10,a01):
            k=(a11,a10,a01)
            if k in u: return u[k]
            z={}; o=[]
            for t in s.op:
                p,q,x=(t[0],t[1],t[2]) if sz=="R" else (s.n-t[0],s.n-t[1],t[3])
                if (p,q,x) not in z:
                    c=0
                    for h in range(p-x+1):
                        if a11-x-h<0 or p-x-h>a10: continue
                        c+=comb(a11,x)*comb(a11-x,h)*comb(a10,p-x-h)*comb(a11-x-h+a01,q-x)
                    z[p,q,x]=c/(comb(m,x)*comb(m-x,p-x)*comb(m-p,q-x))
                o.append(z[p,q,x])
            u[k]=np.array(o); return u[k]
        return P
    def sing(s,aR,aB): return np.array([comb(aR,j)*comb(aB,s.n-j)/(comb(s.r,j)*comb(s.b,s.n-j)) for j in s.J],float)
    def form(s,F,cR,cB):
        """F: ('f',k) f(S)-k with flip bit ; returns const, [(coef, allowed(cellbits R), allowed(cellbits B), typemask)]"""
        return F
    def prod(s,F,G,cR,cB,tag):
        if min(cR+cB)<0: return
        """cells are lists of sizes; a form = (const,[(coef,set of allowed R cells,set of allowed B cells,typemask or None)])"""
        c1,T1=F; c2,T2=G; row=np.zeros(s.N+1); row[0]=c1*c2; q=len(s.J)
        siz=lambda c,A:sum(c[i] for i in A if i<len(c))
        for c,T in ((c2,T1),(c1,T2)):
            if c:
                for a,AR,AB,m in T:
                    z=s.sing(siz(cR,AR),siz(cB,AB)); z=z*m if m is not None else z; row[1:1+q]+=c*a*z
        for a,AR,AB,m in T1:
            for a2,BR,BB,m2 in T2:
                z=s.sing(siz(cR,AR&BR),siz(cB,AB&BB)); 
                if m is not None: z=z*m
                if m2 is not None: z=z*m2
                row[1:1+q]+=a*a2*z
                p=s.PR(siz(cR,AR&BR),siz(cR,AR-BR),siz(cR,BR-AR))*s.PB(siz(cB,AB&BB),siz(cB,AB-BB),siz(cB,BB-AB))*(a*a2)
                if m is not None: p=p*m[s.oj]
                if m2 is not None: p=p*m2[s.ok]
                np.add.at(row,1+s.ix,p)
        mx=np.abs(row).max()
        if mx>1e-12: s.rows.append(row/mx); s.tags.append(tag)
    def build(s,nvec):
        n,r,b,K=s.n,s.r,s.b,s.K; s.PR=s.side(r,"R"); s.PB=s.side(b,"B"); q=len(s.J)
        def eq(items,c):
            e=np.zeros(s.N+1); e[0]=c
            for i,x in items: e[1+i]+=x
            s.eq.append(e)
        eq([(i,1) for i in range(q)],-K)
        if s.mode!="F": eq([(s.nj[n],1)],-1)
        for j in s.J:
            for k in s.J:
                pass
            eq([(s.pi[t],1.) for t in s.op if t[0]==j]+[(s.nj[j],-(K-1))],0)
            if j<n: eq([(s.pi[t],1.) for t in s.op if t[0]==j and t[1]==n]+[(s.nj[j],-1)],0)
        if nvec is not None:
            for j,x in nvec.items(): eq([(s.nj[j],1)],-x)
            for j in s.J:
                for k in s.J:
                    if j<=k and j<n: eq([(s.pi[t],1.) for t in s.op if t[0]==j and t[1]==k],-(nvec.get(j,1)*(nvec.get(k,1)-(j==k))))
        one=np.ones(q); m=lambda j:np.array([float(i==j) for i in s.J])
        # f(S): cells indexed 0..3 = flip bits (S,S')
        def fS(bit,k,cells=4,extra=0):
            U=frozenset(i for i in range(cells) if not i>>bit&1); Fl=frozenset(i for i in range(cells) if i>>bit&1); return (-k,[(1.,U,Fl,None),(1.,Fl,U,None)])
        t0=time.time()
        for a in range(r+1):
            for c in range(b+1):
                for k in range(0,5): s.prod(fS(0,k),fS(0,k+1),[r-a,a],[b-c,c],"A%d:%d,%d"%(k,a,c)) if k else s.lin(fS(0,1),[r-a,a],[b-c,c],"F:%d,%d"%(a,c))
        # event {type j edge} with pattern p,q flipped, times f-1
        A=frozenset; 
        def cellform(k,f0,nc):   # f(S)-k where f0 maps cell->flip
            U=A(i for i in range(nc) if not f0[i]); V=A(i for i in range(nc) if f0[i]); return (-k,[(1.,U,V,None),(1.,V,U,None)])
        allc=A(range(4))
        for j in s.J:
            for p in range(j+1):
                for w in range(n-j+1):
                    for a in range(r-j+1):
                        for c in range(b-n+j+1):
                            s.prod((0.,[(1.,A((0,1)),A((0,1)),m(j))]),cellform(1,(0,1,0,1),4),[j-p,p,r-j-a,a],[n-j-w,w,b-n+j-c,c],"Q%d:%d,%d,%d,%d"%(j,p,w,a,c))
        # vertex forms: deg_j(u)-c ; u alone in cell 0
        def dg(side,cell,c,mask,nc): 
            al=A(range(nc)); X=al-{cell}; m1=mask if mask is not None else one
            return s.addconst((-c,[(1.,al,al,m1),(-1.,X if side=="R" else al,X if side=="B" else al,m1)]))
        s.dg=dg; V=[]
        for sd in "RB":
            V+= [(sd,s.d0,None)]
            V+= [(sd,0,m(j)) for j in s.J if (j<n and n-j>0) or sd=="R"]
        if True:
            if s.mode=="II": V.append(("R",1,m(1)))
            if s.mode=="I": V.append(("B",1,m(n-1)))
        s.V=V
        for i1,(sd,c,mk) in enumerate(V):
            F=dg(sd,0,c,mk,4)
            for a in range(r-(sd=="R")+1):
                for d in range(b-(sd=="B")+1):
                    for fl in (0,1):
                        cR=[1 if sd=="R" else 0,0,r-(sd=="R")-a,a]; cB=[1 if sd=="B" else 0,0,b-(sd=="B")-d,d]
                        s.prod(F,cellform(1,(fl,0,0,1),4),cR,cB,"Y%d,%d:%d,%d"%(i1,fl,a,d))
            for j in s.J:           # u inside / outside an edge of type j
                for ins in (0,1):
                    k1=j-(ins and sd=="R"); k2=n-j-(ins and sd=="B")
                    if k1<0 or k2<0: continue
                    cR=[int(sd=="R"),0,k1,0]; cB=[int(sd=="B"),0,k2,0]; cR[3]=r-sum(cR); cB[3]=b-sum(cB)
                    if min(cR+cB)<0: continue
                    E=A((0,2)) if ins else A((2,)); s.prod(F,(0.,[(1.,E,E,m(j))]),cR,cB,"X%d,%d,%d"%(i1,j,ins))
            for sd2,c2,mk2 in V:
                cR=[int(sd=="R"),int(sd2=="R")]; cB=[int(sd=="B"),int(sd2=="B")]; cR.append(r-sum(cR)); cB.append(b-sum(cB)); s.prod(F,dg(sd2,1,c2,mk2,3),cR,cB,"DD"); 
                if sd==sd2: s.prod(F,dg(sd,0,c2,mk2,2),[int(sd=="R"),r-(sd=="R")],[int(sd=="B"),b-(sd=="B")],"D2")
            for k in range(0,9):
                s.prod(dg(sd,0,k,mk,2),dg(sd,0,k+1,mk,2),[int(sd=="R"),r-(sd=="R")],[int(sd=="B"),b-(sd=="B")],"Di%d"%k)
        # codegree forms
        def cod(cR,cB,k,mk,nc,u,w):   # u=(side,cell), w=(side,cell)
            al=A(range(nc)); f=lambda S:(al-A(c for sd,c in S if sd=="R"),al-A(c for sd,c in S if sd=="B")); m1=mk if mk is not None else one
            return s.addconst((-k,[(1.,)+f([])+(m1,),(-1.,)+f([u])+(m1,),(-1.,)+f([w])+(m1,),(1.,)+f([u,w])+(m1,)]))
        for u,w in ((("R",0),("R",1)),(("R",0),("B",0)),(("B",0),("B",1))):
            cR=[int(("R",0) in (u,w)),int(("R",1) in (u,w))]; cB=[int(("B",0) in (u,w)),int(("B",1) in (u,w))]
            if r-sum(cR)<0 or b-sum(cB)<0: continue
            R0=cR+[r-sum(cR)]; B0=cB+[b-sum(cB)]
            s.lin(cod(R0,B0,1,None,3,u,w),R0,B0,"L1")
            for k in range(1,5): s.prod(cod(R0,B0,k,None,3,u,w),cod(R0,B0,k+1,None,3,u,w),R0,B0,"Li")
            for j in s.J:
                for k in range(0,3): s.prod(cod(R0,B0,k,m(j),3,u,w),cod(R0,B0,k+1,m(j),3,u,w),R0,B0,"Lij")
                s.prod(cod(R0,B0,1,None,3,u,w),cod(R0,B0,0,m(j),3,u,w),R0,B0,"Llj")
            for fl in itertools.product((0,1),repeat=2):
                for a in range(r-sum(cR)+1):
                    for d in range(b-sum(cB)+1):
                        fmap=lambda sd,c:0
                        # cells: 0,1 special, 2 unflipped, 3 flipped ; flips of the two special vertices given by fl
                        FR={0:fl[0] if u==("R",0) or w==("R",0) and u!=("R",0) else 0,1:fl[1],2:0,3:1}; FB={0:0,1:fl[1],2:0,3:1}
                        if u==("R",0) and w==("B",0): FB[0]=fl[1]
                        if u==("B",0): FB[0]=fl[0]
                        al=range(4); UR=A(i for i in al if not FR[i]); VR=A(i for i in al if FR[i]); UB=A(i for i in al if not FB[i]); VB=A(i for i in al if FB[i])
                        s.prod(cod(R0,B0,1,None,4,u,w),(-1.,[(1.,UR,VB,None),(1.,VR,UB,None)]),cR+[r-sum(cR)-a,a],cB+[b-sum(cB)-d,d],"LF")
        for j in s.J:
            if j<n:
                for k in range(0,K):          # integrality of n_j
                    e=np.zeros(s.N+1); e[0]=k*(k+1); e[1+s.nj[j]]=-2*k
                    for t in s.op:
                        if t[0]==t[1]==j: e[1+s.pi[t]]+=1
                    s.rows.append(e/np.abs(e).max()); s.tags.append("NI")
    def addconst(s,F): return F
    def lin(s,F,cR,cB,tag):
        c,T=F; row=np.zeros(s.N+1); row[0]=c
        for a,AR,AB,m in T: z=s.sing(sum(cR[i] for i in AR if i<len(cR)),sum(cB[i] for i in AB if i<len(cB))); row[1:1+len(s.J)]+=a*(z*m if m is not None else z)
        s.rows.append(row); s.tags.append(tag)
    def pairs(s,rng,cnt):
        """(f(S)-1)(f(S')-1) for random pairs of cuts"""
        A=frozenset; F0=(-1.,[(1.,A((0,1)),A((2,3)),None),(1.,A((2,3)),A((0,1)),None)]); F1=(-1.,[(1.,A((0,2)),A((1,3)),None),(1.,A((1,3)),A((0,2)),None)])
        for _ in range(cnt):
            cu=lambda m:np.diff(np.r_[0,np.sort(rng.integers(0,m+1,3)),m]).tolist()
            cR,cB=cu(s.r),cu(s.b); s.prod(F0,F1,cR,cB,"C")
    def solve(s,verb=False):
        """max t : rows.(1,x) >= t ; t<0 -> infeasible"""
        R=np.array(s.rows); sc=np.maximum(np.abs(R).max(1),1e-9); R=R/sc[:,None]; act=np.unique(np.r_[np.arange(0,len(R),max(1,len(R)//600))]); E=np.array(s.eq)
        X=np.full(s.N,float(s.K**2)); X[:len(s.J)]=s.K
        for it in range(60):
            A=np.vstack([np.c_[E[:,1:]*X/(np.abs(E[:,1:]*X).max(1)[:,None]),np.zeros(len(E))],np.c_[R[act,1:]*X,-np.ones(len(act))]]); lo=np.r_[-E[:,0]/np.abs(E[:,1:]*X).max(1),-R[act,0]]; hi=np.r_[lo[:len(E)],np.full(len(act),1e30)]
            C=csr_matrix(A); h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1); lp=highspy.HighsLp(); lp.num_col_=s.N+1; lp.num_row_=len(A); lp.col_cost_=np.r_[np.zeros(s.N),-1.]; lp.col_lower_=np.r_[np.zeros(s.N),-10.]; lp.col_upper_=np.r_[np.ones(s.N),.01]
            lp.row_lower_=lo; lp.row_upper_=hi; lp.a_matrix_.format_=highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=C.indptr,C.indices,C.data; h.passModel(lp); h.run()
            if h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: return -99.,None
            x=np.array(h.getSolution().col_value); t=x[-1]; s.x=x[:-1]*X; val=R[:,0]+R[:,1:]@s.x; bad=np.where(val<t-1e-8)[0]
            if verb: print(it,len(act),len(bad),t)
            if t<-1e-6 or not len(bad): return t,s.x
            act=np.union1d(act,bad[np.argsort(val[bad])[:300]])
        return t,s.x
if __name__=="__main__":
    n,v,K=map(int,sys.argv[1:4]); mode=sys.argv[4]; rs=[int(x) for x in sys.argv[5:]] or range(n,v)
    for r in rs:
        t0=time.time(); M=W2(n,v,K,r,mode); M.pairs(np.random.default_rng(1),2000); t1=time.time(); t,x=M.solve()
        print(v,K,mode,r,"unknowns",M.N,"rows",len(M.rows),"margin %.3e"%t,"EXCLUDED" if t<-1e-6 else "open", {j:round(float(x[i]),2) for j,i in M.nj.items()} if x is not None else "","%.0f+%.0fs"%(t1-t0,time.time()-t1),flush=True)
