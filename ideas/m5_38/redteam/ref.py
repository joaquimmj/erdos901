"""Independent re-implementation of the SPEC (no import of the checker). Exact for base/EQ rows, float64 for order rows."""
import re, itertools as it
from fractions import Fraction as Fr
from math import comb
import numpy as np
P24=list(it.permutations(range(4)))
PM=[[sum(1<<p[i] for i in range(4) if s>>i&1) for s in range(16)] for p in P24]
def canon(m): return min(tuple(m[s] for s in p) for p in PM)
def enum4(v):
    """DFS on the sizes of regions 15,14,...,1 directly (m0 = rest)."""
    order=sorted(range(1,16),key=lambda s:-bin(s).count('1')); out=[]
    m=[0]*16
    def rec(q,cap,tot):
        if q==len(order):
            if cap==(0,0,0,0) and tot<=v: m[0]=v-tot; out.append(tuple(m))
            return
        s=order[q]; ix=[i for i in range(4) if s>>i&1]
        if len(ix)==1:                       # forced
            i=ix[0]; x=cap[i]; m[s]=x; c=list(cap); c[i]=0; rec(q+1,tuple(c),tot+x); m[s]=0; return
        for x in range(min(cap[i] for i in ix)+1):
            m[s]=x; rec(q+1,tuple(c-(x if i in ix else 0) for i,c in enumerate(cap)),tot+x)
        m[s]=0
    rec(0,(5,)*4,0); return out
def fall(n,a):
    r=1
    for i in range(a): r*=n-i
    return r
class Ref:
    def __init__(s,v,K):
        s.v,s.K=v,K; s.types=enum4(v); s.can={m:canon(m) for m in s.types}
        # r-tuples as 4-types whose edges r..4 coincide (bits r-1..3 equal)
        s.rep={r:[m for m in s.types if all(m[t]==0 for t in range(16) if len({t>>i&1 for i in range(r-1,4)})>1)] for r in (1,2,3,4)}
        s.idx={}; s.one=canon((v-5,)+(0,)*14+(5,)); s.prof={}
    def sub(s,m,nf): 
        o=[0]*(1<<nf)
        for t in range(16): o[t&((1<<nf)-1)]+=m[t]
        return tuple(o)
    def ext(s,r,nf,d):
        """4-types representing (nf+d)-tuples whose first nf edges have type r"""
        if nf+d==0: return []
        if (nf,d) not in s.idx:
            D={}
            for m in s.rep[nf+d]: D.setdefault(s.sub(m,nf),[]).append(m)
            s.idx[nf,d]=D
        return s.idx[nf,d].get(tuple(r),[])
    def profiles(s,r,nf,d):
        if (r,nf,d) not in s.prof:
            G={}
            for m in s.ext(r,nf,d):
                for col in it.product((0,1),repeat=d):
                    need=[[0,0] for _ in r]; ok=True
                    for t in range(16):
                        if m[t]:
                            cs={col[i] for i in range(d) if t>>(nf+i)&1}
                            if len(cs)==2: ok=False; break
                            if cs: need[t&((1<<nf)-1)][cs.pop()]+=m[t]
                    if ok:
                        g=G.setdefault(tuple(map(tuple,need)),{}); c=s.can[m]; g[c]=g.get(c,0)+1
            s.prof[r,nf,d]=G
        return s.prof[r,nf,d]
    def base(s,tag):
        fam,rest=tag.split(':'); k=re.search(r'-?\d+$',fam); k=int(k[0]) if k else None; fam=fam.rstrip('-0123456789')
        if fam=='F': 
            S,k,l=map(int,rest.split(',')); r=(s.v,); c=(S,); nf=0; g=lambda n:(n-k)*(n-k-1)*(n-l)*(n-l-1)
        else:
            a,b=rest.split('|'); r=tuple(map(int,a.split(','))); c=tuple(map(int,b.split(',')))
            nf=len(r).bit_length()-1; assert sum(r)==s.v
            dm=-((1-s.v)//4)
            g={'P':lambda n:n-1,'C':lambda n:n-1,'D':lambda n:n-dm,'I':lambda n:(n-k)*(n-k-1),'DD':lambda n:(n-k)*(n-k-1),'CC':lambda n:(n-k)*(n-k-1),'T':lambda n:(n-1)*(n-k)*(n-k-1)}[fam]
        assert nf=={'P':3,'D':3,'C':3,'I':2,'DD':2,'CC':2,'T':1,'F':0}[fam]
        deg=4-nf
        # monomial coefficients from finite differences: g(n)=sum_j D^j g(0) C(n,j)  -> solve by interpolation
        co=interp([g(n) for n in range(deg+1)])
        row={}
        def add(c_,q): row[c_]=row.get(c_,Fr(0))+q
        for d,p in enumerate(co):
            if not p: continue
            if nf+d==0: add(s.one,Fr(p,s.K)); continue
            if fam in 'PITF':
                for need,cnt in s.profiles(r,nf,d).items():
                    q=Fr(p)
                    for n,y,(A,B) in zip(r,c,need): q*=Fr(fall(y,A)*fall(n-y,B),fall(n,A+B))
                    if q:
                        for o,x in cnt.items(): add(o,q*x)
            else:
                mask=((1<<d)-1)<<nf
                for m in s.ext(r,nf,d):
                    # vertices of fixed-region a that lie in all d extra edges
                    z=lambda a: sum(m[t] for t in range(16) if t&((1<<nf)-1)==a and t&mask==mask)
                    if fam[0]=='D': q=Fr(z(c[0]),r[c[0]])
                    else:
                        a,b=c; q=Fr(z(a),r[a])*(Fr(z(b),r[b]) if a!=b else Fr(z(a)-1,r[a]-1))
                    if q: add(s.can[m],p*q)
        return row
    def eq(s,sig):
        r=(s.v-sum(sig),)+tuple(sig); row={}
        for m in s.ext(r,3,1): row[s.can[m]]=row.get(s.can[m],0)+1
        m,=[m for m in s.rep[3] if s.sub(m,3)==r]; row[s.can[m]]=row.get(s.can[m],0)-s.K
        return row
    def ndist(s,m): 
        seen=[]
        for i in range(4):
            if not any(all(m[t]==0 for t in range(16) if (t>>i&1)!=(t>>j&1)) for j in seen): seen.append(i)
        return len(seen)
    # ---- order rows, float64. bits: e0=edge4, f=edge3, e1=edge2, e2=edge1 ; r-tuples use the types with first edges repeated -> we recompute from intersections
    def order(s,o):
        k,G=o['k'],o['G']; F=lambda x:np.array([float(Fr(y)) for y in x]); useV=np.array([int(x) for x in o['useV']],bool); K=s.K
        T=lambda L,t:tan(L,t)
        a=np.arange(G); t1=(a+1)/G; row={}
        def add(m,q): c=s.can[m]; row[c]=row.get(c,0.)+q
        LX,LY=F(o['LX']),F(o['LY']); AX,BX=tan(LX,t1); AY,BY=tan(LY,1-a/G); u=useV/G
        V0=(u*AX*AY).sum(); VX=[(u*AY*BX[4-i]).sum() for i in range(5)]; VY=[(u*AX*BY[4-j]).sum() for j in range(5)]
        VXY=[[(u*BX[4-i]*BY[4-j]).sum() for j in range(5)] for i in range(5)]
        FF={}
        nodes,wts=np.polynomial.legendre.leggauss(6)
        for j in range(5 if k else 1):
            if j>5-k: continue
            A1,B1=tan(F(o['L1'][j]),t1); nv=~useV
            if j==4:
                FF[4]=((nv*A1/G).sum(),[(nv*B1[4-i]/G).sum() for i in range(5)],[0]*5,None); continue
            A2,B2=tan(F(o['L2'][j]),t1)
            W=np.zeros((G,G)); 
            for x,wt in zip(nodes,wts):
                tt=(a+.5+x/2)/G; dens=(1-tt)**(3-j)*wt/(2*G); W+=np.triu(np.tile(dens/G,(G,1)),1)+np.diag(dens*(tt-a/G))
            kd=np.full((G,G),-1)
            for q in range(G):
                if nv[q]: kd[q,q:]=[int(ch) for ch in o['kind'][j][q]]; assert len(o['kind'][j][q])==G-q
            W0,W1,W2=(W*(kd==0)).sum(),(W*(kd==1)).sum(1),W*(kd==2)
            b=lambda i2,z:np.maximum(B2[4-i2-z],B2[4-i2])
            Q=W1+W2@A2
            FF[j]=(W0+(Q*A1).sum(),[(Q*B1[4-i]).sum() for i in range(5)],[(A1*(W2@b(i2,0))).sum() for i2 in range(5)],
                {(i,i2,z):(B1[4-i]*(W2@b(i2,0))).sum()+(t1**(4-i)*(W2@(b(i2,z)-b(i2,0)))).sum() for i in range(5) for i2 in range(5) for z in range(5-i2)})
        pr=lambda i,j: sum(set(Q)>=set(range(i)) and not set(Q)&set(range(i,i+j)) for Q in it.combinations(range(5),k))/comb(5,k) if i+j<=5 else 0.
        I=lambda m,*e: sum(m[t] for t in range(16) if all(t>>x&1 for x in e))
        if k==0:
            one=[m for m in s.types if s.can[m]==s.one][0]; W0,Wn,WC,Wq=FF[0]
            add(one,(s.v*V0-1)/K+20*W0+5*VX[0]+5*VY[0])
            for m in s.rep[2]:
                x=I(m,0,1); add(m,x*VXY[0][0]); 
                if x==1: add(m,4*Wn[0]+4*WC[0])
            for m in s.rep[3]:                     # f=0,e1=1,e2=2
                if I(m,0,1)==1==I(m,0,2) and I(m,0,1,2)==0: add(m,Wq[0,0,I(m,1,2)])
            return row
        for m in s.rep[1]: add(m,(s.v-5)*V0-1)
        for m in s.rep[2]:                         # e0=0, other=1
            j=I(m,0,1)
            if j==5: continue
            add(m,(5-j)*pr(j,0)*VX[j]+(5-j)*pr(0,j)*VY[j])
            if pr(0,j): add(m,pr(0,j)*FF[j][0]*(1 if j==4 else (5-j)*(4-j)))
        for m in s.rep[3]:                         # e0=0, f=1, e=2
            i,j,c=I(m,0,2),I(m,0,1),I(m,0,1,2); x=I(m,1,2)-c
            if c or not x or not pr(i,j): continue
            add(m,pr(i,j)*x*VXY[i][j])
            if x==1: add(m,pr(i,j)*(FF[j][1][i]*(1 if j==4 else 4-j)+(FF[j][2][i]*(4-j))))
        for m in s.rep[4]:                         # e0=0,f=1,e1=2,e2=3
            if I(m,1,2)!=1 or I(m,1,3)!=1 or I(m,1,2,3) or I(m,0,1,2) or I(m,0,1,3): continue
            i,i2,j=I(m,0,2),I(m,0,3),I(m,0,1); un=i+i2-I(m,0,2,3); z=I(m,2,3)-I(m,0,2,3)
            if pr(un,j): add(m,pr(un,j)*FF[j][3][i,i2,z])
        return row
def tan(L,t):
    kap=np.exp(-L); A=1-kap*(1+L); B=[]
    for e in range(5):
        p=t**e
        with np.errstate(divide='ignore'): lam=-np.log1p(-p)
        B.append(np.where(p>=1,1-A,kap*np.where(p>=1,0,lam)))
    return A,B
def interp(vals):
    """monomial coefficients of the integer polynomial with g(n)=vals[n]"""
    n=len(vals); M=[[Fr(x)**d for d in range(n)]+[Fr(y)] for x,y in enumerate(vals)]
    for i in range(n):
        p=next(r for r in range(i,n) if M[r][i]); M[i],M[p]=M[p],M[i]; M[i]=[x/M[i][i] for x in M[i]]
        for r in range(n):
            if r!=i: M[r]=[x-M[r][i]*y for x,y in zip(M[r],M[i])]
    return [M[i][n] for i in range(n)]
