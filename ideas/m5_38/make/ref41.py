"""ref41.py: slow exact reference of the formulas of SPEC41.md (Fractions, standard library only, written from the formulas).
A type of r ordered edges = tuple of 2^r region sizes, bit i = edge i.  Every function gives the coefficient phi_r(m) of one ordered r-type."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, factorial
def ff(a,k):
    p=1
    for j in range(k): p*=a-j
    return p
bits=lambda n: [j for j in range(5) if n>>j&1]
def nedges(m): return len(m).bit_length()-1
def lift(m):
    """repeat the last edge until 4 edges"""
    while len(m)<16: h=len(m)//2; m=m[:h]+(0,)*(2*h)+m[h:]
    return m
P4=[[sum(1<<p[i] for i in range(4) if s>>i&1) for s in range(16)] for p in permutations(range(4))]
canon=lambda m: min(tuple(m[s] for s in p) for p in P4)
def merge(m,keep):
    """type of the edges listed in keep (in this order)"""
    o=[0]*(1<<len(keep))
    for s,x in enumerate(m): o[sum(1<<j for j,e in enumerate(keep) if s>>e&1)]+=x
    return tuple(o)
def distinct(m): return sum(not any(all(m[s]==0 for s in range(16) if (s>>i^s>>j)&1) for j in range(i)) for i in range(4))
def Tb(m,K): return ff(K,distinct(m))
def extend(m):
    n=len(m); out=[]
    def rec(s,left,h):
        if s==n-1:
            if left<=m[s]: h=h+(left,); out.append(tuple(a-b for a,b in zip(m,h))+h)
            return
        for x in range(min(left,m[s])+1): rec(s+1,left-x,h+(x,))
    rec(0,5,()); return out
# ---------------------------------------------------------------- linear rows: phi(row, m) for types m of any number of edges
def row_P(m,a,c):
    r=nedges(m)
    if r==3: return Q(-(m==a))
    if r!=4 or merge(m,(0,1,2))!=a: return Q(0)
    x=y=Q(1)
    for q in range(8): h=m[8+q]; d=comb(a[q],c[q]); x*=Q(comb(a[q]-h,c[q]-h) if c[q]>=h else 0,d); y*=Q(comb(a[q]-h,c[q]),d)
    return x+y
def row_D(m,a,r0,dmin):
    r=nedges(m)
    if r==3: return Q(-dmin*(m==a))
    return Q(m[8+r0],a[r0]) if r==4 and merge(m,(0,1,2))==a else Q(0)
def row_C(m,a,r0,r1):
    r=nedges(m)
    if r==3: return Q(-(m==a))
    if r!=4 or merge(m,(0,1,2))!=a: return Q(0)
    return Q(m[8+r0]*(m[8+r1]-(r0==r1)),a[r0]*(a[r1]-(r0==r1)))
def row_dist(m,t):
    if m==t: return Q(-1)
    if nedges(m)==3 and m==merge(t,(0,1,2)):
        w=1
        for q in range(8): w*=comb(t[q]+t[8+q],t[8+q])
        return Q(w)
    return Q(0)
def row_path(m,v,i,b,word):
    r=nedges(m); D=(v-10+i,5-i,5-i,i)
    if r==2: return Q(-(m[3]==i))
    if r not in(3,4) or merge(m,(0,1))[3]!=i: return Q(0)
    z=[b[q]+word.count(q) for q in range(4)]; g=m[4:8]
    if r==3:
        x=y=Q(1)
        for q in range(4): x*=Q(ff(b[q],g[q]),ff(D[q],g[q])); y*=Q(ff(D[q]-z[q],g[q]),ff(D[q],g[q]))
        return x+y
    if sum(m[12:])!=1: return Q(0)
    c=[q for q in range(4) if m[12+q]][0]; y=list(b); s=Q(0)
    for q in word:
        if q==c:
            t=Q(1,D[c])
            for u in range(4): d=D[u]-(u==c); A,B=m[4+u],m[8+u]; t*=Q(ff(y[u],A)*ff(d-y[u],B),ff(d,A+B))
            s+=t
        y[q]+=1
    return s
def cov_mono(m,h,s,cl):
    """phi_r(m) of E[X_c1 ... X_cr], r = number of edges of m; class c = mask of free vertices + 2^h if blue"""
    r=nedges(m); v=sum(m)
    if len(cl)!=r: return Q(0)
    m=list(m); w=1
    for t in range(h):
        k=sum(1<<j for j in range(r) if cl[j]>>t&1); w*=m[k]
        if not w: return Q(0)
        m[k]-=1
    blue=sum(1<<j for j in range(r) if cl[j]>>h); red=0
    for k in range(1,1<<r):
        if m[k]:
            if k&blue==0: red+=m[k]
            elif k&~blue: return Q(0)
    return Q(w*comb(m[0],s-red),ff(v,h)*comb(v-h,s)) if s>=red else Q(0)
def cov_group(h,sym):
    H=1<<h; G=[]
    for p in permutations(range(h)): q=[sum(1<<p[t] for t in range(h) if u>>t&1) for u in range(H)]; G.append(q+[H+x for x in q]); G+=[[H+x for x in q]+q] if sym else []
    return G
def cov_poly(p,h,sym,X):
    """value at X of sum coef * (average over the group of the monomial)"""
    G=cov_group(h,sym); t=Q(0)
    for cl,c in p:
        for g in G:
            x=1
            for k in cl: x*=X[g[k]]
            t+=Q(c)*x/len(G)
    return t
# ---------------------------------------------------------------- blocks: dict {(key,key'): phi_r(m)}
def blk_A(m,d,R):
    if nedges(m)!=4 or merge(m,(0,1))!=tuple(d): return {}
    x,y,c=[tuple(m[4+q]+m[12+q] for q in range(4)),tuple(m[8+q]+m[12+q] for q in range(4)),m[12:]]; w=Q(1)
    for q in R: w*=c[q]-Q(x[q]*y[q],d[q])
    return {(x,y):w}
def blk_B0(m): return {(merge(m,(0,1))[3],merge(m,(2,3))[3]):Q(1)} if nedges(m)==4 else {}
def blk_B1(m):
    if nedges(m)!=4: return {}
    o={}; v=sum(m); i,j=merge(m,(0,1))[3],merge(m,(2,3))[3]
    for p,q in product((0,1),repeat=2):                              # part 0: e1&e2, part 1: e1 only
        I=[s for s in range(16) if s&3==(3 if p==0 else 1)]; J=[s for s in range(16) if s>>2==(3 if q==0 else 1)]
        o[(i,p),(j,q)]=sum(m[s] for s in I if s in J)-Q(sum(m[s] for s in I)*sum(m[s] for s in J),v)
    return o
def blk_loc(m,v,s,e,R,mode,cst):
    r=nedges(m); n=len(m); o={}
    if r not in(3,4): return o
    size=(v-5-s+e,5-e,s-e,e); tot=comb(5,e)*comb(v-5,s-e)
    for need in ((None,) if r==3 else ((1,0) if mode==0 else (1,))):  # r=4: H inside S (1) / H disjoint from S (0) ; guest: S inside H
        def rng(j):
            if r==3: return range(m[j]+1)
            H=j>>3&1
            if mode==1: return range(m[j]+1) if H else (0,)
            return (m[j],) if H and need else (0,) if H else range(m[j]+1)
        def rec(j,k,w,left,le):
            if left<0 or le<0: return
            if j==n:
                if left or le: return
                x=[0]*4; y=[0]*4; c=[0]*4
                for u in range(n):
                    for ins,z in ((1,k[u]),(0,m[u]-k[u])):
                        q=(u&1)+2*ins; x[q]+=z*(u>>1&1); y[q]+=z*(u>>2&1); c[q]+=z*(u>>1&u>>2&1)
                t=Q(w,tot)*(1 if r==4 else -cst)
                for q in R: t*=c[q]-Q(x[q]*y[q],size[q])
                K=(tuple(x),tuple(y)); o[K]=o.get(K,0)+t; return
            for a in rng(j): rec(j+1,k+(a,),w*comb(m[j],a),left-a,le-a*(j&1))
        rec(0,(),1,s,e)
    return o
def Kn(n,d,x,y,t): return Q(sum((-1)**(n-a)*comb(n,a)*ff(t,a)*ff(d-x-y+t,a)*ff(x-t,n-a)*ff(y-t,n-a) for a in range(n+1)),ff(d,2*n))
def blk_G1(m,d,n):
    if nedges(m)!=4 or merge(m,(0,1))!=tuple(d): return {}
    x,y,c=[tuple(m[4+q]+m[12+q] for q in range(4)),tuple(m[8+q]+m[12+q] for q in range(4)),m[12:]]; w=Q(1)
    for q in range(4): w*=Kn(n[q],d[q],x[q],y[q],c[q])
    return {(x,y):w}
def blk_panel(m,v,h,s):
    r=nedges(m); o={}; tot=comb(v-h,s)
    if r<2: return o
    ev=[]                                                            # (forbidden edge mask at each free position, pivot position, edges whose rest is red, blue, weight)
    if r==4 and sum(m[12:])==1: ev=[([8 if k<j else 4 for k in range(h)],j,4,8,1) for j in range(h)]
    if r==3: ev=[([4]*h,None,4,0,1),([4]*h,None,0,4,1)]
    if r==2: ev=[([0]*h,None,0,0,-1)]
    for forb,J,red,blue,wt in ev:
        def word(k,m,E,F,w):
            if k<h:
                for u in range(len(m)):
                    if m[u] and ((u&12==12) if k==J else not u&forb[k]): word(k+1,m[:u]+(m[u]-1,)+m[u+1:],E|(u&1)<<k,F|(u>>1&1)<<k,w*Q(m[u],v-k))
                return
            for a in product(*[(m[u],) if u&red else (0,) if u&blue else range(m[u]+1) for u in range(len(m))]):
                if sum(a)!=s: continue
                x=Q(1)
                for u in range(len(m)): x*=comb(m[u],a[u])
                K=((sum(a[u] for u in range(len(m)) if u&1),E),(sum(a[u] for u in range(len(m)) if u&2),F)); o[K]=o.get(K,0)+w*x*wt/tot
        word(0,m,0,0,Q(1))
    return o
# ---------------------------------------------------------------- order row (k >= 1, edge count only)
from decimal import Decimal,getcontext; getcontext().prec=50
def ord_tables(o):
    """c0[j], c1[j][i], c2[j][(i,i2,z)] of section 6.9 (50-digit decimals; a checker rounds up)"""
    G=o["G"]; D=Decimal; u=[D(a+1)/G for a in range(G)]
    def tangent(L,t): k=(-D(L)).exp(); return 1-k*(1+D(L)),k,t
    def B(T,e): A,k,t=T; return 1-A if e==0 or t==1 else -k*(1-t**e).ln()          # e = exponent of t
    c0=[D(0)]*5; c1=[[D(0)]*5 for _ in range(5)]; c2=[{} for _ in range(5)]
    for a in range(G): T=tangent(o["L1"][4][a],u[a]); c0[4]+=T[0]/G; c1[4]=[x+B(T,4-i)/G for i,x in enumerate(c1[4])]
    for j in range(4):
        e=4-j; T1=[tangent(x,t) for x,t in zip(o["L1"][j],u)]; T2=[tangent(x,t) for x,t in zip(o["L2"][j],u)]
        b2=[{(i,z):max(B(T,4-i-z),B(T,4-i)) for i in range(5) for z in range(5-i)} for T in T2]; b1=[[B(T,4-i) for i in range(5)] for T in T1]
        for a in range(G):
            for b in range(a,G):
                s,r=D(G-b)/G,D(G-b-1)/G; W=(s**e-r**e)/e/G if a<b else s*(s**e-r**e)/e-(s**(e+1)-r**(e+1))/(e+1); kd=o["kind"][j][a][b-a]
                if kd=="0": c0[j]+=W; continue
                A1=T1[a][0]
                if kd=="1":
                    c0[j]+=W*A1
                    for i in range(5): c1[j][i]+=W*b1[a][i]
                    continue
                A2=T2[b][0]; c0[j]+=W*A1*A2
                for i in range(5): c1[j][i]+=W*(b1[a][i]*A2+A1*b2[b][i,0])
                for i in range(5):
                    q=u[a]**(4-i)
                    for (i2,z),x in b2[b].items(): c2[j][i,i2,z]=c2[j].get((i,i2,z),D(0))+W*(b1[a][i]*b2[b][i2,0]+q*(x-b2[b][i2,0]))
    return c0,c1,c2
def row_ord(m,k,tab):
    c0,c1,c2=tab; r=nedges(m); N=type(c0[0]); D=lambda q: N(q.numerator)/N(q.denominator)
    pr=lambda i,j: Q(comb(5-i-j,k-i),comb(5,k)) if i<=k and i+j<=5 else Q(0)
    if r==1: return N(-1)
    j=m[3]+sum(m[7::4]) if r>1 else 0
    if j==5: return N(0)
    if r==2: return D(pr(0,j)*((5-j)*(4-j) if j<4 else 1))*c0[j]
    if r==3: i=m[5]; return D(pr(i,j)*(4-j if j<4 else 1))*c1[j][i] if m[7]==0 and m[6]==1 else N(0)
    if j==4 or not(m[6]==m[10]==1 and m[7]==m[11]==m[14]==m[15]==0): return N(0)
    i,i2,z=m[5]+m[13],m[9]+m[13],m[12]; return D(pr(m[5]+m[9]+m[13],j))*c2[j][i,i2,z]
