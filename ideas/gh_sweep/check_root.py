#!/usr/bin/env python3
"""Exact checker (integers and fractions, standard library only) for the rooted or unrooted triple certificates.

A certificate excludes every H such that
  H is an n-uniform hypergraph with exactly K distinct edges on v labelled vertices, H is not 2-colourable,
  every pair of vertices lies in an edge, and, if a root degree d is given, some vertex x has degree d; moreover
  "min": every vertex has degree >= dmin ; "max": every vertex has degree <= dmax (only if dmax is given).
Unknowns: T[t] = number of ordered triples (e1,e2,e3) of edges (repetitions allowed) of exact type
  t = (m, |123|, |12 only|, |13 only|, |23 only|), m = 4[x in e1]+2[x in e2]+[x in e3], sizes counted on the W vertices other than x
  (W = v and m = 0 without a root).  T is invariant under the permutations of the three edges.
A row is a product of three linear forms of H, averaged over all permutations of the W vertices; the forms are attached to sets
A1, A2, A3 given by the sizes c[0..7] of the eight cells (a vertex of cell k lies in A1, A2, A3 according to the bits 4, 2, 1 of k), and
root bits rb (is x in A_i).  Forms, all >= 0 for the H above:
  f1 : (number of edges inside A or inside its complement) - 1        x : [A is an edge]
  y<j> : deg(A) - j, |A| = 1, j <= dmin      p1 : codeg(A) - 1, |A| = 2     r1 : codeg(x, A) - 1, |A| = 1     h : dmax - deg(A), |A| = 1
and the products (f<k>)(f<k+1>), (y<k>)(y<k+1>), (p<k>)(p<k+1>), (r<k>)(r<k+1>) of consecutive shifts on the SAME set (integers).
Equalities: numbers of edges, pairs and triples with given memberships; U: T[t] <= N(pair) * number of possible third edges.
A nonnegative combination of rows plus any combination of the equalities whose maximum over 0 <= T <= T_max is < 0 is a contradiction.

Each average is computed by a generating function over the cells: every vertex picks the subset of {e1,e2,e3} containing it.
Usage: check_root.py cert.json ..."""
import sys, json
from fractions import Fraction as Fr
from math import comb, factorial
from itertools import product, permutations
PERM=list(permutations(range(3)))
def can(t):
    """smallest representative of an ordered type under the six permutations of the edges"""
    m=(t[0]>>2&1,t[0]>>1&1,t[0]&1); q={(0,1):t[2],(0,2):t[3],(1,2):t[4]}; p=lambda a,b:q[min(a,b),max(a,b)]
    return min((4*m[a]+2*m[b]+m[c],t[1],p(a,b),p(a,c),p(b,c)) for a,b,c in PERM)
class Case:
    def __init__(s,n,v,K,d=None,dmin=0,dmax=None,pairs=True):
        s.n,s.v,s.K,s.d,s.dmin,s.dmax,s.pairs=n,v,K,d,dmin,dmax,pairs
        s.W=v if d is None else v-1; s.M=(0,) if d is None else (0,1); s.cn=[K,0] if d is None else [K-d,d]; s.types=[]
        for m in product(s.M,repeat=3):
            for a in range(n+1):
                for t in product(range(n+1-a),repeat=3):
                    u=(4*m[0]+2*m[1]+m[2],a)+t
                    if s.regions(u): s.types.append(u)
        s.tot={}
    def regions(s,t):
        m,a,b,c,e=t; n1,n2,n3=s.n-(m>>2&1),s.n-(m>>1&1),s.n-(m&1); r=[a,b,c,e,n1-a-b-c,n2-a-b-e,n3-a-c-e]; r.append(s.W-sum(r)); return r if min(r)>=0 else None
    def placements(s,t):
        if t not in s.tot:
            x=factorial(s.W)
            for q in s.regions(t): x//=factorial(q)
            s.tot[t]=x
        return s.tot[t]
    def rng(s,m1,m2): return range(max(0,2*s.n-m1-m2-s.W),s.n-max(m1,m2)+1)
    def N(s,m1,m2,i): return can((4*m1+3*m2,i,0,0,s.n-m2-i))     # (e1,e2,e2): ordered pairs with |e1&e2|=i outside x
    def tmax(s,t): return s.cn[t[0]>>2&1]*s.cn[t[0]>>1&1]*s.cn[t[0]&1]
    # --- averages ---------------------------------------------------------------------------------------------------------
    def count(s,c,cond):
        """cond: list of (bit of the cell label, kind) for 1..3 edges; kind in: e inside A; out: e inside the complement;
        has: e contains A; eq: e = A.  Returns {(a123,a12,a13,a23,s1,s2,s3): number of ordered triples of vertex sets}."""
        n,q=s.n,len(cond); lim=0; start=0
        for i in range(3): start|=(7-n)<<(4*i); lim|=8<<(4*i)     # sizes with an offset, so that size > n sets the bit 8
        unit=[]
        for j in range(8):                                        # j = set of edges containing the vertex (bit i = edge i)
            u=sum(1<<(4*i) for i in range(3) if j>>i&1)
            if j==7: u+=1<<12
            if j==3: u+=1<<16
            if j==5: u+=1<<20
            if j==6: u+=1<<24
            unit.append(u)
        st={start:1}
        for k in range(8):
            if not c[k]: continue
            pat=[]
            for j in range(1<<q):
                ok=True
                for i,(b,kind) in enumerate(cond):
                    inA=k>>b&1; inE=j>>i&1
                    if kind=="in": ok&=inA or not inE
                    elif kind=="out": ok&=not(inA and inE)
                    elif kind=="has": ok&=inE or not inA
                    else: ok&=inA==inE
                if ok: pat.append(j)
            if not pat: return {}
            loc={(0,c[k]):1}                                      # (key increment, vertices of the cell not yet placed)
            for j in pat[:-1]:
                new={}
                for (key,left),w in loc.items():
                    for x in range(min(left,n if j else left)+1):
                        z=(key+x*unit[j],left-x); new[z]=new.get(z,0)+w*comb(left,x)
                loc=new
            j=pat[-1]; last={}
            for (key,left),w in loc.items():
                if j and left>n: continue
                z=key+left*unit[j]
                if any((key>>(4*i)&15)+(left if j>>i&1 else 0)>n for i in range(3)): continue
                last[z]=last.get(z,0)+w
            new={}
            for a,w in st.items():
                for b,u in last.items():
                    z=a+b
                    if not z&lim: new[z]=new.get(z,0)+w*u
            st=new
        out={}
        for z,w in st.items(): out[(z>>12&15,z>>16&15,z>>20&15,z>>24&15)+tuple((z>>(4*i)&15)-(7-n) for i in range(3))]=w
        return out
    def pieces(s,form,root):
        """form -> (constant, [(sign, kind, allowed memberships of x)])"""
        k,j=form[0],int(form[1:] or 0); al=set(s.M)
        if k=="f": return -j,[(1,"in",al if root else al&{0}),(1,"out",al if not root else al&{0})]
        if k=="x": return 0,[(1,"eq",al&{int(root)})]
        if k in"yp": return -(j if k=="y" else j or 1),[(1,"has",al)]
        if k=="r": return -(j or 1),[(1,"has",{1})]
        if k=="h": return s.dmax,[(-1,"has",al)]
        raise ValueError(form)
    def row(s,forms,rb,c):
        """exact average of the product: ({canonical type: coefficient}, constant)"""
        n,W,cn=s.n,s.W,s.cn; assert len(c)==8 and sum(c)==W and min(c)>=0
        P=[s.pieces(f,rb>>(2-i)&1) for i,f in enumerate(forms)]; r={}; const=Fr(P[0][0]*P[1][0]*P[2][0])
        for g in product(*[p[1] for p in P]):                      # three edges
            sg=g[0][0]*g[1][0]*g[2][0]
            for t,w in s.count(c,[(2-i,g[i][1]) for i in range(3)]).items():
                m=[n-x for x in t[4:]]
                if all(m[i] in g[i][2] for i in range(3)):
                    u=(4*m[0]+2*m[1]+m[2],)+t[:4]; z=can(u); r[z]=r.get(z,0)+Fr(sg*w,s.placements(u))
        for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):                    # two edges, constant of the third form
            if not P[k][0]: continue
            for g in product(P[i][1],P[j][1]):
                for t,w in s.count(c,[(2-i,g[0][1]),(2-j,g[1][1])]).items():
                    m1,m2=n-t[4],n-t[5]; a=t[1]                     # |12| is stored as '12 only' since e3 is empty
                    if m1 in g[0][2] and m2 in g[1][2]:
                        z=s.N(m1,m2,a); r[z]=r.get(z,0)+Fr(P[k][0]*g[0][0]*g[1][0]*w,comb(W,n-m1)*comb(n-m1,a)*comb(W-n+m1,n-m2-a))
        for i in range(3):                                         # one edge
            j,k=[x for x in range(3) if x!=i]; q=P[j][0]*P[k][0]
            if q:
                for g in P[i][1]:
                    for t,w in s.count(c,[(2-i,g[1])]).items():
                        if n-t[4] in g[2]: const+=Fr(q*g[0]*w*cn[n-t[4]],comb(W,t[4]))
        return r,const
    def valid(s,forms,rb,c):
        """is the product >= 0 for every H of the case ?"""
        size=[sum(c[k] for k in range(8) if k>>b&1) for b in (2,1,0)]
        for i,f in enumerate(forms):
            if f[0] in"yhr" and (size[i]!=1 or rb>>(2-i)&1): return False
            if f[0]=="p" and (size[i]!=2 or rb>>(2-i)&1): return False
            if f[0]=="r" and s.d is None: return False
            if f[0]=="h" and s.dmax is None: return False
            if f[0]=="x" and size[i]+(rb>>(2-i)&1)!=s.n: return False
            if f[0] not in"yhrpxf": return False
        single=lambda f: f[0] in"xh" or f=="f1" or (f[0]=="y" and int(f[1:])<=s.dmin) or (f in("p","p1","r","r1") and s.pairs)
        bad=[i for i,f in enumerate(forms) if not single(f)]
        if not bad: return True
        for i,j in ((0,1),(0,2),(1,2)):                            # consecutive shifts on the same set
            a,b=forms[i],forms[j]; k=3-i-j; bi,bj=2-i,2-j
            if a[0]==b[0] and a[0] in"fypr" and int(a[1:] or 1)+1==int(b[1:] or 1) and all((q>>bi&1)==(q>>bj&1) for q in range(8) if c[q]) and (rb>>bi&1)==(rb>>bj&1) and single(forms[k]): return True
        return False
    def equality(s,tag):
        """({canonical type: coefficient}, constant) of an identity sum = 0"""
        name,*a=tag.split(","); a=list(map(int,a)); r={}; cn=s.cn; n=s.n
        def ad(t,x): t=can(t); r[t]=r.get(t,0)+Fr(x)
        if name=="S": m,=a; ad(s.N(m,m,n-m),1); return r,-cn[m]                         # pairs (e,e)
        if name=="T":                                                                 # all pairs
            m1,m2=a
            for i in s.rng(m1,m2): ad(s.N(m1,m2,i),1)
            return r,-cn[m1]*cn[m2]
        if name=="Y": m1,m2,i=a; assert i in s.rng(m1,m2); ad(s.N(m1,m2,i),1); ad(s.N(m2,m1,i),-1); return r,0
        if name=="L":                                                                 # e3 free, for given e1,e2
            m1,m2,m3,i=a; assert i in s.rng(m1,m2)
            for t in s.types:
                if t[0]==4*m1+2*m2+m3 and t[1]+t[2]==i: ad(t,1)
            ad(s.N(m1,m2,i),-cn[m3]); return r,0
        raise ValueError(tag)
    def urow(s,t):
        assert t in set(s.types); m1,m2,m3=t[0]>>2&1,t[0]>>1&1,t[0]&1; g=s.regions(t); n1,n2=s.n-m1,s.n-m2; i=t[1]+t[2]; r={}
        b=comb(i,t[1])*comb(n1-i,t[3])*comb(n2-i,t[4])*comb(s.W-n1-n2+i,g[6]); z=can(t); r[z]=r.get(z,0)-1; z=s.N(m1,m2,i); r[z]=r.get(z,0)+b; return r,0
def load(d): return Case(d["n"],d["v"],d["K"],d.get("d"),d.get("dmin",0),d.get("dmax"),True)
def hypothesis(d):
    """is the lower bound dmin on the degrees justified ? returns a description of the case"""
    n,v,K=d["n"],d["v"],d["K"]; low=-(-(v-1)//(n-1)); dm=d.get("dmin",0)
    if d.get("d") is None: assert dm<=low and d.get("dmax") is None; return "no root"
    if d.get("dmax") is not None: assert dm<=low and d["dmax"]==d["d"]; return f"maximum degree {d['d']}"
    if dm<=low: return f"some vertex of degree {d['d']}"
    assert dm==d["d"]; return f"minimum degree {d['d']}"
def check(path,quiet=False):
    d=json.load(open(path)); C=load(d); case=hypothesis(d); tot={}; const=Fr(0)
    def add(m,r,k):
        nonlocal const
        const+=m*k
        for t,x in r.items(): tot[t]=tot.get(t,0)+m*x
    for forms,rb,c,m in d["rows"]:
        m=Fr(m); assert m>=0 and C.valid(forms,rb,c),(forms,rb,c); add(m,*C.row(forms,rb,c))
    for t,m in d["U"]: m=Fr(m); assert m>=0; add(m,*C.urow(tuple(t)))
    for tag,m in d["eq"].items(): add(Fr(m),*C.equality(tag))
    worst=const+sum(x*C.tmax(t) for t,x in tot.items() if x>0); ok=worst<0
    if not quiet: print(f"{path}: {'VERIFIED' if ok else 'FAILED'}: n={d['n']} v={d['v']} K={d['K']}, {case}: constant {float(const):.3e}, worst {float(worst):.3e}, {len(d['rows'])} rows",flush=True)
    return ok,d,case
if __name__=="__main__": sys.exit(not all([check(p)[0] for p in sys.argv[1:]]))
