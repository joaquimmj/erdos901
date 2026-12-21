"""export.py solution.pkl out.json : integer certificate from the multipliers of the interior point (checked afterwards by check4.py)"""
import sys, pickle, json, math, numpy as np, four as f
def denom(tag,n):
    """product (d)_(2r) of the kernels, and class size: turns the float normalisation of four.py into the integer one of check4.py"""
    g=tag[0]
    if g in('pair','higher'): i,*r=tag[1:]; D=(i,5-i,5-i,n-10+i); c=1
    elif g in('lr','gr'): s,e,*r=tag[1:]; D=(e,5-e,s-e,n-5-s+e); c=math.comb(n,s)
    elif g=='panel': return math.factorial(n)
    else: s,l,*r=tag[1:]; D=(s,n-s); c=math.comb(n,s)
    return c*math.prod(math.perm(d,2*u) for d,u in zip(D,r))
def export(n,m,q,big=10**9,drop=1e-11):
    """q : solved sdp.Prob"""
    import fractions; out=[]
    for l,a in zip(q.L,q.lam):
        if not len(a): continue
        for k,x,mx in zip(l.keyf,a,l.mx):
            if x<drop: continue
            g=k[0]
            if g=='c' or g=='b': d=math.prod(map(math.comb,f.ccells(n,TRI(n)[k[1]]),k[2:]))
            elif g=='point': d=f.ccells(n,TRI(n)[k[1]])[k[2]]
            elif g=='both': c=f.ccells(n,TRI(n)[k[1]]); d=c[k[2]]*(c[k[3]]-(k[2]==k[3]))
            elif g=='path': i=k[1]; d=math.prod(map(math.factorial,(n-10+i,5-i,5-i,i)))
            else: i=k[1]; d=math.prod(map(math.comb,(n-10+i,5-i,5-i,i),k[3:]))
            out.append(([g,*map(int,k[1:])],x/mx,d))
    for b,Z,(D,mm) in zip(q.B,q.Z,q.sc):
        w,V=np.linalg.eigh(Z); d=denom(b.tag,n)
        for x,v in zip(w,V.T):
            if x<drop: continue
            z=v*D; r=np.abs(z).max(); zi=np.rint(z/r*10**6).astype(int); out.append(([b.tag[0],*map(int,b.tag[1:]),*map(int,zi)],x/mm*r*r/1e12,d))
    F=fractions.Fraction; vals=[F(x)/d for _,x,d in out]; 
    top=max(int(1/v) for v in vals)                      # smallest weight gets about 9 digits
    ent=[[k,max(1,round(v*top*big))] for (k,_,_),v in zip(out,vals)]; return dict(n=n,m=m,tests=ent)
def TRI(n):
    import itertools as it
    return [t for t in it.product(range(5),repeat=4) if t[0]<=t[1]<=t[2] and t[3]<=t[0] and min(f.ccells(n,t))>=0]
