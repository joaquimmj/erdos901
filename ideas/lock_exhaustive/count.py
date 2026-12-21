"""Burnside: number of m-edge k-uniform hypergraphs on at most n points up to isomorphism.  Also Harris test."""
from math import comb,factorial,gcd; from fractions import Fraction as F; import itertools,random
def parts(n,m=None):
    m=m or n
    if n==0: yield []; return
    for a in range(min(n,m),0,-1):
        for p in parts(n-a,a): yield [a]+p
def fixed(p,k,j):
    """k-subsets fixed by g^j, g of cycle type p"""
    c=[1]+[0]*k
    for a in p:
        g=gcd(a,j)
        for _ in range(g):
            for s in range(k,a//g-1,-1): c[s]+=c[s-a//g]
    return c[k]
def count(n,k,M):
    tot=[F(0)]*(M+1)
    for p in parts(n):
        z=1
        for a in set(p): z*=a**p.count(a)*factorial(p.count(a))
        fx=[0]+[fixed(p,k,j) for j in range(1,M+1)]; cy=[0]*(M+1)
        for j in range(1,M+1): cy[j]=(fx[j]-sum(d*cy[d] for d in range(1,j) if j%d==0))//j
        c=[1]+[0]*M
        for j in range(1,M+1):
            if cy[j]: c=[sum(c[s-j*i]*comb(cy[j],i) for i in range(s//j+1)) for s in range(M+1)]
        for s in range(M+1): tot[s]+=F(c[s],z)
    return list(map(int,tot))
if __name__=="__main__":
    assert count(4,2,6)==[1,1,2,3,2,1,1]
    for n in (18,21): print("n",n,"4-sets, classes for m=0..12:",count(n,4,12))
    R=random.Random(1); worst=9
    for _ in range(300):
        n=R.randint(5,10);k=R.randint(2,4);m=R.randint(2,min(8,comb(n,k))); L=[sum(1<<i for i in e) for e in R.sample(list(itertools.combinations(range(n),k)),m)]
        p=sum(any(s&e==e for e in L) and any(s&e==0 for e in L) for s in range(1<<n))/2**n; b=(1-(1-2**-k)**m)**2; assert p<=b+1e-12; worst=min(worst,b/p if p else 9)
    print("Harris bound p<=(1-(1-2^-k)^m)^2 ok, 300 cases, closest ratio %.3f"%worst)
