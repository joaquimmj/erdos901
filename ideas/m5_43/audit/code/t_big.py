"""same test with ~90-bit coefficients: the 64-bit lower bound is rough, the exact 128-bit path decides; minimum on the domain exactly 0 or -1"""
import sys, random; sys.argv=['x','9']; sys.dont_write_bytecode=True
src=open('t_cover.py').read().split('tot=neg=iii=0')[0]; exec(src)
from math import gcd
n1=n2=0
for h,s,b in [(1,3,4),(1,4,4),(2,3,4),(2,4,4),(3,3,3),(3,3,4)]*3:
    N={1:9,2:6,3:4}[h]; K=N+(s*b+5)//6; A,o1,ok=dom(h,N,K,s,b); D=[tuple(map(int,x)) for x in A[ok]]; n=2<<h; exch=s==b
    if not D: continue
    for rep in range(6):
        P=[(tuple(rng.randrange(n) for _ in range(rng.randint(1,4))),rng.getrandbits(90)*rng.choice([-1,1])) for _ in range(4)]
        S=[[(kk,c) for kk in sym(h,exch,k)] for k,c in P]; g=len(S[0]); S=[z for l in S for z in l]
        def ev(X):
            r=0
            for k,c in S:
                for x in k: c*=X[x]
                r+=c
            return r
        mn=min(map(ev,D))
        for eps in (0,1):
            Q=P+[((),F(-mn-eps,g))]; got=C.cov_test(h,N,exch,Q,K,s,b); assert (got is not None)==bool(eps),(h,s,b,N,eps,got)
            if got: assert ev(got)==mn; n2+=1
            n1+=1
print('90-bit coefficients: agree',n1,'negative by exactly 1/|G|:',n2)
try: C.cov_test(1,9,True,[((0,0,0,0),1),((0,),2**125)],16,4,4); print('no reject')
except C.Reject as e: print('reject:',e)
