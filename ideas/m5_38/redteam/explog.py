"""kappa, lambda, weights used by the real certificates against rational series (no decimal, no float)."""
import sys, json
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from fractions import Fraction as F
B=400; ONE=1<<B
def exp_iv(x):
    """integer interval [lo,hi]/2^B for exp(x), x>=0 rational: halve, series, square"""
    h=0
    while x>F(1,4): x/=2; h+=1
    X=x.numerator*ONE//x.denominator; lo=hi=tl=th=ONE; n=0
    while th>1:
        n+=1; tl=tl*X//(ONE*n); th=-(-th*(X+1)//(ONE*n)); lo+=tl; hi+=th
    hi+=2
    for _ in range(h): lo=lo*lo//ONE; hi=-(-hi*hi//ONE)
    return lo,hi
Ls=set(); lam=set(); w=set()
for v in range(21,26):
    for o in json.load(open('../../ideas/m5_38/certs/m5_%d_37.json'%v))['order']:
        G=o['G']; Ls|={F(x) for k in('L1','L2') for r in o[k] for x in r}|{F(x) for k in ('LX','LY') for x in o[k]}
        lam|={(a,G,e) for a in range(1,G) for e in range(1,5)}
gap=0
for L in Ls:
    k=C.exp_low(L); lo,hi=exp_iv(L) if L>=0 else (0,0); assert L>=0
    assert k*(hi)<=C.UNIT*ONE, L                         # kappa*exp(L) <= 1
    assert (k+2)*lo>C.UNIT*ONE                          # and within 2 units
for a,G,e in lam:
    l=C.lam_up(a,G,e); lo,hi=exp_iv(F(l,C.UNIT)); p=F(a,G)**e; q=1/(1-p)
    assert F(lo,ONE)>=q*(1-F(1,1<<380)) and F(exp_iv(F(l-2,C.UNIT))[0],ONE)<q      # exp(lambda) >= 1/(1-p)
# weights: exact sum over all cells = 1/((p+1)(p+2)) = integral of (1-t2)^p on t1<t2
for G in (1,2,7,200):
    for p in range(4):
        s=sum(C.weight(G,p,b,False)*b+C.weight(G,p,b,True) for b in range(G)); ex=F(1,(p+1)*(p+2)); assert 0<=F(s,C.UNIT)-ex<F(2*G*G,C.UNIT)
print('tangent points checked',len(Ls),'max L',float(max(Ls)),'; lambdas',len(lam),'; weights ok')
