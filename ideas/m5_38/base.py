# Elementary per-vertex bound (link rows made disjoint by the splitting lemma): f(d) = P(some all-early row and some all-late row)
from fractions import Fraction as F
from math import comb, factorial as fa
def B(a,b): return F(fa(a)*fa(b),fa(a+b+1))          # int x^a (1-x)^b
def f(d,first=0):   # `first` rows contain a mark placed first: 3 other points, can only be the early row
    m=d-first; tot=F(0)
    # P = 1 - P(no early) - P(no late) + P(neither);  neutral row: early x^4, late y^4 ; marked row: early x^3
    for i in range(m+1):
        for j in range(first+1): tot-=(-1)**(i+j)*comb(m,i)*comb(first,j)*B(4*i+3*j,0)
        tot-=(-1)**i*comb(m,i)*B(0,4*i)
        for k in range(m-i+1):
            for j in range(first+1): tot+=(-1)**(i+k+j)*comb(m,i)*comb(m-i,k)*comb(first,j)*B(4*i+3*j,4*k)
    return tot+1
if __name__=="__main__":
    fs=[float(f(d)) if d else 0 for d in range(0,15)]; print("f(d):",[round(x,4) for x in fs])
    for K in (36,37):
        for v in range(19,27):
            S=5*K; lo=-(-(v-1)//4); q,r=divmod(S,v); reg=r*fs[q+1]+(v-r)*fs[q]
            # one vertex of maximum degree D first: it is never critical; D rows elsewhere lose a point
            best=[]
            for D in range(q+(r>0),13):
                rest=S-D; qq,rr=divmod(rest,v-1); degs=[qq+1]*rr+[qq]*(v-1-rr)
                h=[1]*(v-1); ex=4*D-(v-1)
                for i in range(ex): h[i%(v-1)]+=1
                best.append((D,round(sum(float(f(a,min(b,a))) for a,b in zip(degs,h)),3)))
            print(f"K={K} v={v} near-regular sum f = {reg:.4f}   max-degree vertex first: {best[:4]}")
