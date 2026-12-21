#!/usr/bin/env python3
"""Checks of the statements of NOTES.md.  (1) lemmas 2, 3 by exhaustive enumeration on small hypergraphs (triangle, Fano, K_5^3, the 23-edge
4-uniform example) ; (2) formulas of split25.py / line25.py against sampling on AG(2,5) + 7 edges inside a set U (v=25, 37 edges)."""
import sys, os, itertools, random, numpy as np
from math import comb
import split25, line25
from split25 import pm, gain
R=random.Random(1)
def load():
    F=[(i,(i+1)%7,(i+3)%7) for i in range(7)]; out=[("triangle",3,2,[(0,1),(0,2),(1,2)]),("fano",7,3,F),("K53",5,3,list(itertools.combinations(range(5),3)))]
    p=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","constructions","seymour_toft.txt")
    E=[tuple(int(x) for x in l.split()) for l in open(p) if l.strip() and l[0]!="#"]; E=[e for e in E if len(e)==4]; vs=sorted({x for e in E for x in e}); E=[tuple(vs.index(x) for x in e) for e in E]
    if E: out.append(("seymour_toft",len(vs),4,E))
    return out
def small(name,v,n,E):
    C=np.arange(1<<v,dtype=np.int64); b=np.array([sum(1<<x for x in e) for e in E]); mono=sum(((C&q)==q)|((C&q)==0) for q in b); assert mono.min()>=1,"2-colourable"
    ck=0
    for t in range(300):
        W=R.sample(range(v),R.randint(1,min(v,n+1))); wm=sum(1<<x for x in W); tau=C.copy(); lossb=0.; N0=0; tot=0.
        for w in W:
            S=[q for q in b if q&wm==1<<w]; s=len(S); X=sum(((C&(q&~wm))==(q&~wm)).astype(int) for q in S) if S else 0*C; Y=sum(((C&(q&~wm))==0).astype(int) for q in S) if S else 0*C
            m=np.minimum(X,Y).mean(); mu=s*.5**(n-1); pi=1-(1-.5**(n-1))**s; M=pi*pi+(mu-pi)**2; assert m<=M+1e-12,(name,m,M); ck+=1; tot+=M       # lemma 2
            c=np.array([R.random()<.5 for _ in range(1<<v)]) ; blue=np.where(X<Y,True,np.where(X>Y,False,((C*2654435761>>7)^(C&~wm)).astype(bool)&False|((C>>w)&1).astype(bool)))
            tau=np.where(blue,tau|(1<<w),tau&~(1<<w))
        # theorem 3 with ties kept as the initial (independent) colour
        for q in b:
            T=q&wm; j=bin(T).count("1")
            if j==0: tot+=2*.5**n
            elif j>=2: tot+=.5**(n-j)*(((tau&T)==T)|((tau&T)==0)).mean()
        fin=sum(((tau&q)==q)|((tau&q)==0) for q in b).mean(); assert 1<=fin<=tot+1e-12,(name,fin,tot); ck+=1
    print(name,"lemma 2 and theorem 3:",ck,"checks ok")
def affine(h):
    P=[(x,y) for x in range(5) for y in range(5)]; L=[[(x,(m*x+c)%5) for x in range(5)] for m in range(5) for c in range(5)]+[[(c,y) for y in range(5)] for c in range(5)]
    E=[tuple(P.index(p) for p in l) for l in L]; U=R.sample(range(25),h)
    while True:
        X=[tuple(R.sample(U,5)) for _ in range(7)]
        if len({x for e in X for x in e})==h: return E+X,sorted(U)
def big(h,a,N=150000):
    E,U=affine(h); L=[x for x in range(25) if x not in U]; rng=np.random.default_rng(1); col=rng.random((N,25))<.5
    ran=np.argsort(rng.random((N,h)),axis=1)<a; col[:,U]=ran; al=[col[:,list(e)] for e in E]; mono=sum((x.all(1)|~x.any(1)).astype(int) for x in al); us=set(U)
    hj=[sum(len(us&set(e))==j for e in E) for j in range(6)]; Phi=sum(pm(h,a,j,5-j)*hj[j] for j in range(6)); assert abs(mono.mean()-Phi)<.02
    assert sum(hj)==37 and sum(j*x for j,x in enumerate(hj))==185-6*len(L) and sum(comb(j,2)*x for j,x in enumerate(hj))==comb(h,2)+70
    worst=0; bounds=[]
    def D(w,skip=()):
        d=np.zeros(N,int)
        for e in E:
            if w in e and e not in skip: y=col[:,[z for z in e if z!=w]]; d+=y.all(1).astype(int)-(~y.any(1)).astype(int)
        return d
    for w in R.sample(L,min(4,len(L))):
        pi=tuple(sorted((len(us&set(e)) for e in E if w in e),reverse=True)); assert sum(pi)==h and len(pi)==6; worst=max(worst,abs(abs(D(w)).mean()/2-gain(h,a,pi)))
    for f in E:
        T=[z for z in f if z in us]; W=[z for z in f if z not in us]; j=len(T); l=5-j
        if not l: continue
        c2=col.copy(); G=Q=0.
        for w in W:
            pi=tuple(sorted((len(us&set(e)) for e in E if w in e),reverse=True)); g,q=line25.law(h,a,pi,j); G+=g; Q+=q; d=D(w,(f,)); worst=max(worst,abs(abs(d).mean()/2-g)); c2[:,w]=np.where(d<0,True,np.where(d>0,False,col[:,w]))
        # ties: if some w is tied, it is used to break f
        tied=np.array([D(w,(f,))==0 for w in W]).T; bad=(c2[:,list(f)].all(1)|~c2[:,list(f)].any(1))&tied.any(1); i=tied.argmax(1); rows=np.where(bad)[0]; Wa=np.array(W); c2[rows,Wa[i[rows]]]^=True
        fin=sum((c2[:,list(e)].all(1)|~c2[:,list(e)].any(1)).astype(int) for e in E).mean(); bd=Phi-pm(h,a,j,l)-G+Q/l; assert fin<=bd+.03,(fin,bd); bounds.append((bd,fin))
    print("AG(2,5)+7 h=%d a=%d: Phi %.3f, max formula error %.4f, best line bound %.3f (true %.3f), all %d bounds hold"%(h,a,Phi,worst,*min(bounds),len(bounds)))
if __name__=="__main__":
    for x in load(): small(*x)
    for h,a in ((6,3),(8,4),(11,5),(15,7)): big(h,a,60000)
