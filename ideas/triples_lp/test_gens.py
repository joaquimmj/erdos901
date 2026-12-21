#!/usr/bin/env python3
"""Every row of gen, gen3, gen5 against its definition: average over ALL vertex permutations of a random H."""
import subprocess, random, sys
from itertools import permutations, combinations, product
from math import comb
from collections import Counter
from functools import lru_cache
can=lambda t:(t[0],)+tuple(sorted(t[1:]))
def go(n,v,seed,limit):
    random.seed(seed); V=list(range(v)); K=random.randint(4,9); H=[frozenset(e) for e in random.sample(list(combinations(V,n)),K)]
    T=Counter()
    for a,b,d in product(H,repeat=3):
        x=len(a&b&d); T[(x,len(a&b)-x,len(a&d)-x,len(b&d)-x)]+=1
    hd=subprocess.run(["./gen",str(n),str(v),"0"],capture_output=True,text=True).stdout.split("\n"); N=int(hd[0]); ty=[tuple(map(int,l.split())) for l in hd[1:N+1]]; Tv=[T.get(t,0) for t in ty]
    rows=[(l.split()[0],[0.]+list(map(float,l.split()[1:]))) for l in hd[N+1:] if l]
    for p,a in (("gen3",[n,v,v]),("gen5",[n,v,v])):
        rows+=[(l.split()[0],list(map(float,l.split()[1:]))) for l in subprocess.run(["./"+p]+list(map(str,a)),capture_output=True,text=True).stdout.split("\n") if l]
    by={}
    for r in rows: by.setdefault("".join(c for c in r[0].split(":")[0] if not (c.isdigit() and r[0][0] in "ID")),[]).append(r)
    img=[[frozenset(s[x] for x in e) for e in H] for s in permutations(V)]; full=frozenset(V); cnt=Counter(); d0=(v-1+n-2)//(n-1)
    def f(h,S): C=full-S; return sum(e<=S or e<=C for e in h)
    def cells(c):
        o=[];z=0
        for x in c: o.append(frozenset(range(z,z+x))); z+=x
        return o
    def split(inside,outside):  # blocks: inside e0 first
        I=cells(inside); s=sum(inside); O=[frozenset(y+s for y in b) for b in cells(outside)]; return [a|b for a,b in zip(I,O)]
    def Nn(h,A): return sum(A<=e for e in h)
    for fam,rs in by.items():
        for tag,r in random.sample(rs,min(limit,len(rs))):
            nm,_,arg=tag.partition(":"); a=tuple(map(int,arg.split(","))); e0=frozenset(range(n)); cond=1
            if nm=="P":
                i,s,x,y,z=a; e1=frozenset(range(i))|frozenset(range(n,2*n-i)); A=list(range(i))[:x]+list(range(i,n))[:y]+list(range(n,2*n-i))[:z]; o=[q for q in V if q not in e0|e1]; S=frozenset(A+o[:s-x-y-z]); val=lambda h:f(h,S)-1; cond=(e1,i)
            elif nm in("Q",) or nm[0]=="I":
                p,q=a[:4],a[4:]; B=split(p,[y-x for x,y in zip(p,q)]); S=B[2]|B[3]; U=B[1]|B[3]; k=int(nm[1:]) if nm[0]=="I" else 0
                val=(lambda h:(f(h,S)-1)*(f(h,U)-1)) if not k else (lambda h:(f(h,S)-k)*(f(h,S)-k-1))
            elif nm=="C" or nm[0]=="D":
                B=cells(a); S,U,W=(frozenset().union(*[B[j] for j in range(8) if j>>b&1]) for b in (2,1,0)); cond=0; k=int(nm[1:]) if nm[0]=="D" else 0
                val=(lambda h:(f(h,S)-1)*(f(h,U)-1)*(f(h,W)-1)) if not k else (lambda h:(f(h,S)-k)*(f(h,S)-k-1)*(f(h,W)-1))
            elif nm=="Z1":
                k,i,x,y=a; e1=frozenset(range(i))|frozenset(range(n,2*n-i)); cond=(e1,i); reg={3:list(range(i)),1:list(range(i,n)),2:list(range(n,2*n-i)),0:[q for q in V if q not in e0|e1]}; A=[reg[x].pop(0)]
                if k==2: A.append(reg[y].pop(0))
                A=frozenset(A); c=d0 if k==1 else 1; val=lambda h:Nn(h,A)-c
            elif nm=="Z2":
                k,m1,m2,s,p=a; best=None
                for ins in [frozenset(range(p))|frozenset(range(n,n+s-p))]:
                    S=ins; pool={(e,g):[q for q in V if (q<n)==bool(e) and (q in S)==bool(g)] for e in(0,1) for g in(0,1)}; A=[pool[(m1&1,m1>>1)].pop(0)]
                    if k==2: A.append(pool[(m2&1,m2>>1)].pop(0))
                A=frozenset(A); c=d0 if k==1 else 1; val=lambda h:(Nn(h,A)-c)*(f(h,S)-1)
            elif nm in("Z3","ZI"):
                if nm=="Z3": ka,kb,ov,me=a
                else: ka,k,me=a; kb=ov=ka
                t=ka+kb-ov; I=list(range(n)); O=list(range(n,v)); mk=[(I if me>>j&1 else O).pop(0) for j in range(t)]; A=frozenset(mk[:ka]); B=frozenset(mk[ka-ov:]); ca,cb=(d0 if z==1 else 1 for z in (ka,kb))
                val=(lambda h:(Nn(h,A)-ca)*(Nn(h,B)-cb)) if nm=="Z3" else (lambda h:(Nn(h,A)-k)*(Nn(h,A)-k-1))
            elif nm in("Z4","Z5"):
                k=a[0]; kk=a[1] if nm=="Z5" else 0; q=a[-6:-2]; m1,m2=a[-2:]; B=cells(q); pool=[sorted(b) for b in B]; A=[pool[m1].pop(0)]
                if k==2: A.append(pool[m2].pop(0))
                A=frozenset(A); c=d0 if k==1 else 1; S=B[2]|B[3]; U=B[1]|B[3]; cond=0
                val=(lambda h:(Nn(h,A)-c)*(f(h,S)-1)*(f(h,U)-1)) if nm=="Z4" else (lambda h:(Nn(h,A)-c)*(f(h,S)-kk)*(f(h,S)-kk-1))
            else: continue
            if cond==0: E=sum(val(h) for h in img)/len(img)
            elif cond==1: E=comb(v,n)*sum(val(h) for h in img if e0 in h)/len(img)
            else: E=comb(v,n)*comb(n,cond[1])*comb(v-n,n-cond[1])*sum(val(h) for h in img if e0 in h and cond[0] in h)/len(img)
            got=r[0]+r[1]*K+sum(x*y for x,y in zip(r[2:],Tv))
            cnt[(fam,abs(got-E)<1e-6*max(1,abs(E)))]+=1
            if abs(got-E)>=1e-6*max(1,abs(E)) and cnt[(fam,False)]<=2: print("BAD",n,v,tag,got,E)
    print(n,v,"K",K,dict(cnt),flush=True)
go(*map(int,sys.argv[1:]))
