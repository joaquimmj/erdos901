# Independent exact re-check of cert_5_18_37.json, written from the row definitions only (closed forms on explicit vertex-region vectors).
import json, sys
from fractions import Fraction as Fr
from math import comb, factorial
from itertools import product
from collections import defaultdict
d=json.load(open(sys.argv[1])); n,v,K=d["n"],d["v"],d["K"]
def types3():   # region sizes over 3 bits, index = bitmask (bit0=e1)
    for a,b,c,g in product(range(n+1),repeat=4):   # 123,12,13,23
        m=[0]*8; m[7],m[3],m[5],m[6]=a,b,c,g; m[1]=n-a-b-c; m[2]=n-a-b-g; m[4]=n-a-c-g; m[0]=v-sum(m)
        if min(m)>=0: yield tuple(m)
TY=list(types3()); PM=[(0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,0,1),(2,1,0)]
def perm(m,p):
    r=[0]*8
    for k in range(8): r[sum(((k>>j)&1)<<p[j] for j in range(3))]=m[k]
    return tuple(r)
orb=lambda m: min(perm(m,p) for p in PM)
multi=lambda c: factorial(sum(c))//eval("*".join(str(factorial(x)) for x in c))
def rep(i): return (v-2*n+i,n-i,0,0,0,0,n-i,i)          # e3=e2, |e1&e2|=i
tot=defaultdict(Fr); const=Fr(0)      # sum tot[m] T[m] + const
def ways(parts,target):   # number of colourings of disjoint vertex groups (size, allowed classes) with prescribed class totals
    st={tuple(target):1}
    for size,al in parts:
        for _ in range(size):                      # vertex by vertex
            nw=defaultdict(int)
            for s,w in st.items():
                for k in al:
                    if s[k]: t=list(s); t[k]-=1; nw[tuple(t)]+=w
            st=nw
    return st.get((0,)*len(target),0)
for tag,y in d["mult"].items():
    y=Fr(y); name,_,arg=tag.partition(":"); arg=tuple(map(int,arg.split(","))) if arg else ()
    if name=="P":       # sum over (e1,e2) with |e1&e2|=i of E_S f(S) - 1
        assert y>=0; i,s,a,b,g=arg; mm=(v-2*n+i,n-i,n-i,i); c=(s-a-b-g,b,g,a); assert all(0<=x<=z for x,z in zip(c,mm)); den=1
        for x,z in zip(c,mm): den*=comb(z,x)
        for m in TY:
            if m[3]+m[7]!=i: continue
            ins=out=1
            for q in range(4): z=m[q+4]; ins*=comb(mm[q]-z,c[q]-z) if c[q]>=z else 0; out*=comb(mm[q]-z,c[q])
            tot[m]+=y*Fr(ins+out,den)
        tot[rep(i)]-=y
    elif name=="Q":     # sum over e1 of E (f(S)-1)(f(S')-1); classes (S,S')=00,01,10,11
        assert y>=0; p,q=arg[:4],arg[4:]; r=[b-a for a,b in zip(p,q)]; assert sum(p)==n and sum(q)==v and min(r)>=0 and min(p)>=0; den=multi(p)*multi(r)
        for m in TY:
            w=0
            for x in (0,1):
                for z in (0,1):
                    A2={2*x,2*x+1}; A3={z,2+z}; al=lambda k: sorted(({0,1,2,3} if not k&2 else A2)&({0,1,2,3} if not k&4 else A3))
                    u=ways([(m[k],al(k)) for k in (1,3,5,7)],p)
                    if u: w+=u*ways([(m[k],al(k)) for k in (0,2,4,6)],r)
            if w: tot[m]+=y*Fr(w,den)
        for i in range(n+1):   # - f(S) - f(S'), e2 with |e1&e2|=i, both sides
            if v-2*n+i<0: continue
            g=0
            for cls in ((0,1),(2,3),(0,2),(1,3)): g+=Fr(comb(sum(p[k] for k in cls),i)*comb(sum(r[k] for k in cls),n-i),comb(n,i)*comb(v-n,n-i))
            tot[rep(i)]-=y*g
        const+=y*K
    elif name=="E1": tot[(v-n,0,0,0,0,0,0,n)]+=y; const-=y*K
    elif name=="E2":
        for i in range(n+1): tot[rep(i)]+=y/K
        const-=y*K
    elif name=="L":
        i,=arg
        for m in TY:
            if m[3]+m[7]==i: tot[m]+=y/K**2
        tot[rep(i)]-=y/K
    else: raise SystemExit("unknown "+tag)
O=defaultdict(Fr)
for m,x in tot.items(): assert m in set(TY); O[orb(m)]+=x
pos=[x for x in O.values() if x>0]; worst=const+sum(pos)*K**3
print(sys.argv[1].split("/")[-1],"ordered 3-types",len(TY),"orbits",len(set(map(orb,TY))),"const",float(const),"positive coefs",len(pos),"worst",float(worst),"ACCEPTED" if worst<0 else "REJECTED")
