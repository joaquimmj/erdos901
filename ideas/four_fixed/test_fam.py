"""Brute force: every family of fam.py against its definition on random small 5-graphs (all placements enumerated)."""
import itertools, random, math, sys, numpy as np
import fam
from fam import *
v=9; K=6; random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1); n=5
E=random.sample([sum(1<<i for i in c) for c in itertools.combinations(range(v),5)],K)
F=Fam(v); T=F.ty; ix={t:i for i,t in enumerate(T.ty)}
def reg(es): c=[0]*16; [c.__setitem__(q,c[q]+1) for q in (sum((e>>x&1)<<i for i,e in enumerate(es)) for x in range(v))]; return tuple(c[1:])
idof=dict(zip(T.L[4],T.id4)); p=np.zeros(T.T)
for q in itertools.permutations(E,4): p[idof[reg(q)]]+=1
p/=p.sum(); mono=lambda e,S: bin(e&S).count("1") in (0,5)
OR=dict(D="4,1,1,3;2,2,3,2",S="5,4;6,3")
F.addrows("c",3,2,OR["S"],(("m1",1),)); F.addrows("I2",2,2,OR["S"],(("m1",1),("m1",2))); F.addrows("Q3",1,4,OR["D"],(("m1",1),("m1",2),("m2",1))); F.addrows("Q4",0,4,OR["D"],(("m1",1),("m1",2),("m2",1),("m2",2))); F.addrows("X",2,4,OR["D"],(("m1",1),("m2",1)))
F.addblock("P",2,1,"9",(),("0000","1000","0100","0011")); F.addblock("L",1,2,OR["S"],(("m1",1),),("0000","0001","1010")); F.addblock("D",0,4,OR["D"],(("m1",1),("m2",1)),("0000","1000")); F.addblock("D2",0,4,OR["D"],(("m1",1),("m1",2)),("0000","0001"))
TT="5,2,1,1;4,4,0,1;4,3,1,1;5,4,0,0"
F.addrows("Y",1,4,TT,(("m1",1),("c2",2),("c2",3))); F.addrows("Z",3,2,"7,2;8,1",(("c1",1),)); F.addblock("G",1,2,"7,2;8,1",(("c1",1),),("0000","1000")); F.addblock("H",0,4,TT,(("m1",1),("c2",2)),("0000","1000")); F.addrows("W",2,2,"7,2;8,1",(("c1",1),("c1",2)))
F.addrows("T",1,8,"1,1,1,2,1,2,1,0",(("m1",1),("m2",1),("m4",1))); F.addrows("U",0,8,"1,1,1,2,1,2,1,0;0,0,1,4,1,2,1,0",(("m1",1),("m1",2),("m2",1),("m4",1)))
F.compute()
def classes(C,sz): # all assignments of the points
    for a in set(itertools.permutations(sum(([c]*s for c,s in enumerate(sz)),[]))) if v<=0 else gen(C,list(sz)): yield a
def gen(C,left,pre=()):
    if not any(left): yield pre; return
    for c in range(C):
        if left[c]: left[c]-=1; yield from gen(C,left,pre+(c,)); left[c]+=1
def fval(asg,m): S=sum(1<<x for x in range(v) if asg[x]&int(m[1])); return sum(mono(e,S) if m[0]=="m" else e&S==S for e in E)
bad=0; cnt=0; cache={}
def allasg(C,sizes):
    if (C,sizes) not in cache: cache[C,sizes]=[(o,a) for o,z in enumerate(sizes.split(";")) for a in gen(C,list(map(int,z.split(","))))]
    return cache[C,sizes]
def cells(asg,rt,R,C,j=None): 
    c=[0]*((1<<R)*C)
    for x in range(v):
        if j is None or j>>x&1: c[sum((e>>x&1)<<i for i,e in enumerate(rt))*C+asg[x]]+=1
    return tuple(c)
want={}
for tag,R,C,sizes,facs in F.rows:
    for o,a in allasg(C,sizes):
        w=math.prod(fval(a,m)-k for m,k in facs)
        for rt in itertools.permutations(E,R): key=(o,)+cells(a,rt,R,C)[C:]; want[tag,key]=want.get((tag,key),0)+w
for key,r in F.getrows(K):
    x=(r@p)*1.0; R={"c":3,"I2":2,"Q3":1,"Q4":0,"X":2,"Y":1,"Z":3,"W":2,"T":1,"U":0}[key[0]]; x*=fall(K,R); y=want.pop((key[0],key[3:]),0); cnt+=1
    if abs(x-y)>1e-6*max(1,abs(y)): bad+=1; print("ROW",key,x,y)
bad+=any(want.values()); print("rows",cnt,"bad",bad)
nb=0
for key,occ,sc,M in F.getblocks(K):
    tag,sizes,facs,rep=key[:4]; k=key[4:]; R=[b[1] for b in F.blks if b[0]==tag][0]; C=[b[2] for b in F.blks if b[0]==tag][0]; m=len(occ); a_,b_=tri(m); r=[int(x) for x in rep]
    W=np.zeros((m,m)); io={o:i for i,o in enumerate(occ)}
    for o,a in allasg(C,sizes):
        w=math.prod(fval(a,mm)-kk for mm,kk in facs)
        for rt in itertools.permutations(E,R):
            c=cells(a,rt,R,C)
            if (o,)+c[C:]!=k: continue
            js=[e for e in E if e not in rt]; oc=[cells(a,rt,R,C,j) for j in js]
            for i,j in enumerate(js):
                for i2,j2 in enumerate(js):
                    if oc[i] in io and oc[i2] in io:
                        t=cells(a,rt,R,C,j&j2); kr=1
                        for q in range(len(c)): kr*=sum((-1)**(r[q]-z)*comb(r[q],z)*fall(t[q],z)*fall(max(0,c[q]-oc[i][q]-oc[i2][q]+t[q]),z)*fall(oc[i][q]-t[q],r[q]-z)*fall(oc[i2][q]-t[q],r[q]-z) for z in range(r[q]+1))
                        W[io[oc[i]],io[oc[i2]]]+=w*kr
    X=np.zeros((m,m)); z=M@p*fall(K,R+1); X[a_,b_]=z; X[b_,a_]=z; X/=np.outer(sc,sc); nb+=1
    if abs(X-W).max()>1e-6*max(1,abs(W).max()): bad+=1; print("BLOCK",key,abs(X-W).max(),abs(W).max())
print("blocks",nb,"bad",bad)

for key,occ,sc,M in flag2(T,2,"5,4;7,2",K):
    m=len(occ); a_,b_=tri(m); io={o:i for i,o in enumerate(occ)}; W=np.zeros((m,m))
    for o,a in allasg(2,key[1]):
        S=sum(1<<x for x in range(v) if a[x]); u=np.zeros(m)
        for e,f in itertools.permutations(E,2):
            t=[[bin(z&~S).count("1"),bin(z&S).count("1"),0,0] for z in (e&f,e&~f,f&~e)]; u[io[max(tuple(t[0]+t[1]+t[2]),tuple(t[0]+t[2]+t[1]))]]+=1
        W+=np.outer(u,u)
    X=np.zeros((m,m)); z=M@p*fall(K,2); X[a_,b_]=z; X[b_,a_]=z; X/=np.outer(sc,sc); print("F2",m,abs(X-W).max(),abs(W).max()); assert abs(X-W).max()<1e-6*abs(W).max()
