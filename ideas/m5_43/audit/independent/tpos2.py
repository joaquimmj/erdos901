from cov import *
import random
random.seed(int(sys.argv[1])); 
def runp(key,sym,pr,np=1):
    pts=neg=vi=0
    for i in range(np):
        r=subprocess.run([HERE+'/pos',str(sym),str(pr),str(i),str(np)],input=text(key),capture_output=True,text=True); l=r.stdout.strip().split('\n')[-1].split(); pts+=int(l[4]);neg+=int(l[6]);vi+=int(l[8])
    return pts,neg,vi
def allX(n,N):
    if n==0: yield (); return
    for a in range(N+1):
        for r in allX(n-1,N-a): yield (a,)+r
for trial in range(24):
    h=random.choice([2,2,3]); sw=random.random()<.5; s=random.choice([9,10,13,14]); b=s if sw else s+random.choice([1,2,4]); nv=2<<h; H=1<<h
    N={1:14,2:7,3:4}[h]; 
    # s,b chosen independently of N here: only the relation of (ii) to (iii) is changed
    G=group(h,s==b); q=collections.defaultdict(int)
    for _ in range(random.choice([3,10,40])):
        k=tuple(random.randrange(nv) for _ in range(random.randrange(5))); x=random.randrange(-60,61)
        for g in G: q[tuple(g[t] for t in k)]+=x
    q[()]+=random.choice([0,500,3000])
    mono=collections.defaultdict(int)
    for k,x in q.items(): mono[tuple(sorted(k))]+=x
    key=(h,s,b,N,tuple(sorted(mono.items())))
    nn=0; nadm=0; orb=set()
    for X in allX(nv,N):
        if admissible(key,X):
            nadm+=1
            if peval(key,X)<0: nn+=1; orb.add(min(tuple(X[g[i]] for i in range(nv)) for g in G))
    A=runp(key,0,0); B=runp(key,0,1); D=runp(key,1,1,3)
    ok=A[0]==comb(N+nv,nv) and A[2]==nn==B[2] and D[2]>=len(orb) and (D[2]>0)==(nn>0) and D[2]<=nn
    print(h,s,b,N,'adm',nadm,'naive viol',nn,'orbits',len(orb),'pos',A,B,D,'OK' if ok else 'BAD',flush=True)
