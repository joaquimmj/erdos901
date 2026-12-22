# Genuine non-2-colourable covering hypergraphs on v=17,21,23,26 vertices (H51 + covering edges): all rows/blocks of the real certificates must be >= 0 on them.
import sys; sys.argv=['x','11']
from t import *
import json, numpy as np
fano=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
H51=[frozenset(f+(7+i,12+i)) for f in fano for i in range(5)]+[frozenset((7+i if c>>i&1 else 12+i) for i in range(5)) for c in range(32) if bin(c).count('1')%2==0]
def extend(v):
    H=list(H51); un={p for p in combinations(range(v),2) if not any(set(p)<=e for e in H)}
    while un:
        best=max((frozenset(rnd.sample(range(v),5)) for _ in range(300)),key=lambda e:sum(p in un for p in combinations(sorted(e),2)))
        if best in H or not any(p in un for p in combinations(sorted(best),2)): continue
        H.append(best); un-=set(combinations(sorted(best),2))
    return H
def T4(H,v,X):
    K=len(H); I=np.zeros((K,v),np.int64)
    for i,e in enumerate(H):
        for x in e: I[i,x]=1
    # |intersections| determine the type: pairwise, triple, quadruple
    P2=I@I.T; T=[0]*X.n; allc=Counter()
    trip=np.einsum('ax,bx,cx->abc',I,I,I)
    for a in range(K):
        for b in range(K):
            ab=I[a]*I[b]; q=(I*ab)@I.T                       # q[c,d]=|a b c d|
            code=P2[a][:,None]+6*(P2[a][None,:]+6*(P2[b][:,None]+6*(P2[b][None,:]+6*(P2+6*(trip[a,b][:,None]+6*(trip[a,b][None,:]+6*(trip[a]+6*(trip[b]+6*q))))))))
            u,n=np.unique(code,return_counts=True)
            for x,y in zip(u.tolist(),n.tolist()): allc[(int(P2[a,b]),x)]+=y
    for (ab,x),n in allc.items():
        g=[]
        for _ in range(10): g.append(x%6); x//=6
        ac,ad,bc,bd,cd,abc,abd,acd,bcd,abcd=g
        S={15:abcd,7:abc,11:abd,13:acd,14:bcd,3:ab,5:ac,9:ad,6:bc,10:bd,12:cd,1:5,2:5,4:5,8:5,0:v}
        m=[sum((-1)**(bin(w).count('1')-bin(z).count('1'))*S[w] for w in range(16) if w&z==z) for z in range(16)]
        o=X.orb[tuple(m)]; T[o]+=n
    return [F(t,s) for t,s in zip(T,X.size)]        # T[o] = value for each ordered type of the orbit
D='SCRATCH/m38lp/exact42/certs/'
def G(k): 
    n=6; L1=[[F(rnd.randint(0,20),10) for a in range(n)] for _ in range(5)]; L2=[[F(rnd.randint(0,20),10) for a in range(n)] for _ in range(4)]
    return k,n,L1,L2,[[''.join(rnd.choice('012') for _ in range(n-a)) for a in range(n)] for _ in range(4)]
for v,files in [(17,['c_17_42']),(21,['c_21_42']),(23,['c_23_42_1101','c_23_42_951']),(26,['c_26_42']),]:
    H=extend(v); K=len(H); X=ck.Ctx(v,K); T=T4(H,v,X); assert T[X.one]==K and sum(t*s for t,s in zip(T,X.size))==K**4
    assert all(0<=t<=ck.perm(K,d) for t,d in zip(T,X.d)); assert min(sum(x in e for e in H) for x in range(v))>=X.dmin
    c2=lambda i:i*(i-1)//2; L=sum(c2(len(e&f)) for e in H for f in H); br=(L-37,L+11)
    ev=lambda c:sum(x*t for x,t in zip(c,T))
    st=Counter(); mn={}
    def chk(name,x):
        st[name]+=1; mn[name]=min(mn.get(name,x),x)
        if x<0: print('NEGATIVE',v,name,float(x))
    for s in X.types[3]:
        c=[F(0)]*X.n; ck.fold_rows(X,[(F(1),ck.eq(X,s))],c); assert ev(c)==0
    for f in files:
        d=json.load(open(D+f+'.json'))
        for r in rnd.sample(d['rows'],min(80,len(d['rows']))):
            if r['f']=='cov': continue
            y,g=ck.read_row(X,{**r,'y':1},True,br,'r'); c=[F(0)]*X.n; ck.fold_rows(X,[(y,g)],c); chk(r['f'],ev(c))
        jobs={0:[],1:[]}
        for b in d['blocks']:
            bl=ck.read_block(X,b,True,'b')
            if b['f']=='loc':
                s_,e_,R_,mo=bl[1]; jobs[mo].append((s_,e_,R_,X.dmin if mo and s_==1 else 1,bl[3],[0]*X.n)); continue
            c=[F(0)]*X.n; ck.fold_blocks(X,[bl],c); chk(b['f'],ev(c))
        for mo,jl in jobs.items():
            if jl:
                ck.loc_run(X,mo,jl)
                for jb in jl: chk('loc%d'%mo,ev(jb[5]))
    if v<24:
        for k in (1,2,3,4):
            for _ in range(2): c=[F(0)]*X.n; ck.fold_rows(X,[(F(1),ck.row_ord(X,*G(k)))],c); chk('ord',ev(c))
        for _ in range(8):
            i=rnd.randint(max(0,10-v),5); dd=(v-10+i,5-i,5-i,i); z=[rnd.randint(0,q) for q in dd]; b=[rnd.randint(0,q) for q in z]; w=[q for q in range(4) for _ in range(z[q]-b[q])]; rnd.shuffle(w)
            c=[F(0)]*X.n; ck.fold_rows(X,[(F(1),ck.row_path(X,i,tuple(b),tuple(w)))],c); chk('path-rnd',ev(c))
    for t in (0,1,2):
        for j in ([-1] if t==0 else range(-1,6)):
            c=[F(0)]*X.n; ck.fold_rows(X,[(F(1),ck.row_br(X,t,j,*br))],c); N=1 if j<0 else sum(len(e&f)==j for e in H for f in H)
            assert ev(c)==(37*11 if t==0 else 37*N if t==1 else 11*N)
    print(v,'K',K,'L',L,dict(st),{k:'%.3g'%float(x) for k,x in mn.items()},flush=True)
