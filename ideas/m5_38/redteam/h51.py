import sys, random, time
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from hyper import *
v=17; E=fano51(); K=len(set(E)); assert K==51; rng=random.Random(3); sp=C.Space(v,K); T=T_vec(E,sp.orbit,sp.size,v); S=[set(e) for e in E]; t0=time.time(); n=pos=0; low={}
def reg(t): 
    r=[0]*(1<<len(t))
    for x in range(v): r[sum((x in e)<<i for i,e in enumerate(t))]+=1
    return r
while time.time()-t0<30:
    for fam,nf in dict(P=3,I=2,T=1,F=0,D=3,DD=2,C=3,CC=2).items():
        r=reg([rng.choice(S) for _ in range(nf)]); k,l=rng.randint(0,14),rng.randint(0,14)
        if fam in 'PITF': c=[max(0,min(x,round(x/2+rng.gauss(0,1)))) for x in r]
        elif fam[0]=='D': c=[rng.choice([i for i,x in enumerate(r) if x])]
        else: c=list(rng.choice([(a,b) for a in range(len(r)) for b in range(len(r)) if r[a] and r[b]-(a==b)>0]))
        tag='F:%d,%d,%d'%(c[0],k,l) if fam=='F' else '%s%s:%s|%s'%(fam,k if fam in('I','T','DD','CC') else '',','.join(map(str,r)),','.join(map(str,c)))
        row,d=sp.base_row(tag); x=sum(q*T[o] for o,q in row.items()); assert x>=0,tag; n+=1; pos+=x>0
        if x>0: low[fam]=min(low.get(fam,9e9),x/d)
print('v=17 K=51 rows',n,'>0:',pos,'smallest positive',{a:'%.3g'%b for a,b in low.items()})
G=60; tt=[min((a+1)/G,.995) for a in range(G)]; import math
for k in range(5):
    best=9e9
    for sc in (.3,.6,1,1.4):
        L=['%.5f'%min(sc*15*-math.log(1-t**4),6) for t in tt]
        for uv in ([0]*G,[1]*G,[int(a<G//2) for a in range(G)]):
            x=sum(q*T[o] for o,q in sp.order_row(dict(k=k,G=G,y='1',useV=uv,LX=L,LY=L[::-1],L1=[L]*5,L2=[L]*4,kind=[['2'*(G-a) for a in range(G)]]*4)).items())/C.UNIT; best=min(best,x); assert x>=0
    print('  order k=%d smallest row/(K or 1) %.3f'%(k,best/(K if k else 1)))
