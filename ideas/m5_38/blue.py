# blue.py v K : order rows from the full blue edge: in every order some edge f has each of its 5 points y last in an edge e_y with e_y&f={y}.
# For f on positions P: 1[f blue] <= 1, a_j, a_i*a_j (a_j = # edges last at the j-th point of f and meeting f only there); all linear in T.
import sys, itertools, random, numpy as np
from orders import *
def falling(a,k):
    r=np.ones_like(a,dtype=float)
    for j in range(k): r=r*(a-j)
    return np.where(a<k,0.,r)
class Blue:
    def __init__(s,M):
        v=M.v; m=v-5; P=np.array(list(itertools.combinations(range(v),5))); s.w=1/len(P); L=P-np.arange(5); s.M=M
        # statistics: N1 = ordered pairs meeting in one point; S_q = ordered triples (f,e1,e2) type (0,1,1,q)
        s.idx=[M.Nv(1)]+[M.id[can((0,1,1,q))] if can((0,1,1,q)) in M.id else -1 for q in range(5)]
        k=[("1",None)]+[("a",(j,)) for j in range(5)]+[("aa",(i,j)) for i in range(5) for j in range(i+1,5)]; s.k=k
        s.C=np.zeros((len(k),6,len(P)))
        for q,(a,z) in enumerate(k):
            if a=="a": s.C[q,0]=falling(L[:,z[0]],4)/ff(m,4)/5
            if a=="aa":
                i,j=z
                for c in range(5):
                    if s.idx[1+c]>=0: s.C[q,1+c]=falling(L[:,i],4)*falling(L[:,j]-4,4-c)/ff(m,8-c)/20
    def stats(s,T): return np.array([T[i] if i>=0 else 0. for i in s.idx])
    def row(s,T,K):
        val=np.tensordot(s.stats(T),s.C,axes=(0,1)); val[0]=K; ar=val.argmin(0); tot=val.min(0).sum()*s.w
        row=np.zeros(s.M.N); 
        for q in range(1,len(s.k)):
            co=s.C[q][:,ar==q].sum(1)*s.w
            for i,x in zip(s.idx,co):
                if i>=0: row[i]+=x
        return tot,row,K*(ar==0).sum()*s.w,np.bincount(ar,minlength=len(s.k))
def simulate(E,v,R=20000):
    """E[#critical points], E[# f with all five points last in an edge meeting f only there], E[# blue edges of the greedy colouring]"""
    E=[frozenset(e) for e in E]; tot=np.zeros(3); inc=[[e for e in E if x in e] for x in range(v)]
    for _ in range(R):
        o=list(range(v)); random.shuffle(o); pos={x:i for i,x in enumerate(o)}; la={x:[e for e in inc[x] if max(pos[y] for y in e)==pos[x]] for x in range(v)}
        tot[0]+=sum(1 for x in range(v) if la[x] and any(min(pos[y] for y in e)==pos[x] for e in inc[x]))
        for f in E: tot[1]+=all(any(len(e&f)==1 for e in la[y]) for y in f)
        blue=set()
        for x in o:
            if any(not(e-{x})&blue for e in la[x]): blue.add(x)
        tot[2]+=sum(f<=blue for f in E)
    return tot/R
if __name__=="__main__":
    if sys.argv[1]=="sim":
        random.seed(5)
        for v in (19,21,23,25):       # random hypergraphs with small codegrees and near-equal degrees
            res=[]
            for rep in range(3):
                E=[];cod={};deg=[0]*v
                while len(E)<37:
                    best=None
                    for _ in range(300):
                        e=tuple(sorted(random.sample(range(v),5))); c=(sum(cod.get(p,0)**2 for p in itertools.combinations(e,2))*3+sum(deg[x]**2 for x in e)/10)
                        if e not in E and (best is None or c<best[0]): best=(c,e)
                    e=best[1]; E.append(e)
                    for p in itertools.combinations(e,2): cod[p]=cod.get(p,0)+1
                    for x in e: deg[x]+=1
                res.append(simulate(E,v,4000))
            print(v,"E[#critical], E[#all-five-forced], E[#greedy blue]:",np.round(np.mean(res,0),3),flush=True)
        sys.exit()
    v,K=int(sys.argv[1]),int(sys.argv[2]); M=LP(5,v,0,True); B=Blue(M); V=tables(M); L=Primal(M,K); n=0
    while True:
        z,T=L.solve()
        if z>1e-7: print(f"v={v} K={K} EXCLUDED (float) after {n} rows, slack {z:.2e}"); break
        tot,row,c,cnt=B.row(T,K); val,r2,P,ch=worst(M,V,T,K)
        if n<4 or n%25==0: print(f"  v={v} K={K} it={n} E[blue bound]={tot:.4f} E[#crit]={val:.4f} kinds={cnt.tolist()}",flush=True)
        if tot>1-1e-6 and val>1-1e-6: print(f"v={v} K={K} NOT excluded: blue bound {tot:.4f}, crit {val:.4f}, after {n} rows; stats {np.round(B.stats(T),1).tolist()}"); break
        if tot<1-1e-6: L.add(row,c-1)
        if val<1-1e-6: L.add(r2,-K)
        n+=1
