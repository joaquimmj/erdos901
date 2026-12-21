# orders.py v K : LP rows (cuts, pairs) + order rows "E[#critical | e placed on position set P] >= 1", cutting planes, P found by DP
import sys; T0="../triples_lp"; sys.path.insert(0,T0)
import numpy as np, highspy, itertools, random
from scipy.sparse import csr_matrix
from lp3 import LP, can
def ff(a,k):
    r=1.
    for j in range(k): r*=a-j
    return r
def tables(M):
    """vec[kind][inP][l][i]: expected number (summed over ordered triples, as coefficients on T) at position i"""
    v,N=M.v,M.N; m=v-5; V=np.zeros((3,2,6,v,N))   # kinds 0: last-incidences, 1: first-incidences, 2: conflict pairs
    for inP in (0,1):
        for l in range(6-inP):
            for i in range(v):
                r=5-inP-l; A=i-l; B=v-1-i-r
                if A<0 or B<0: continue
                for j in range(M.i0,6):
                    c=0.;d=0.
                    if inP and j: a=j-1; c=j/5*ff(l,a)/ff(4,a)*ff(A,4-a)/ff(m,4-a); d=j/5*ff(r,a)/ff(4,a)*ff(B,4-a)/ff(m,4-a)
                    if not inP and j<5: c=(5-j)*ff(l,j)/ff(5,j)*ff(A,4-j)/ff(m,5-j); d=(5-j)*ff(r,j)/ff(5,j)*ff(B,4-j)/ff(m,5-j)
                    V[0,inP,l,i,M.Nv(j)]+=c; V[1,inP,l,i,M.Nv(j)]+=d
                for t in M.ot:          # (e,e1,e2), e1&e2={x}
                    a,b=t[1],t[2]
                    if inP and (t[0],t[3])==(1,0): p=1/5*ff(l,a)*ff(r,b)/ff(4,a+b)*ff(A,4-a)*ff(B,4-b)/ff(m,8-a-b)
                    elif not inP and (t[0],t[3])==(0,1): p=ff(l,a)*ff(r,b)/ff(5,a+b)*ff(A,4-a)*ff(B,4-b)/ff(m,9-a-b)
                    else: continue
                    V[2,inP,l,i,M.id[can(t)]]+=p
    return V
def worst(M,V,T,K):
    c=np.maximum(V@T,0); mn=c.min(0); ar=c.argmin(0); v=M.v    # DP over positions, l points of e used
    INF=1e9; f=np.full((v+1,6),INF); f[0,0]=0; bk={}
    for i in range(v):
        for l in range(6):
            if f[i,l]>=INF: continue
            for q in (0,1):
                if l+q>5 or v-1-i<5-l-q: continue
                z=f[i,l]+mn[q,l,i]
                if z<f[i+1,l+q]: f[i+1,l+q]=z; bk[i+1,l+q]=(l,q)
    l=5; P=[]; row=np.zeros(M.N); ch=[]
    for i in range(v,0,-1):
        l,q=bk[i,l]; k=ar[q,l,i-1]; row+=V[k,q,l,i-1]; ch.append("LFC"[k])
        if q: P.append(i-1)
    return f[v,5]/K,row,P[::-1],"".join(ch[::-1])
class Primal:
    def __init__(s,M,K):
        s.M,s.K=M,K; N=M.N; A=M.R[:,2:]*K*K; lo=-(M.R[:,0]+M.R[:,1]*K); E=[];b=[]
        e=np.zeros(N); e[M.Nv(5)]=K; E.append(e); b.append(1.); e=np.zeros(N)
        for i in range(M.i0,6): e[M.Nv(i)]+=1
        E.append(e); b.append(1.)
        for i in range(M.i0,6):
            e=np.zeros(N)
            for t in M.ot:
                if t[0]+t[1]==i: e[M.id[can(t)]]+=1/K
            e[M.Nv(i)]-=1; E.append(e); b.append(0.)
        sc=np.maximum(np.abs(A).max(1),np.abs(lo)); sc[sc==0]=1; A=A/sc[:,None]; lo=lo/sc; m=len(A); k=len(E)
        A=np.hstack([np.vstack([A,E]),np.r_[np.ones(m),np.zeros(k)][:,None]])   # last variable z>=0: elastic slack, minimised
        C=csr_matrix(A).tocsc(); h=s.h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
        for q in ("primal_feasibility_tolerance","dual_feasibility_tolerance"): h.setOptionValue(q,1e-9)
        lp=highspy.HighsLp(); lp.num_col_=N+1; lp.num_row_=m+k; lp.col_cost_=np.r_[np.zeros(N),1.]; lp.col_lower_=np.zeros(N+1); lp.col_upper_=np.full(N+1,1e30)
        lp.row_lower_=np.r_[lo,b]; lp.row_upper_=np.r_[np.full(m,1e30),b]; lp.a_matrix_.format_=highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_,lp.a_matrix_.index_,lp.a_matrix_.value_=C.indptr,C.indices,C.data; h.passModel(lp)
    def solve(s,cost=None):
        s.h.run(); x=np.array(s.h.getSolution().col_value); return x[-1],x[:-1]*s.K**2
    def add(s,row,const):   # row.T + const >= 0
        r=row*s.K**2; q=max(abs(r).max(),abs(const)); r=np.r_[r/q,1.]; idx=np.nonzero(r)[0].astype(np.int32); s.h.addRow(-const/q,1e30,len(idx),idx,r[idx])
def selftest():
    # brute force on a random 5-graph: tables vs simulation of placements for a random P
    random.seed(3); v=12; E=[tuple(sorted(random.sample(range(v),5))) for _ in range(9)]; E=sorted(set(E)); K=len(E)
    class Q: pass
    M=LP(5,v,-1); T=np.zeros(M.N)
    for t in itertools.product(E,repeat=3):
        a,b,c=map(set,t); q=(len(a&b&c),len(a&b-c),len(a&c-b),len(b&c-a)); T[M.id[can(q)]]+=1
    cl={}
    for t in M.ot: cl[M.id[can(t)]]=cl.get(M.id[can(t)],0)+1
    T/=np.array([cl[i] for i in range(M.N)]); V=tables(M); P=sorted(random.sample(range(v),5)); R=20000; S=np.zeros((3,v))
    for _ in range(R):
        e=random.choice(E); a=list(e); random.shuffle(a); o=[x for x in range(v) if x not in e]; random.shuffle(o); pos={}
        for x,p in zip(a,P): pos[x]=p
        for x,p in zip(o,[p for p in range(v) if p not in P]): pos[x]=p
        la=np.zeros(v);fi=np.zeros(v)
        for f in E: z=[pos[x] for x in f]; la[max(z)]+=1; fi[min(z)]+=1
        S+=np.array([la,fi,la*fi])
    S*=K/R; l=0; out=[]
    for i in range(v): q=i in P; out.append(V[:,int(q),l,i]@T); l+=q
    out=np.array(out).T; print("self-test max abs gap",abs(out-S).max(),"of max",S.max()); assert abs(out-S).max()<0.04*S.max()
if __name__=="__main__":
    if sys.argv[1]=="test": selftest(); sys.exit()
    v,K=int(sys.argv[1]),int(sys.argv[2]); M=LP(5,v,0,True); V=tables(M); L=Primal(M,K); n=0
    while True:
        z,T=L.solve()
        if z>1e-7: print(f"v={v} K={K} EXCLUDED (float) after {n} order rows, slack {z:.2e}"); break
        val,row,P,ch=worst(M,V,T,K)
        if n<3 or n%20==0: print(f"  v={v} K={K} it={n} E[#crit]={val:.4f} P={P} {ch}",flush=True)
        if val>1-1e-6: print(f"v={v} K={K} NOT excluded; min over P of E = {val:.4f} after {n} rows, P={P} {ch}"); break
        L.add(row,-K); n+=1
