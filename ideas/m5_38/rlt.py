# rlt.py: products of two valid inequalities on the pair counts N_j = #{ordered (e,f): |e&f|=j}, j=0..5 (N_5=K, sum N_j=K^2).
# If g=sum a_j N_j >= 0 and h=sum b_j N_j >= 0 hold for H then g*h = sum a_i b_j Q_ij >= 0 with Q_ij = N_i N_j = sum of T over ordered 4-types with |e1&e2|=i, |e3&e4|=j.  Boxes l <= c.N <= u give two more forms.
import numpy as np
from fractions import Fraction as Fr
from math import comb
def C(n,k): return comb(n,k) if 0<=k<=n else 0
def forms(v,K,dmin):
    """list of (name, 6 Fractions): valid forms on N for every non-2-colourable H with all pairs covered"""
    one=Fr(1,K*K); G=[(("N",j),[Fr(int(i==j)) for i in range(6)]) for j in range(5)]
    def add(name,q,lin,const): G.append((name,[Fr(q(j))+Fr(const)*one+(Fr(lin) if j==5 else 0) for j in range(6)]))      # sum q(j)N_j + lin*K + const
    k=5*K//v; add(("deg2",k),lambda j:j,-5*(2*k+1),v*k*(k+1)); add(("dd",),lambda j:-j,5*(v+dmin) if False else 0,0) if False else None
    k=20*K//(v*(v-1)); add(("cod2",k),lambda j:j*(j-1),-20*(2*k+1),v*(v-1)*k*(k+1))
    add(("cd",),lambda j:4*j,-20*dmin-5*(v-1),v*(v-1)*dmin)                                     # sum_{x!=y} (cod-1)(deg x-dmin)
    for s in {v//2,(v+1)//2,v//2-1,v//2-2}:
        t=C(v,s); p1=Fr(C(v-5,s-5)+C(v-5,s),t); p2=lambda j,s=s,t=t: Fr(C(v-10+j,s-10+j)+C(v-10+j,s)+(2*C(v-10,s-5) if j==0 else 0),t)
        m=int(K*p1)
        for k in {max(1,m-1),max(1,m),m+1}: add(("cut2",s,k),p2,-(2*k+1)*p1,k*(k+1))
    # order rows: s red, h free, rest blue, no edge placed:  p1' K + N_1*pivot >= 1
    for h in range(1,v-7,1):
        s=(v-h)//2; b=v-h-s; e=Fr(C(s,5)+C(b,5),C(v,5)); pv=Fr(0)
        for t in range(h): pv+=Fr(C(s+t,4)*C(b+h-1-t,4),1)
        pv/=v*C(v-1,4)*C(v-5,4); add(("ord2",s,h),lambda j,pv=pv: pv if j==1 else 0,e,-1)
    # Delsarte: positive semidefinite zonal kernels of the Johnson scheme J(v,5) (eigenspace k): value at intersection j
    for k in range(1,6):
        def q(j,k=k):
            i=5-j; Ek=sum((-1)**r*C(i,r)*C(5-i,k-r)*C(v-5-i,k-r) for r in range(0,k+1)); return Ek
        # Eberlein E_i(k) (eigenvalue of distance-i graph on eigenspace k); kernel value ~ E_i(k)/valency_i
        def z(j,k=k):
            i=5-j; val=C(5,i)*C(v-5,i); return Fr(sum((-1)**r*C(k,r)*C(5-k,i-r)*C(v-5-k,i-r) for r in range(0,i+1)),val)
        add(("dels",k),z,0,0)
    return G
class Rlt:
    def __init__(s,M,boxes=()):
        s.M=M; m,i=M.ot[4]; m=m.astype(int); a=m[:,3]+m[:,7]+m[:,11]+m[:,15]; b=m[:,12:].sum(1); s.Q=np.zeros((6,6,M.N)); np.add.at(s.Q,(a,b,i),1.); K=M.K; one=Fr(1,K*K); s.G=forms(M.v,K,M.dmin)
        for c,l,u in boxes: s.G+=[(("lo",tuple(c),l),[Fr(q)-l*one for q in c]),(("up",tuple(c),u),[u*one-Fr(q) for q in c])]
        s.A=np.array([[float(q) for q in g] for _,g in s.G]); s.rows=[]; s.names=[]; L=np.einsum("pi,ijn->pjn",s.A,s.Q); unit=np.full(6,1/K**2)
        for p in range(len(s.G)):
            for q in range(p,len(s.G)): s.rows.append(L[p].T@s.A[q]); s.names.append(("rlt",s.G[p][0],s.G[q][0]))
            s.rows.append(L[p].T@unit); s.names.append(("rlt",s.G[p][0],"one"))
        R=np.array(s.rows)*M.col; f=np.abs(R).max(1); s.R=R/f[:,None]; s.f=f
if __name__=="__main__":
    import pickle; from l4e import *; import gold
    E,v=gold.toft(); F0=[tuple(sorted(e)) for e in E]
    for seed in (0,1,3):
        F,w=(F0,v) if not seed else gold.split(F0,v,seed); F=[tuple(sorted(e)) for e in F]; K=len(F); M=LP4(w,K); x=gold.Tvec(M,F)/M.col
        N=[0]*6
        for e in F:
            for f in F: N[len(set(e)&set(f))]+=1
        P=Rlt(M,[((0,1,0,0,0,0),N[1]-7,N[1]+9)]); g=P.A@np.array(N,float); val=np.array(P.rows)@(x*M.col); ex=[]
        k=0
        for p in range(len(g)):
            for q in range(p,len(g)): ex.append(g[p]*g[q])
            ex.append(g[p])
        print("real",w,K,"N",N,"forms",len(g),"min form",g.min(),P.G[int(g.argmin())][0],"identity error",np.abs(val-ex).max()/np.abs(ex).max(),"min row",(P.R@x).min())
    for v in (21,22,23,24,25):
        M=LP4(v,41,1); x=np.maximum(pickle.load(open(f"g4/pd_{v}_41.pkl","rb"))["x"],0); P=Rlt(M); val=P.R@x; o=np.argsort(val)[:3]; print(v,"rows",len(val),"negative",(val<-1e-9).sum(),[(f"{val[j]:.1e}",P.names[j][1:]) for j in o])
