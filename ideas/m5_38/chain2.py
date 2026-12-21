# chain2.py v K [G]: LP rows (cuts, pairs, one edge placed) + concave chain rows for the fully blue edge f. iid uniform times, grid G.
# In every order: some f whose two earliest points y1,y2 (times t1<t2) are last in e1,e2 with e_i&f={y_i}.
# kinds per time cell:  V: critical vertex counted by vertex ; 1 ; Q1 (one condition) ; C (two conditions)
import sys, numpy as np
from orders import *
class Chain:
    def __init__(s,M,K,G=60):
        s.M,s.K=M,K; s.i1=M.Nv(1); s.S=[M.id.get(can((0,1,1,q)),-1) for q in range(5)]
        s.g=g=(np.arange(G)+.5)/G; s.G=G; a,b=np.meshgrid(np.arange(G),np.arange(G),indexing="ij"); ok=a<=b
        s.a,s.b=a[ok],b[ok]; s.t1,s.t2=g[s.a],g[s.b]; s.w=20*(1-s.t2)**3/G**2*np.where(s.a==s.b,.5,1.)
    def row(s,T):
        """returns (value, row, const): E[#...] <= const + row.T for every hypergraph, value = its value at T"""
        K,v,N=s.K,s.M.v,s.M.N; N1=T[s.i1]; n0=max(N1/(5*K),1e-9); S=np.array([T[i] if i>=0 else 0. for i in s.S]); cb=S/max(4*N1,1e-9)
        t1,t2=s.t1,s.t2; q1=t1**4; l1=np.log1p(-q1); A1=1-np.exp(n0*l1); B1=-l1*np.exp(n0*l1); A1=A1-B1*n0          # Q1(n)<=A1+B1 n
        lam=np.stack([-np.log1p(-t2**(4-q)) for q in range(4)]); ex=np.exp(-(lam*cb[:4,None]).sum(0)); be=lam*ex; al=1-ex-(be*cb[:4,None]).sum(0); b4=1-al
        # value of kind C at T : coefficients of 1, N1, S_q   (sum over f of the average over ordered (y,z))
        cC=np.zeros((7,len(t1))); cC[0]=K*A1*al; cC[1]=(B1*al+A1*be[0])/5; cC[2]=B1*be[0]/20
        for q in range(1,4): cC[2+q]=B1*be[0]/20+q1*(be[q]-be[0])/20
        cC[6]=B1*be[0]/20+q1*np.maximum(b4-be[0],0)/20
        c1=np.zeros_like(cC); c1[0]=K*A1; c1[1]=B1/5; c0=np.zeros_like(cC); c0[0]=K
        st=np.r_[1.,N1,S]; al3=np.stack([c0,c1,cC]); val=np.tensordot(st,al3,axes=(0,1)); ar=val.argmin(0); cf=al3[ar,:,np.arange(len(t1))]*s.w[:,None]; vf=val.min(0)*s.w
        byt=np.bincount(s.a,vf,s.G)
        # kind V at time t: sum_x (A+B d)(A'+B' d), tangents at the mean degree
        t=s.g; d0=5*K/v; L=np.log1p(-t**4); R=np.log1p(-(1-t)**4); X=1-np.exp(d0*L); Bx=-L*np.exp(d0*L); Ax=X-Bx*d0; Y=1-np.exp(d0*R); By=-R*np.exp(d0*R); Ay=Y-By*d0
        D2=np.zeros(N); 
        for i in range(s.M.i0,6): D2[s.M.Nv(i)]+=i
        k0=(v*Ax*Ay+5*K*(Ax*By+Ay*Bx))/s.G; k2=Bx*By/s.G; vv=k0+k2*(D2@T); useV=vv<byt; keep=~useV[s.a]
        co=cf[keep].sum(0); row=np.zeros(N); row[s.i1]+=co[1]
        for q in range(5):
            if s.S[q]>=0: row[s.S[q]]+=co[2+q]
        row+=k2[useV].sum()*D2; const=co[0]+k0[useV].sum(); return const+row@T,row,const,(useV.sum(),np.bincount(ar[keep],minlength=3).tolist())
if __name__=="__main__":
    v,K=int(sys.argv[1]),int(sys.argv[2]); M=LP(5,v,0,True); C=Chain(M,K); V=tables(M); L=Primal(M,K); n=0
    while True:
        z,T=L.solve()
        if z>1e-7: print(f"v={v} K={K} EXCLUDED (float) after {n} rounds, slack {z:.2e}"); break
        x,row,c,kd=C.row(T); val,r2,P,ch=worst(M,V,T,K)
        if n<3 or n%25==0: print(f"  v={v} K={K} it={n} chain={x:.4f} E[#crit]={val:.4f} kinds={kd}",flush=True)
        if x>1-1e-6 and val>1-1e-6: print(f"v={v} K={K} NOT excluded: chain {x:.4f} crit {val:.4f} after {n} rounds; N1={T[C.i1]:.0f} S={[round(T[i]) for i in C.S]}"); break
        if x<1-1e-6: L.add(row,c-1)
        if val<1-1e-6: L.add(r2,-K)
        n+=1
