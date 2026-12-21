# Trip(M): order row for the uniform random order (k=0, no edge placed) using the first THREE forced vertices of the all-red edge f.
# Lives on ordered 4-types (f,e1,e2,e3), e_i & f = {y_i}.  Discretisation is an upper bound (not a midpoint rule): see proof in the final report.
import numpy as np
np.seterr(all="ignore")
class Trip:
    def __init__(s,M,G=40,sub=50):
        s.M,s.G,s.only=M,G,0; N=M.N; s.h=h=1/G; s.N1=np.zeros(N); s.S=np.zeros((5,N)); s.S3=np.zeros((5,5,N)); s.D2=np.zeros(N)
        for m,i in zip(*M.ot[2]): s.N1[i]+=m[3]==1; s.D2[i]+=m[3]
        for m,i in zip(*M.ot[3]):
            if m[7]==0 and m[3]==1 and m[5]==1: s.S[m[6],i]+=1
        for m,i in zip(*M.ot[4]):
            if m[15]==m[7]==m[11]==m[13]==0 and m[3]==m[5]==m[9]==1: s.S3[m[6]+m[14],m[10]+m[12]+m[14],i]+=1
        a,b,c=[x.ravel() for x in np.meshgrid(*[np.arange(G)]*3,indexing="ij")]; ok=(a<=b)&(b<=c); s.a,s.b,s.c=a,b,c=a[ok],b[ok],c[ok]
        lo=np.arange(G)*h; I=lambda k: ((lo+h)**(k+1)-lo**(k+1))/(k+1)           # integrals of t^k over a cell
        w0=I(0)-2*I(1)+I(2); w1=(I(1)-2*I(2)+I(3))-lo*w0; w2=(I(2)-2*I(3)+I(4))-2*lo*(I(1)-2*I(2)+I(3))+lo**2*w0     # int (t-lo)^j (1-t)^2
        s.W=np.where(b<c,np.where(a<b,h*h,h*h/2)*w0[c],np.where(a<b,h*w1[c],w2[c]/2)); assert abs(60*s.W.sum()-1)<1e-9
        x=lo[:,None]+h*(np.arange(sub)+1)/sub; lam=lambda t,k: -np.log1p(-t**k); d=lambda t,z,z0: np.log((1-t**(4-z0))/(1-t**(4-z))) if z0<z<4 else 0*t; s.mid=lo+h/2; R=range(4)
        x[-1]=np.minimum(x[-1],1-1e-15); top=x[:,-1:]                             # upper Riemann sums of increasing functions
        def tabs(x):
            D=dict(lam=np.stack([lam(x,4-z).mean(1) for z in R]),q=np.stack([(x**(4-z)).mean(1) for z in range(5)]),d=np.stack([[d(x,z,z0).mean(1) for z in R] for z0 in R])); D["lam"][:,-1]=np.inf; D["d"][...,-1]=np.inf; return D
        s.me,s.to=tabs(x),tabs(top); s.lo=np.stack([lam(lo,4-z) for z in R])
    def row(s,T):
        M,K,v,h=s.M,s.M.K,s.M.v,s.h; a,b,c=s.a,s.b,s.c; N1=s.N1@T; S=s.S@T; S3=s.S3@T; D2=s.D2@T; n0=max(N1/(5*K),1e-9); t=s.mid; lm=np.stack([-np.log1p(-t**(4-z)) for z in range(4)])
        tan=lambda L: (1-np.exp(-L)*(1+L),np.exp(-L)); L1=lm[0]*n0; L2=(lm*(S[:4]/max(4*N1,1e-9))[:,None]).sum(0); w=(.85*t)[None]**-np.arange(5)[:,None]
        L3=(lm*(np.einsum("zu,zc->uc",S3,w)/np.maximum(3*np.einsum("z,zc->c",S,w),1e-9))[:4]).sum(0)
        A1,k1=tan(L1); A2,k2=tan(L2); A3,k3=tan(L3); pk=lambda ok,X,i: np.where(ok,s.me[X][...,i],s.to[X][...,i])
        # lam_{4-z}-lam_{4-z0} (z0<z<4) is increasing; (1+L-lam_{4-z0})^+ is decreasing: use the lower corner
        A1,k1,A2,k2,A3,k3,l2,l3=A1[a],k1[a],A2[b],k2[b],A3[c],k3[c],L2[b],L3[c]; i1=a<b; i3=b<c; i2=i1&i3    # a factor uses its cell mean only when alone in its cell
        B1=k1*pk(i1,"lam",a)[0]; q1=pk(i1,"q",a)[0]; q2=pk(i2,"q",b); W=s.W; n=len(W)
        be2=k2*pk(i2,"lam",b); ex2=[np.concatenate([k2*pk(i2,"d",b)[z0],k2*np.maximum(1+l2-s.lo[z0][b],0)[None]]) for z0 in range(4)]
        be3=k3*pk(i3,"lam",c); ex3=[np.concatenate([k3*pk(i3,"d",c)[u0],k3*np.maximum(1+l3-s.lo[u0][c],0)[None]]) for u0 in range(4)]
        best=np.full(n,np.inf); kind=np.zeros(n,int); D=[np.zeros(n),np.zeros(n),np.zeros((5,n)),np.zeros((5,5,n))]
        def offer(kd,c0,c1,cs=0,c3=0):      # keep the cheapest kind in every cell (coefficients of K, N1, S_z, S3_zu)
            if kd<s.only and kd: return               # s.only=3: test mode, three-condition kind wherever it is finite
            val=c0*K+c1*N1+(np.einsum("zn,z->n",cs,S) if np.ndim(cs) else 0)+(np.einsum("zun,zu->n",c3,S3) if np.ndim(c3) else 0); g=np.isfinite(val)&(val<best); best[g]=val[g]; kind[g]=kd
            for x,y in zip(D,(c0,c1,cs,c3)): x[...,g]=y[...,g] if np.ndim(y) else y
        s.only or offer(0,60*np.ones(n),0); offer(1,60*A1,12*B1)
        for z0 in range(4):
            p0=60*A1*A2; p1=12*(B1*A2+A1*be2[z0]); ps=3*(B1*be2[z0]+q1*ex2[z0]); offer(2,p0,p1,ps)
            for u0 in range(4):
                B3=be3[u0]; offer(3,A3*p0,A3*p1+12*B3*A1*A2,A3*ps+3*B3*(B1*A2+A1*be2[z0]),(B3*(B1*be2[z0]+q1*ex2[z0]))[:,None]+q1*q2[:,None]*ex3[u0][None])
        o,s.only=s.only,0
        if o: g0=~np.isfinite(best); D[0][g0]=60; best[g0]=60*K
        s.only=o; F=np.bincount(a,best*W,s.G)
        d0=5*K/v; Lx=lm[0]*d0; Ly=Lx[::-1]; (Ax,kx),(Ay,ky)=tan(Lx),tan(Ly); Bx=kx*s.me["lam"][0]; By=ky*s.me["lam"][0][::-1]
        V=h*(v*Ax*Ay+5*K*(Ax*By+Ay*Bx)+Bx*By*D2); V=np.where(np.isfinite(V),V,np.inf); use=(V<F)&(not s.only); keep=~use[a]
        r=np.zeros(M.N); r[M.one]+=h*(v*Ax*Ay+5*K*(Ax*By+Ay*Bx))[use].sum()/K; r+=h*(Bx*By)[use].sum()*s.D2
        p=keep; r[M.one]+=(D[0]*W)[p].sum(); r+=(D[1]*W)[p].sum()*s.N1+(D[2]*W)[:,p].sum(1)@s.S+np.einsum("zu,zun->n",(D[3]*W)[...,p].sum(2),s.S3)
        tot=np.where(use,V,F).sum(); r[M.one]-=1/K; s.info=(int(use.sum()),np.bincount(kind[keep],minlength=4).tolist(),round(V[use].sum(),3),[round(float((best*W)[keep&(kind==k)].sum()),3) for k in range(4)]); return tot,r
def trow(M,C,T): x,r=C.row(T); r=r*M.col; return x,r/np.abs(r).max()
if __name__=="__main__":
    import sys,pickle,time; from l4c import *
    v,K=int(sys.argv[1]),int(sys.argv[2]); M=LP4(v,K); m3=M3(M); P=pickle.load(open(f"g4/pe_{v}_{K}.pkl","rb")); T=[t[1] for t in P["tags"]][-1]
    C=chain2.Chain(m3,K); print("chain (two forced)",round(C.row(T)[0],4))
    for G in (20,40,60):
        t=time.time(); X=Trip(M,G); x,r=X.row(T); print(f"v={v} K={K} G={G} three forced: {x:.4f} check {r@T+1:.4f} info {X.info} [{time.time()-t:.1f}s]",flush=True)
    S=X.S@T; S3=X.S3@T; print("N1",X.N1@T,"S_z profile",np.round(S/S.sum(),3)," S3 z,u\n",np.round(S3/S3.sum(),3)," e3 per triple",S3.sum()/(3*S.sum()),S.sum()/(4*(X.N1@T)),X.N1@T/(5*K))
