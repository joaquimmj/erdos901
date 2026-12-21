# RigE(M,k): same order rows as chaine.ChainE (e0 placed, k points first, 5-k last) with a free base level and a discretisation that is a true upper bound:
# strict cells a<b: product of upper Riemann means of increasing functions (times the decreasing weight: Chebyshev); diagonal cells: upper corners times the exact weight.
import numpy as np
from chaine import ChainE
np.seterr(all="ignore")
class RigE:
    def __init__(s,M,k,G=120,sub=40):
        c=ChainE(M,k,G=2); s.M,s.k,s.G=M,k,G; s.Cj,s.S1,s.S2,s.dA,s.dF,s.dd=c.Cj,c.S1,c.S2,c.dA,c.dF,c.dd; s.h=h=1/G; lo=np.arange(G)*h; s.lo=lo; s.mid=lo+h/2
        a,b=[x.ravel() for x in np.meshgrid(np.arange(G),np.arange(G),indexing="ij")]; ok=a<=b; s.a,s.b=a,b=a[ok],b[ok]; s.st=a<b
        x=lo[:,None]+h*(np.arange(sub)+1)/sub; x[-1]=np.minimum(x[-1],1-1e-15); top=x[:,-1:]; s.lam=lambda t,m: -np.log1p(-t**m)
        def tab(x): L=np.stack([0*x[:,0]]+[s.lam(x,m).mean(1) for m in (1,2,3,4)]); L[:,-1]=np.inf; D={(m,m0):np.r_[np.log((1-x**m0)/(1-x**m)).mean(1)[:-1],np.inf] for m0 in (1,2,3,4) for m in range(1,m0+1)}; return dict(L=L,q=np.stack([(x**m).mean(1) for m in range(5)]),D=D)
        s.me,s.to=tab(x),tab(top); s.L0=np.stack([0*lo]+[s.lam(lo,m) for m in (1,2,3,4)]); s.Lt=np.r_[s.lam(top[:-1,0],1),np.inf]
        s.w=[]                                                                    # (5-j)(4-j) * int of (1-t2)^(3-j) over {t1 in a, t2 in b, t1<t2}
        for j in range(4):
            p=4-j; f0=((1-lo)**p-(1-lo-h)**p)/p
            u=np.polynomial.legendre.leggauss(6); t=lo[:,None]+h*(u[0]+1)/2; g0=((t-lo[:,None])*(1-t)**(p-1)*u[1]).sum(1)*h/2; s.w.append((5-j)*(4-j)*np.where(s.st,h*f0[b],g0[b]))   # Gauss rule is exact here (degree<=4)
            assert abs(s.w[-1].sum()-1)<1e-9
    def row(s,T):
        K,N,G,h=s.M.K,s.M.N,s.G,s.h; a,b,st=s.a,s.b,s.st; cj=s.Cj@T; S1=s.S1@T; S2=s.S2@T; F=np.zeros(G); parts=[]; mid=s.mid; lm=np.stack([0*mid]+[s.lam(mid,m) for m in (1,2,3,4)])
        pk=lambda f,g,i: np.where(st,f[i],g[i]); tan=lambda L: (1-np.exp(-L)*(1+L),np.exp(-L)); r=np.zeros(N)
        for j in range(5):
            if cj[j]<1e-9: continue
            n=S1[j]/(cj[j]*(5-j)); L=sum(lm[4-i]*n[i] for i in range(4)); A0,k0=tan(L); f5=1/(5-j)
            if j==4: B=np.stack([k0*s.me["L"][4-i] for i in range(4)]+[1-A0]); A0[-1]=1; B[:,-1]=0; val=h*(cj[4]*A0+(B*S1[4][:,None]).sum(0)); F+=val; parts.append((j,A0,B)); continue
            A,kp=A0[a],k0[a]; B=np.stack([kp*pk(s.me["L"][4-i],s.to["L"][4-i],a) for i in range(4)]+[1-A]); q=np.stack([pk(s.me["q"][4-i],s.to["q"][4-i],a) for i in range(5)])
            w1=np.stack([mid**(4-i) for i in range(5)]); c=np.einsum("ap,abs->bsp",w1,S2[j])/((w1*S1[j][:,None]).sum(0)*(4-j)+1e-30)       # mean class (depends on the cell of t1; only a tangent point)
            L=np.zeros(len(a))
            for x in range(5):
                for z in range(5):
                    if 4-x-z>0: L+=lm[4-x-z][b]*c[x,z][a]
            al,k2=tan(L); nq=(cj[j]*A+(B*S1[j][:,None]).sum(0)*f5)/cj[j]; bas=np.zeros((5,len(a))); exc=np.zeros((5,5,len(a)))
            for x in range(5):
                Cb=S2[j][:,x].sum(); best=np.full(len(a),np.inf); wz=np.einsum("ap,az->zp",q,S2[j][:,x])
                for z0 in list(range(4-x))+["cap","zero"]:
                    if z0=="cap": bs=k2*np.maximum(1+L,s.Lt[b]); ex=np.zeros((5,len(a)))
                    elif z0=="zero": bs=np.zeros(len(a)); ex=np.stack([k2*(pk(s.me["L"][4-x-z],s.to["L"][4-x-z],b) if 4-x-z>0 else 1+L) for z in range(5)])
                    else:
                        m0=4-x-z0; bs=k2*pk(s.me["L"][m0],s.to["L"][m0],b); ex=np.stack([k2*(np.zeros(len(a)) if z<=z0 else pk(s.me["D"][4-x-z,m0],s.to["D"][4-x-z,m0],b) if 4-x-z>0 else np.maximum(1+L-s.L0[m0][b],0)) for z in range(5)])
                    cost=nq*bs*Cb+(np.where(wz>0,wz[:,None] if wz.ndim==1 else wz,0)*np.where(np.isfinite(ex),ex,1e30)).sum(0); cost=np.where(np.isfinite(cost),cost,1e30); g=cost<best; best[g]=cost[g]; bas[x][g]=bs[g]; exc[x][:,g]=ex[:,g]
            f20=f5/(4-j); C=[(np.ones(len(a)),0*B,None),(A,B*f5,None)]
            xs1=(B*al+A*bas)*f5; xs2=(B[:,None,None]*bas[None,:,None]+q[:,None,None]*exc[None])*f20
            V0=cj[j]*np.ones(len(a)); V1=cj[j]*A+(B*S1[j][:,None]).sum(0)*f5; V2=cj[j]*A*al+(xs1*S1[j][:,None]).sum(0)+np.einsum("abzp,abz->p",xs2,S2[j]); vv=np.stack([V0,V1,V2]); vv=np.where(np.isfinite(vv),vv,np.inf); ar=vv.argmin(0); F+=np.bincount(a,vv.min(0)*s.w[j],G); parts.append((j,ar,A,B*f5,A*al,xs1,xs2))
        nv=K*(s.M.v-5); da,df,dd=s.dA@T,s.dF@T,s.dd@T; Lx=sum(lm[4-i]*da[i] for i in range(4))/nv; Ly=sum(lm[4-i][::-1]*df[i] for i in range(4))/nv; (XA,kx),(YA,ky)=tan(Lx),tan(Ly)
        XB=np.stack([kx*s.me["L"][4-i] for i in range(4)]+[1-XA]); YB=np.stack([ky*s.me["L"][4-i][::-1] for i in range(4)]+[1-YA]); V=(nv*XA*YA+(XB*da[:,None]).sum(0)*YA+(YB*df[:,None]).sum(0)*XA+np.einsum("ap,jp,aj->p",XB,YB,dd))*h; V=np.where(np.isfinite(V),V,np.inf)
        u=V<F; keep=~u[a]; r[s.M.one]+=((s.M.v-5)*XA*YA)[u].sum()*h; r+=((XB*YA)[:,u].sum(1)*h)@s.dA+((YB*XA)[:,u].sum(1)*h)@s.dF+np.einsum("aj,ajn->n",(XB[:,None]*YB[None])[:,:,u].sum(2)*h,s.dd)
        for p in parts:
            j=p[0]
            if j==4: r+=p[1][~u].sum()*h*s.Cj[4]+(p[2][:,~u].sum(1)*h)@s.S1[4]; continue
            _,ar,A,B5,xc,xs1,xs2=p; w=s.w[j]; g=keep&(ar==0); r+=w[g].sum()*s.Cj[j]; g=keep&(ar==1); r+=(A*w)[g].sum()*s.Cj[j]+(B5*w)[:,g].sum(1)@s.S1[j]
            g=keep&(ar==2); r+=(xc*w)[g].sum()*s.Cj[j]+(xs1*w)[:,g].sum(1)@s.S1[j]+np.einsum("abz,abzn->n",(xs2*w)[...,g].sum(3),s.S2[j])
        r[s.M.one]-=1; return np.where(u,V,F).sum()/K,r
if __name__=="__main__":
    import sys,pickle,time; from l4c import *; from trip import Trip
    v,K=int(sys.argv[1]),int(sys.argv[2]); M=LP4(v,K); P=pickle.load(open(f"g4/pk_{v}_{K}.pkl","rb")); T=[t[1] for t in P["tags"] if not isinstance(t,str)][-1]
    print("trip",[round(Trip(M,G).row(T)[0],4) for G in (40,60,80)])
    for k in (1,2,3,4):
        o=[f"midpoint {ChainE(M,k).row(T)[0]:.4f}"]
        for G in (40,80,120): t=time.time(); R=RigE(M,k,G); x,r=R.row(T); o.append(f"G={G}: {x:.4f} check {r@T/K+1:.4f} [{time.time()-t:.1f}s]")
        print(f"k={k}",*o,flush=True)
