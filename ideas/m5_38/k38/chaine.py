# ChainE(M,k): order rows with one edge e0 placed: k random points of e0 at time 0, the other 5-k at time 1, all other vertices iid uniform.
# sum over e0 of (E[#blue f, first two free points of f forced] - 1) >= 0, linearised by tangents; lives on 4-types (e0,f,e1,e2).
import numpy as np
from math import comb
np.seterr(all="ignore")
class ChainE:
    def __init__(s,M,k,G=40):
        s.M,s.k,s.G=M,k,G; N=M.N; K=M.K; v=M.v; c5=comb(5,k); s.g=g=(np.arange(G)+.5)/G
        a,b=np.meshgrid(np.arange(G),np.arange(G),indexing="ij"); ok=a<=b; s.a,s.b=a[ok],b[ok]; s.t1,s.t2=g[s.a],g[s.b]; s.dw=np.where(s.a==s.b,.5,1.)/G**2
        # functionals as vectors on 4-types.  masks: bit0 e0, bit1 f, bit2 e1, bit3 e2
        s.Cj=np.zeros((5,N)); s.S1=np.zeros((5,5,N)); s.S2=np.zeros((4,5,5,5,N)); s.dA=np.zeros((5,N)); s.dF=np.zeros((5,N)); s.dd=np.zeros((5,5,N)); cb=lambda n,r: comb(n,r) if 0<=r<=n else 0
        for m,i in zip(*M.ot[2]):
            j=int(m[3]); 
            if j<5: s.Cj[j,i]+=cb(5-j,k)/c5; s.dA[j,i]+=(5-j)*cb(5-j,k-j)/c5; s.dF[j,i]+=(5-j)*cb(5-j,k)/c5
        for m,i in zip(*M.ot[3]):           # (e0,f,e1)
            j,a=int(m[3]),int(m[5])
            if m[7]==0:
                p=cb(5-j-a,k-a)/c5
                if m[6]==1 and j<5 and a<5: s.S1[j,a,i]+=p
                if a<5 and j<5: s.dd[a,j,i]+=int(m[6])*p
        for m,i in zip(*M.ot[4]):           # (e0,f,e1,e2): e1&f={y1}, e2&f={y2}, distinct, outside e0, nothing of e1,e2 in f&e0
            if m[7] or m[11] or m[15] or m[14] or m[6]!=1 or m[10]!=1: continue
            j=int(m[3]); a=int(m[5]+m[13]); b=int(m[9]+m[13]); u=int(m[5]+m[9]+m[13]); q=int(m[12])
            if j<=3 and a<5 and b<5 and q<5: s.S2[j,a,b,q,i]+=cb(5-j-u,k-u)/c5
    def row(s,T):
        K,N,G=s.M.K,s.M.N,s.G; t1,t2=s.t1,s.t2; cj=s.Cj@T; S1=s.S1@T; S2=s.S2@T; tot=np.zeros(G); parts=[]
        def first(t,j):        # tangent of 1-prod(1-t^(4-a))^{n_a} at the mean class
            n=S1[j]/max(cj[j]*(5-j),1e-12); l=np.stack([-np.log1p(-t**(4-a)) for a in range(4)]); e=np.exp(-(l*n[:4,None]).sum(0)); B=np.zeros((5,len(t))); B[:4]=l*e; A=1-e-(B[:4]*n[:4,None]).sum(0); B[4]=1-A; return A,B
        for j in range(5):
            if cj[j]<1e-9: continue
            if j==4:
                A,B=first(s.g,4); val=(cj[4]*A+(B*S1[4][:,None]).sum(0))/G; tot+=val; parts.append((j,A,B,None)); continue
            A,B=first(t1,j); q=np.stack([t1**(4-a) for a in range(5)]); w1=(q*S1[j][:,None]).sum(0)*(4-j)+1e-30; c=np.einsum("ap,abs->bsp",q,S2[j])/w1
            ex=np.zeros(len(t2)); lam=np.zeros((5,5,len(t2))); sure=np.zeros((5,5),bool)
            for b in range(5):
                for z in range(5):
                    if 4-b-z>0: lam[b,z]=-np.log1p(-t2**(4-b-z)); ex+=lam[b,z]*c[b,z]
                    else: sure[b,z]=True
            ex=np.exp(-ex); be=lam*ex; al=1-ex-(be*c).sum((0,1)); be[sure]=1-al
            be=np.where(np.isfinite(be),be,1e9); Q0=np.maximum(A+(B*S1[j][:,None]).sum(0)/max(cj[j]*(5-j),1e-12),0); Cb=S2[j].sum((0,2)); bas=np.zeros((5,len(t2)))      # base level per b: any beta>=0 is valid, b<=beta+(b-beta)^+
            for bb in range(5):
                cand=np.concatenate([np.zeros((1,len(t2))),be[bb]]); cost=np.stack([Q0*x*Cb[bb]+np.einsum("ap,az,zp->p",q,S2[j][:,bb],np.maximum(be[bb]-x,0)) for x in cand]); bas[bb]=np.take_along_axis(cand,cost.argmin(0)[None],0)[0]
            dens=(5-j)*(4-j)*(1-t2)**(3-j)*s.dw; f5=1/(5-j); f20=1/((5-j)*(4-j))
            k1=(cj[j]*np.ones_like(A),None); F0=cj[j]*np.ones_like(A); F1=cj[j]*A+(B*S1[j][:,None]).sum(0)*f5
            xc=A*al; xs1=(B*al+A*bas)*f5; xs2=np.zeros((5,5,5,len(t1)))
            for a in range(5):
                for b in range(5): xs2[a,b]=(B[a]*bas[b]+q[a]*np.maximum(be[b]-bas[b],0))*f20
            F2=cj[j]*xc+(xs1*S1[j][:,None]).sum(0)+np.einsum("absp,abs->p",xs2,S2[j]); st=np.stack([F0,F1,F2]); ar=st.argmin(0); tot+=np.bincount(s.a,st.min(0)*dens,G); parts.append((j,A,B,(ar,dens,xc,xs1,xs2,f5)))
        t=s.g; nv=K*(s.M.v-5); da,df,dd=s.dA@T,s.dF@T,s.dd@T     # V: critical vertices outside e0
        la=np.stack([-np.log1p(-t**(4-a)) for a in range(4)]); lf=np.stack([-np.log1p(-(1-t)**(4-a)) for a in range(4)]); e=np.exp(-(la*da[:4,None]).sum(0)/nv); XB=np.zeros((5,G)); XB[:4]=la*e; XA=1-e-(XB[:4]*da[:4,None]).sum(0)/nv; XB[4]=1-XA
        e=np.exp(-(lf*df[:4,None]).sum(0)/nv); YB=np.zeros((5,G)); YB[:4]=lf*e; YA=1-e-(YB[:4]*df[:4,None]).sum(0)/nv; YB[4]=1-YA
        V=(nv*XA*YA+(XB*da[:,None]).sum(0)*YA+(YB*df[:,None]).sum(0)*XA+np.einsum("ap,jp,aj->p",XB,YB,dd))/G; use=V<tot; value=np.where(use,V,tot).sum()/K; keep=~use[s.a]
        row=np.zeros(N); u=use
        row[s.M.one]+=((s.M.v-5)*XA*YA)[u].sum()/G; row+=((XB*YA)[:,u].sum(1)/G)@s.dA+((YB*XA)[:,u].sum(1)/G)@s.dF+np.einsum("aj,ajn->n",(XB[:,None]*YB[None])[:,:,u].sum(2)/G,s.dd)
        for j,A,B,z in parts:
            if z is None: k=~use; row+=A[k].sum()/G*s.Cj[4]+(B[:,k].sum(1)/G)@s.S1[4]; continue
            ar,dens,xc,xs1,xs2,f5=z
            p=keep&(ar==0); row+=dens[p].sum()*s.Cj[j]
            p=keep&(ar==1); row+=(A*dens)[p].sum()*s.Cj[j]+((B*dens)[:,p].sum(1)*f5)@s.S1[j]
            p=keep&(ar==2); row+=(xc*dens)[p].sum()*s.Cj[j]+(xs1*dens)[:,p].sum(1)@s.S1[j]+np.einsum("abs,absn->n",(xs2*dens)[...,p].sum(3),s.S2[j])
        row[s.M.one]-=1; return value,row     # sum over e0: E - 1 ; value = average over e0
