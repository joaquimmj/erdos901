# rig.py: order rows of SPEC.md section 4 in their rigorous form (upper endpoints, exact weights, tangent points L), float evaluation, all k=0..4
import numpy as np
from chaine import ChainE
np.seterr(all="ignore")
class Ord:
    def __init__(s,M,k,G=100):
        s.M,s.k,s.G=M,k,G; N=M.N; s.J=range(5) if k else range(1)
        if k: C=ChainE(M,k,4); s.Cj,s.S1,s.S2,s.dA,s.dF,s.dd=C.Cj,C.S1,C.S2,C.dA,C.dF,C.dd; s.nx=M.v-5; s.unit=1.
        else:
            s.Cj=np.zeros((5,N)); s.S1=np.zeros((5,5,N)); s.S2=np.zeros((4,5,5,5,N)); s.dA=np.zeros((5,N)); s.dF=np.zeros((5,N)); s.dd=np.zeros((5,5,N)); s.Cj[0,M.one]=1; s.dA[0,M.one]=s.dF[0,M.one]=5; s.nx=M.v; s.unit=1./M.K
            for m,i in zip(*M.ot[2]): s.dd[0,0,i]+=int(m[3]); s.S1[0,0,i]+=m[3]==1
            for m,i in zip(*M.ot[3]):
                if m[3]==1 and m[5]==1 and m[7]==0: s.S2[0,0,0,int(m[6]),i]+=1
        a,b=np.meshgrid(np.arange(G),np.arange(G),indexing="ij"); ok=a<=b; s.a,s.b=a[ok],b[ok]; s.u=(np.arange(G)+1)/G; h=1/G; s0=1-s.a*h; s1=np.where(s.a==G-1,0,1-(s.a+1)*h); r0=1-s.b*h; r1=np.where(s.b==G-1,0,1-(s.b+1)*h); s.W=[]
        for j in range(4): e=4-j; s.W.append(np.where(s.a==s.b,(s0*s0**e/e-s0**(e+1)/(e+1))-(s0*s1**e/e-s1**(e+1)/(e+1)),h*(r0**e-r1**e)/e))
        s.lam=np.stack([-np.log1p(-s.u**(4-i)) for i in range(4)]); s.lamY=np.stack([-np.log1p(-(1-np.arange(G)/G)**(4-i)) for i in range(4)])  # inf where p=1
    def tan(s,L,lam):          # A, B_i (i=0..4) from tangent points L
        k=np.exp(-L); A=1-k*(1+L); B=np.empty((5,len(L))); B[:4]=np.where(np.isfinite(lam),k*np.where(np.isfinite(lam),lam,0),1-A); B[4]=1-A; return A,B
    def par2(s,j,L2):          # A2, b[i2,z] per t2 cell
        k=np.exp(-L2); A=1-k*(1+L2); b=np.empty((5,5,s.G))
        for i in range(5):
            for z in range(5): p=4-i-z; b[i,z]=np.where(np.isfinite(s.lam[4-p]),k*np.where(np.isfinite(s.lam[4-p]),s.lam[4-p],0),1-A) if p>0 else 1-A
        return A,np.maximum(b,b[:,:1])
    def cells(s,j,P):          # per cell coefficients of (Cj, S1[a], S2[a,b,z]) for the three kinds
        A,B=s.tan(P["L1"][j],s.lam); A=A[s.a]; B=B[:,s.a]; A2,b2=s.par2(j,P["L2"][j]); A2=A2[s.b]; b2=b2[:,:,s.b]; q=np.stack([s.u[s.a]**(4-i) for i in range(5)]); W=s.W[j]; f=(5-j)*(4-j); g=4-j
        c=[(f*W,None,None),(f*W*A,g*W*B,None),(f*W*A*A2,g*W*(B*A2+A*b2[:,0]),W*(B[:,None,None]*b2[None,:,:1]+q[:,None,None]*(b2-b2[:,:1])[None]))]; return c
    def params(s,T):
        G=s.G; cj=s.Cj@T; S1=s.S1@T; S2=s.S2@T; P=dict(k=s.k,G=G,L1=[],L2=[],kind=[]); rd=lambda x: np.round(np.clip(x,0,40),4); F=np.zeros(G); fin=np.where(np.isfinite(s.lam),s.lam,40)
        for j in s.J:
            n=S1[j]/max(cj[j]*(5-j),1e-12); P["L1"].append(rd((fin*n[:4,None]).sum(0)))
            if j==4: A,B=s.tan(P["L1"][4],s.lam); F+=(cj[4]*A+(B*S1[4][:,None]).sum(0))/G; continue
            t1=s.u[s.a]; q=np.stack([t1**(4-i) for i in range(5)]); w1=(q*S1[j][:,None]).sum(0)*(4-j)+1e-30; c=np.einsum("ap,abz->bzp",q,S2[j])/w1; L=np.zeros(len(t1))
            for b in range(5):
                for z in range(5):
                    if 4-b-z>0: L+=fin[b+z][s.b]*c[b,z]
            w=s.W[j]*w1; P["L2"].append(rd(np.bincount(s.b,w*L,G)/np.maximum(np.bincount(s.b,w,G),1e-300)))
            cc=s.cells(j,P); val=np.stack([x*cj[j]+(0 if y is None else (y*S1[j][:,None]).sum(0))+(0 if z is None else np.einsum("abzp,abz->p",z,S2[j])) for x,y,z in cc]); ar=val.argmin(0); P["kind"].append(ar); F+=np.bincount(s.a,val.min(0),G)
        nv=s.nx*T[s.M.one]*s.unit; da,df,dd=s.dA@T,s.dF@T,s.dd@T; P["LX"]=rd((fin*da[:4,None]).sum(0)/nv); P["LY"]=rd((np.where(np.isfinite(s.lamY),s.lamY,40)*df[:4,None]).sum(0)/nv); XA,XB=s.tan(P["LX"],s.lam); YA,YB=s.tan(P["LY"],s.lamY)
        V=(nv*XA*YA+(XB*da[:,None]).sum(0)*YA+(YB*df[:,None]).sum(0)*XA+np.einsum("ap,jp,aj->p",XB,YB,dd))/G; P["useV"]=V<F; return P
    def row(s,P):              # row on 4-types:  row.T >= 0
        G=s.G; r=np.zeros(s.M.N); uV=np.asarray(P["useV"],bool); keep=~uV[s.a]
        for j in s.J:
            if j==4: A,B=s.tan(P["L1"][4],s.lam); r+=A[~uV].sum()/G*s.Cj[4]+(B[:,~uV].sum(1)/G)@s.S1[4]; continue
            for kd,(x,y,z) in enumerate(s.cells(j,P)):
                p=keep&(P["kind"][j]==kd); r+=x[p].sum()*s.Cj[j]
                if y is not None: r+=y[:,p].sum(1)@s.S1[j]
                if z is not None: r+=np.einsum("abz,abzn->n",z[...,p].sum(3),s.S2[j])
        XA,XB=s.tan(P["LX"],s.lam); YA,YB=s.tan(P["LY"],s.lamY); r[s.M.one]+=s.unit*s.nx*(XA*YA)[uV].sum()/G; r+=((XB*YA)[:,uV].sum(1)/G)@s.dA+((YB*XA)[:,uV].sum(1)/G)@s.dF+np.einsum("aj,ajn->n",np.einsum("ap,jp->aj",XB[:,uV],YB[:,uV])/G,s.dd)
        r[s.M.one]-=s.unit; return r
if __name__=="__main__":   # loss due to the rigorous discretisation, and value on a real non-2-colourable hypergraph
    import sys,time; from l4e import *; import gold
    E,v=gold.toft(); M=LP4(v,51); T=gold.Tvec(M,[tuple(sorted(e)) for e in E])
    for G in (40,100,200):
        t=time.time(); o=[]
        for k in range(5): O=Ord(M,k,G); P=O.params(T); o.append((O.row(P)@T)/(51 if k else 1)+1)
        print("51-edge example, G =",G,"bounds",np.round(o,4),f"[{time.time()-t:.1f}s]",flush=True)
