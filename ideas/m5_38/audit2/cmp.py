# cmp.py H : (1) functionals of chaine.py/chain2.py at T(H) = brute-force counts, (2) totals of the programs = my own evaluation of SPEC bounds at midpoints,
# (3) exact sum over all configurations of P(y1,y2 forced | t1,t2) <= kinds 1,2 per j and (t1,t2), (4) simulation per (k, j, cell) and V per cell <= bounds at upper endpoints
import sys, os, numpy as np
from math import comb
here=os.getcwd(); os.chdir(".."); sys.path.insert(0,os.getcwd()); 
from l4c import M3; import chain2; from chaine import ChainE; from types import SimpleNamespace as NS
src=open("gold.py").read(); ns={}; exec("import itertools,random,numpy as np\nfrom collections import Counter\n"+src[src.index("def Tvec"):src.index("def toft")],ns)
def light(v,K):    # the type tables only (v>=20 file: every ordered type)
    fn="g4/b20_37_0"; ty=np.loadtxt(fn+".ty",dtype=int); o=np.fromfile(fn+".ot",dtype=np.int32).reshape(-1,18); M=NS(v=v,K=K,N=len(ty),ot={r:(o[o[:,0]==r,1:17],o[o[:,0]==r,17]) for r in (1,2,3,4)}); M.one=M.ot[1][1][0]; return M
h=sys.argv[1]; L=[list(map(int,l.split())) for l in open(f"{here}/H_{h}.txt")]; v,K=L[0]; E=L[1:]; M=light(v,K); T=ns["Tvec"](M,E); m3=M3(M); print(f"{h}: v={v} K={K}, T[ONE]={T[M.one]:.0f}, sum over ordered types/K^4 = {sum(T[i] for i in M.ot[4][1])/K**4:.6f}")
def tab(k):
    D=dict(Cj=np.zeros(5),np=np.zeros(5),dA=np.zeros(5),dF=np.zeros(5),S1=np.zeros((5,5)),Sb=np.zeros((5,5)),dd=np.zeros((5,5)),S2=np.zeros((4,5,5,5)))
    for l in open(f"{here}/tab_{h}_{k}.txt"): w=l.split(); D[w[0]][tuple(map(int,w[1:-1]))]=int(w[-1])/comb(5,k)
    return D
lam=lambda p: np.where(p<1,-np.log1p(-np.minimum(p,1-1e-16)),0.)
def tang(L,p,kap=1.):  # A, B_i for the probabilities p[i] (last axes: points)
    ka=np.exp(-L)*kap; A=1-ka*(1+L); return A,np.where(p<1,ka*lam(p),1-A)
def F(D,j,t1,t2,L1=None,L2=None):    # kinds 1, 2 of SPEC summed over configurations (per ordered pair density 1); tangents at the mean class unless given
    nf=D["Cj"][j]; n1=D["S1"][j]/max(nf*(5-j),1e-300); p=np.stack([t1**(4-i) for i in range(5)]); L1=(np.where(p<1,lam(p),0)*n1[:,None]).sum(0) if L1 is None else L1; A1,B1=tang(L1,p)
    k1=nf*(5-j)*(4-j)*A1+(4-j)*(B1*D["S1"][j][:,None]).sum(0); W=np.einsum("ip,ibz->bzp",p,D["S2"][j]); w=(4-j)*(p*D["S1"][j][:,None]).sum(0)+1e-300
    P2=np.stack([[t2**max(4-b-z,0) for z in range(5)] for b in range(5)]); L2=(lam(P2)*W/w).sum((0,1)) if L2 is None else L2; A2,b=tang(L2,P2); b=np.maximum(b,b[:,:1])
    lin=nf*(5-j)*(4-j)*A1*A2+(4-j)*A2*(B1*D["S1"][j][:,None]).sum(0)+A1*(b[:,0]*D["Sb"][j][:,None]).sum(0)
    return k1,lin+np.einsum("ip,bp,ibz->p",B1,b[:,0],D["S2"][j])+np.einsum("ip,bzp,ibz->p",p,b-b[:,:1],D["S2"][j])
def V(D,k,tx,ty):   # bound for sum over e0 of E[#critical free x | t_x], X at tx, Y at 1-ty
    N=(v-5)*K if k else v; pX=np.stack([tx**(4-i) for i in range(5)]); pY=np.stack([ty**(4-j) for j in range(5)]); LX=(lam(pX)*D["dA"][:,None]).sum(0)/N; LY=(lam(pY)*D["dF"][:,None]).sum(0)/N; XA,XB=tang(LX,pX); YA,YB=tang(LY,pY)
    return N*XA*YA+(XB*D["dA"][:,None]).sum(0)*YA+(YB*D["dF"][:,None]).sum(0)*XA+np.einsum("ip,jp,ij->p",XB,YB,D["dd"])
def cells(G,j,mode):
    a,b=np.meshgrid(np.arange(G),np.arange(G),indexing="ij"); ok=a<=b; a,b=a[ok],b[ok]
    if mode=="mid": return a,b,(a+.5)/G,(b+.5)/G,(1-(b+.5)/G)**(3-j)*np.where(a==b,.5,1)/G**2
    x=np.polynomial.polynomial.Polynomial; n=3-j; out=np.zeros(len(a)); q=x([1,-1])**n
    lo,hi=b/G,(b+1)/G; I=q.integ(); off=(I(hi)-I(lo))/G; J=(q*x([0,1])).integ(); dia=J(hi)-J(lo)-lo*(I(hi)-I(lo)); return a,b,(a+1)/G,(b+1)/G,np.where(a==b,dia,off)
def total(D,k,G,mode):  # my own evaluation of min(V,F) ; also per-cell tables
    g=(np.arange(G)+.5)/G; tx,ty=(g,1-g) if mode=="mid" else ((np.arange(G)+1)/G,1-np.arange(G)/G); vv=V(D,k,tx,ty)/G; tot=np.zeros(G); per={}
    for j in range(5):
        if D["Cj"][j]==0: continue
        if j==4: nf=D["Cj"][4]; p=np.stack([tx**(4-i) for i in range(5)]); A,B=tang((lam(p)*(D["S1"][4]/nf)[:,None]).sum(0),p); q=(nf*A+(B*D["S1"][4][:,None]).sum(0))/G; tot+=q; per[4]=(np.arange(G),0*np.arange(G),q,q,q); continue
        a,b,t1,t2,w=cells(G,j,mode); k1,k2=F(D,j,t1,t2); k0=np.full(len(a),D["Cj"][j]*(5-j)*(4-j)); per[j]=(a,b,k1*w,k2*w,np.minimum(np.minimum(k0,k1),k2)*w); tot+=np.bincount(a,per[j][4],G)
    return np.minimum(vv,tot).sum(),vv,tot,per
norm=lambda k: K if k else 1
for k in range(5):
    D=tab(k); err=0; G=40 if k else 60; assert np.allclose(D["S1"]*0+D["Sb"],D["S1"]*(4-np.arange(5))[:,None])  # sum over (y1,y2) of n_i(y2) = (4-j) sum over y of n_i(y)
    if k:
        C=ChainE(M,k); q=lambda X:np.asarray(X@T); err=max(abs(q(C.Cj)-D["Cj"]).max(),abs(q(C.S1)-D["S1"]).max(),abs(q(C.S2)-D["S2"]).max(),abs(q(C.dA)-D["dA"]).max(),abs(q(C.dF)-D["dF"]).max(),abs(q(C.dd)-D["dd"]).max()); x,r=C.row(T); lin=r@T/K+1; assert abs(D["np"]-D["Cj"]*(5-np.arange(5))*(4-np.arange(5))).max()<1e-9
    else:
        C=chain2.Chain(m3,K); S=np.array([T[i] if i>=0 else 0 for i in C.S]); err=max(abs(S-D["S2"][0,0,0]).max(),abs(T[C.i1]-D["S1"][0,0]),abs(sum(i*T[m3.Nv(i)] for i in range(6))-D["dd"][0,0])); x,r,c,_=C.row(T); lin=c+r@T
    mine=total(D,k,G,"mid")[0]/norm(k); up=total(D,k,40,"up")
    # exact pointwise sums
    if k==0 or True:
        Z=np.loadtxt(f"{here}/ex_{h}_{k}.txt"); mr1=mr2=0; worst=-1e9
        for j in range(4):
            z=Z[Z[:,0]==j]; ex=z[:,3]/comb(5,k); 
            if D["Cj"][j]==0: assert (ex==0).all(); continue
            k1,k2=F(D,j,z[:,1]/10,z[:,2]/10); worst=max(worst,(ex-k1).max(),(ex-k2).max()); o=ex>0
            if o.any(): mr1=max(mr1,(ex/k1)[o].max()); mr2=max(mr2,(ex/k2)[o].max())
    print(f" k={k}: count tables vs program, max gap {err:.1e}; total: program {x:.6f} (its row at T: {lin:.6f}), mine from SPEC {mine:.6f}, upper endpoints {up[0]/norm(k):.4f}; exact sums on (t1,t2) grid: max(exact-bound) {worst:.1e}, max exact/kind1 {mr1:.4f}, exact/kind2 {mr2:.4f}")
    fs=f"{here}/sim_{h}_{k}.txt"
    if not os.path.exists(fs): continue
    R=[l.split() for l in open(fs)]; N=int(R[0][1]); out=[]; nof,bad=int(R[0][3]),int(R[0][5]); X={n:np.array([float(w[2]) for w in R[1:] if w[0]==n])/N for n in "VWX"}; Fs=np.zeros((5,10,10))
    for w in R[1:]:
        if w[0]=="F": Fs[int(w[1]),int(w[2]),int(w[3])]=float(w[4])/N
    for md in ("up","mid"):
        _,vv,tot,per=total(D,k,40,md); vv,tot=vv/norm(k),tot/norm(k); cv=vv.reshape(10,4).sum(1); ct=np.minimum(vv,tot).reshape(10,4).sum(1); wz=[]; rat=[]; nc=0
        for j in range(5):
            if j not in per: assert Fs[j].sum()==0; continue
            a,b,k1,k2,mn=per[j]
            for i,kk in enumerate((k1,k2)):
                Bc=np.zeros((10,10)); np.add.at(Bc,(a//4,b//4),kk/norm(k)); s=Fs[j]; se=np.sqrt(np.maximum(s,1/N)/N*4); z=(s-Bc)/se; nc+=int((s>0).sum()); wz.append((z.max(),i+1,j,*np.unravel_index(z.argmax(),z.shape))); q=s>200/N; rat.append((s[q]/Bc[q]).max() if q.any() else 0)
        zv=((X["V"]-cv)/np.sqrt(np.maximum(X["V"],1/N)*4/N)).max(); rv=(X["V"]/cv).max(); zx=((X["X"]-ct)/np.sqrt(np.maximum(X["X"],1/N)/N)).max()
        print(f"   [{md}] N={N:.0e}, nonzero cells tested {nc}: worst (sim-bound)/2se over j,cells,kinds 1,2 = {max(wz)[0]:.1f} at (kind,j,a,b)={tuple(int(c) for c in max(wz)[1:])}, max sim/bound {max(rat):.3f}; V cells: worst {zv:.1f}, max sim/bound {rv:.3f}; P(some f of (*) starts in cell) vs min(V,F): worst {zx:.1f}")
    print(f"   greedy: orders without red edge f {nof}, violations of (*) or f meets P or f=e0 or all-blue edge {bad}; sum P(t* in cell) = {X['W'].sum():.6f}, worst P(t* in cell)-min(V,F) = {(X['W']-ct).max():.2e}")
