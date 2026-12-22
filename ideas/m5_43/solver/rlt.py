# rlt.py v K state a b [out]: case a<=L<=b with ALL products of two linear forms g(N)=u.N+t >= 0 (N_i = # ordered edge pairs meeting in i points)
import sys,time,numpy as np; from math import comb as C
def lin(v,K,a=None,b=None):
    """[(name,u,t)]: linear forms in N=(N_0..N_5) that are >= 0 on every non-2-colourable covering hypergraph with v vertices, K edges"""
    c=lambda n,k: C(n,k) if 0<=k<=n else 0
    F=[(f"N{j}",np.eye(6)[j],0.) for j in range(5)]
    dm=-(-(v-1)//4); q=5*K//v
    for t in sorted({dm,q-1,q,q+1}): F.append((f"deg{t}",np.arange(6)*1.,-(2*t+1)*5.*K+v*t*(t+1)))                 # sum over x of (deg-t)(deg-t-1)
    for t in (1,2,3): F.append((f"cod{t}",np.array([0,0,1,3,6,10.]),-(2*t+1)*10.*K+C(v,2)*t*(t+1)))                    # sum over pairs of (codeg-t)(codeg-t-1)
    for s in range(v//2-2,v//2+1):
        for k in range(6):                                                                                              # sum over e of the mean of f(S)-1, S with k points in e
            if 0<=s-k<=v-5: F.append((f"P{s},{k}",np.array([c(5-i,k-i)/C(5,k)*c(v-10+i,s-k-5+i)/C(v-5,s-k)+c(5-i,k)/C(5,k)*c(v-10+i,s-k)/C(v-5,s-k) for i in range(6)]),-1.*K))
        both=np.array([(c(v-10+i,s-10+i)+c(v-10+i,s)+(2*c(v-10,s-5) if i==0 else 0))/C(v,s) for i in range(6)]); one=(c(v-5,s-5)+c(v-5,s))/C(v,s)
        F.append((f"V{s}",both,-3*K*one+2))                                                                             # mean of (f(S)-1)(f(S)-2)
    if a is not None: L=np.array([0,0,1,3,6,10.]); F+=[("lo",L,-float(a)),("hi",-L,float(b))]
    return F
if __name__=="__main__":
    import itertools,random
    if sys.argv[1]=="test":                                                                                             # K_9^5 is not 2-colourable: every form must be >= 0
        E=[frozenset(e) for e in itertools.combinations(range(9),5)]; N=np.zeros(6)
        for e in E:
            for g in E: N[len(e&g)]+=1
        for n,u,t in lin(9,len(E)):
            assert u@N+t>-1e-6,(n,u@N+t)
        v,s=9,4; H=random.Random(1).sample(E,20); N=np.zeros(6)
        for e in H:
            for g in H: N[len(e&g)]+=1
        f=lambda S: sum(e<=S or not e&S for e in H); SS=[frozenset(S) for S in itertools.combinations(range(v),s)]; d={n:u@N+t for n,u,t in lin(v,20)}
        assert abs(d["V4"]-np.mean([(f(S)-1)*(f(S)-2) for S in SS]))<1e-9
        for k in range(1,5): assert abs(d[f"P4,{k}"]-sum(np.mean([f(S)-1 for S in SS if len(S&e)==k]) for e in H))<1e-9
        dg=[sum(x in e for e in H) for x in range(v)]; q=100//9; assert abs(d[f"deg{q}"]-sum((z-q)*(z-q-1) for z in dg))<1e-9
        cd=[sum({x,y}<=e for e in H) for x,y in itertools.combinations(range(v),2)]; assert abs(d["cod2"]-sum((z-2)*(z-3) for z in cd))<1e-9; print("forms fine"); sys.exit()
    import pickle; from l19 import Drv; from branch import Br; import sdp2
    v,K,a,b=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[4]),int(sys.argv[5]); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); D.O=[]; D.act=q["act"]&D.spec; g=[i for i,z in enumerate(q["info"]) if z[0] in("path","dist","cov","cov3")]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]
    B=Br(D.M); P=sdp2.SDP(D.ns,D.blocks(D.x0)); F=lin(v,K,a,b); nm=[]; n0=len(D.cuts); R=[]
    for i,(n,u,t) in enumerate(F):
        for m,u2,t2 in [("1",np.zeros(6),1.)]+F[:i+1]:
            if n[0]=="N" and m[0]=="N": continue
            r=(np.einsum("i,j,ijn->n",u,u2,B.C)+t*(u2@B.N)+t2*(u@B.N)+t*t2*B.one)*D.M.col; s=np.abs(r).max()
            if s>1e-9: R.append(r/s); nm.append(n+"*"+m)
    x=np.maximum(q["x"],0); val=np.array(R)@x; print("rows",len(R),"violated at the old optimum:",sorted(zip(val.round(9),nm))[:6],flush=True)
    base=lambda k: k.split("*")[0] in("lo","hi") and (k.split("*")[1][0] in "N1" or k=="hi*lo")
    for lab,sel in(("L only",[i for i,k in enumerate(nm) if base(k)]),("all",range(len(R)))):
        D.box=np.array([R[i] for i in sel]); t0=time.time(); Z=P.solve(D.A(),w=D.ns[1].T@(D.x0-D.ns[0]),gap=1e-8,tmax=400,stop_neg=-1e-4); y=Z["dual"][0][-len(D.box):]; o=np.argsort(-y)[:10]
        print(f"v={v} [{a},{b}] {lab}: z {Z['z']:.3e} bound {Z['bound']:.3e} it {Z['it']} [{time.time()-t0:.0f}s]",[(nm[list(sel)[i]],float(f"{y[i]:.1e}")) for i in o],flush=True)
