# spsolve.py v state jwdir a b c d out [secs] : SDP with the rows of the state, the pair-pair blocks (k<=4) and the case a<=L<=b, c<=N_4<=d (SPEC 3.9); rows P, D, C, dist, path and covers with 1 and 2 free vertices are separated again
# (nonnegative on every admissible vector).  Output in the format of l20 (mk43 reads it).
import sys,os,pickle,time,glob,re,numpy as np; from l14 import Drv; from pp import newblocks; from branch import Br; from l20 import Cov,weight,proved,domain,inside; import sdp2
def rows(B,a,b,c,d,sc=1000.):
    """g_p g_q for p<q: g = L-a, b-L, N_4-c, d-N_4, N_0..N_4 -> (tags (p,q,scale), rows in x)"""
    L=np.array([0,0,1,3,6,10],float); E=np.eye(6); G=[(L,-a),(-L,b),(E[4],-c),(-E[4],d)]+[(e,0) for e in E]; tag=[]; R=[]
    for p in range(4):
        for q in range(p+1,9):
            (u,x),(w,y)=G[p],G[q]; r=(np.einsum("i,j,ijn->n",u,w,B.C)+x*(w@B.N)+y*(u@B.N)+x*y*B.one)*B.M.col; f=np.abs(r).max()/sc; tag.append((p,q,f)); R.append(r/f)
    return tag,np.array(R)
def load(v,K,st):
    q=pickle.load(open(st,"rb")); D=Drv(v,K,1); D.O=[]; D.act=q["act"]&D.spec; g=[i for i,z in enumerate(q["info"]) if z[0] in("path","dist","cov","cov3")]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]
    D.I=type("N",(),dict(cuts=lambda s,T: [[]]))(); D.H2=type("N",(),dict(cuts=lambda s,T: []))(); return D,q
if __name__=="__main__":
    v,K,(a,b,c,d)=int(sys.argv[1]),43,map(int,sys.argv[4:8]); t0=time.time(); D,q=load(v,K,sys.argv[2]); T0=D.x0*D.M.col; D.X,ky,VS=newblocks(D.M,T0,4); tag,D.box=rows(Br(D.M),a,b,c,d); say=lambda *z: print(f"v={v} L[{a},{b}] N4[{c},{d}]",*z,f"[{time.time()-t0:.0f}s]",flush=True)
    jw={int(re.search(r"_(\d+)\.pkl$",f)[1]):pickle.load(open(f,"rb")) for f in glob.glob(f"{sys.argv[3]}/jw_{v}_{K}_*.pkl")}; P=sdp2.SDP(D.ns,D.blocks(D.x0)); w=D.ns[1].T@(D.x0-D.ns[0]); CV=[]; z=1e-6; S=float(sys.argv[9]) if len(sys.argv)>9 else 3000
    for r in range(20):
        R=P.solve(D.A(),w=w,gap=max(2e-9,.05*abs(z)),tmax=400,stop_neg=-1e-3); z=R["z"]; T=np.maximum(R["x"],0)*D.M.col; say(f"round {r}: z {z:.3e} bound {R['bound']:.3e} it {R['it']} rows {len(D.A())}")
        if R["bound"]<-5e-8:
            pickle.dump(dict(v=v,K=K,w=1,Rmax=2,pp=dict(k=4,keys=ky,V=VS),br=(a,b),br4=(c,d),spf=tag,jw=jw,act=D.act.copy(),cuts=D.cuts,info=D.info,names=D.names,U=P.U,sb=20.,dual=R["dual"],wv=R["w"],bound=R["bound"]),open(sys.argv[8],"wb")); say("EXCLUDED (float)",R["bound"]); break
        if time.time()-t0>S: say("OPEN",z); break
        if not CV:
            for h,s in ((1,0),(2,0),(2,(v-2)//2-1)): x=Cov(D.M,h,s or None,ref=T0); x.w=weight(x); x.DG,x.Dr=domain(x.h,x.s,x.b,K); x.X=x.X[inside(x.X,x.DG,x.Dr)]; t=x.X.sum(1).astype(float); x.wX=(1+t*t/10)**2; CV.append(x)
        y=R["dual"][0]; D.prune(y,1e-7*y.max()); n=sum(D.separate(R["x"]).values())
        for x in CV:
            x.we=x.w@(x.W@T); o=proved(x,T,lambda *z: None)
            if o: D.addrow(o[1],("cov",(x.h,x.s,x.N),o[0])); n+=1
        if not n: say("OPEN: nothing left",z); break
