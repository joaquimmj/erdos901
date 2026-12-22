# box.py v K state half-widths... : how far can a split on ALL the numbers N_j go?  Box |N_j - c_j| <= w around the current optimum (j=0..4), with all products of two bound factors >= 0
import sys,time,pickle,numpy as np,itertools; from l19 import Drv; from branch import Br; import sdp2
v,K=int(sys.argv[1]),int(sys.argv[2]); q=pickle.load(open(sys.argv[3],"rb")); D=Drv(v,K,1); D.O=[]; D.act=q["act"]; g=[i for i,z in enumerate(q["info"]) if z[0] in("path","dist","cov","cov3")]; D.cuts=[q["cuts"][i] for i in g]; D.info=[q["info"][i] for i in g]; B=Br(D.M); n0=len(D.cuts)
P=sdp2.SDP(D.ns,D.blocks(D.x0)); c=B.N@(np.maximum(q["x"],0)*D.M.col); print("centre N/K",(c/K).round(3),flush=True)
for w in map(float,sys.argv[4:]):
    for it in range(3):
        del D.cuts[n0:]; del D.info[n0:]; F=[(s*e,s*x-w) for j in range(5) for e in [np.eye(6)[j]] for s,x in((1,c[j]),(-1,c[j]))]      # factor = u.N - t >= 0
        for i,(u,t) in enumerate(F):
            D.addrow(u@B.N-t*B.one,("br","l",i))
            for k,(u2,t2) in enumerate(F[:i+1]): D.addrow(np.einsum("i,j,ijn->n",u,u2,B.C)-t*(u2@B.N)-t2*(u@B.N)+t*t2*B.one,("br","p",i,k))
        t0=time.time(); R=P.solve(D.A(),w=D.ns[1].T@(D.x0-D.ns[0]),gap=1e-8,tmax=250,stop_neg=-1e-4); n=B.N@(np.maximum(R["x"],0)*D.M.col); print(f"w={w} centre {(c/K).round(2)}: z {R['z']:.3e} bound {R['bound']:.3e} it {R['it']} -> N/K {(n/K).round(2)} [{time.time()-t0:.0f}s]",flush=True)
        if R["bound"]<0 or np.abs(n-c)[:5].max()<w*.9: break
        c=n                                                                    # follow the optimum to the hardest box
