# test_posall4.py: posall4 (minimum, number of negative vectors up to symmetry, minimum at each total) against a plain enumeration in python, on polynomials with many negative values, with and without domain and pruning
import subprocess,numpy as np,os,sys; from dom import domain
def comps(N,k):
    if k==1: yield (N,); return
    for a in range(N+1):
        for r in comps(N-a,k-1): yield (a,)+r
rng=np.random.default_rng(0); n=0
for h,N,src in ((3,5,"g4/ex_25_42.txt"),(3,5,"g4/ex_22_42.txt")):
    L=open(src).read().split("\n"); _,sym,m=map(int,L[0].split()); M=[list(map(int,l.split())) for l in L[1:m+1]]; s,b=(11,11) if "25" in src else (9,10); G,r=domain(h,s,b,42); X=np.array([x for t in range(N+1) for x in comps(t,16)],dtype=np.int64); T=X.sum(1); V=np.c_[X,np.ones(len(X),np.int64)]; p=np.zeros(len(X),np.int64)
    for q in M: p+=q[5]*V[:,q[1]]*V[:,q[2]]*V[:,q[3]]*V[:,q[4]]
    sup=X>0; cov=np.ones(len(X),bool)
    for A in range(8): cov&=np.any([sup[:,U] for U in range(8) if U&~A==0]+[sup[:,8+U] for U in range(8) if U&A==0],axis=0)
    for K2 in (42,24):                                      # K=24: the domain cuts already at small totals
        G,r=domain(h,s,b,K2); r=np.maximum(r,8); dom=(X@G.T<=r).all(1)
        for use in (0,1):
            ok=cov&(dom if use else True)
            for shift in np.quantile(p[ok],(.3,.02)).astype(np.int64)+1:
                t="\n".join([L[0]]+[" ".join(map(str,q[:5]+[q[5]-int(shift)*(q[0]==0)])) for q in M])+"\n"+(f"{len(G)}\n"+"".join(" ".join(map(str,g))+f" {x}\n" for g,x in zip(G,r)) if use else ""); f="g4/test_posall4.txt"; open(f,"w").write(t); z=p-shift; want=[min(0,int(z[ok&(T==u)].min(initial=0))) for u in range(N+1)]
                for pr in (0,1):
                    e=dict(os.environ); e.pop("PRUNE",0); e.update({"PRUNE":"1"} if pr else {}); o=subprocess.run(["./posall4",f,str(N),"4"],capture_output=True,text=True,env=e,check=True).stdout; got=[int(u) for u in o.split("by_total")[1].split()]; assert got==want,(got,want); assert int(o.split(" min ")[1].split()[0])==int(z[ok].min()); n+=1
                assert min(want)<0
print("ok",n,"cases, all with negative values; last by_total",want)
