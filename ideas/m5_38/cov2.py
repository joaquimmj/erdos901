import sys,pickle,time; from l4e import *; from cover import *
v=int(sys.argv[1]); h=int(sys.argv[2]); meth=sys.argv[3]; nm=int(sys.argv[4]) if len(sys.argv)>4 else None; M=LP4(v,41,1); T=np.maximum(pickle.load(open(f"g4/pd_{v}_41.pkl","rb"))["x"],0)*M.col
t=time.time(); C=Cover(M,h,nmax=nm); print(meth,"setup",round(time.time()-t,1),C.P.shape,flush=True); E=C.W@T; sc=np.maximum(np.abs(C.W)@T,1e-6); P=C.P/sc; e=E/sc; pen=np.ones(C.no); pen[C.orb[0]]=1e3
# normalise columns so that the largest entry is 1
cs=np.abs(P).max(1); A=np.hstack([(P/cs[:,None]).T,np.eye(C.no),-np.eye(C.no)]); t=time.time()
R=linprog(np.r_[np.zeros(len(P)),pen,pen],A_eq=A,b_eq=e,bounds=(0,None),method=meth,options=dict(time_limit=80)); print(R.status,R.message[:60],"violation",R.fun,"time",round(time.time()-t,1))
if R.fun is not None:
    p=-R.eqlin.marginals; val=P@p; print("min over configs",val.min(),"p.e",p@e); p=p/sc; rep={}
    for j,c in enumerate(C.mono): rep.setdefault(C.orb[j],c)
    o=np.argsort(-np.abs(p*E))[:12]; print([(rep[q],round(float(p[q]),4),round(float(E[q]),4)) for q in o])
    big=C.keep(np.random.default_rng(1).poisson(np.random.default_rng(2).uniform(0,2,(200000,1)),(200000,C.nc))); vb=C.phi(big)@p; print("larger random configs",len(big),"min",vb.min(), "total of argmin",big[int(vb.argmin())])
