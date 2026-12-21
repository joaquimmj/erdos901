import sys; v,K=int(sys.argv[1]),int(sys.argv[2])
import l11,numpy as np,time,sdp2 as sdpb,ipm
t=time.time(); D=l11.Drv(v,K,1); P=sdpb.SDP(D.ns,D.blocks(D.x0)); w0=D.ns[1].T@(D.x0-D.ns[0]); print(f"setup {time.time()-t:.0f}s")
print("x0 min",D.x0.min(),"kernel dims",sum(U.shape[0]-U.shape[1] for U in P.U),"blocks touched",sum(U.shape[0]>U.shape[1] for U in P.U),"smallest kept",min(g[0] for g in P.gap),"largest dropped",max(g[1] for g in P.gap)); ev=[(np.linalg.eigvalsh(b[2]+b[3][:,:,:-1]@w0)[0],n[0]) for b,n in zip(P.bl,D.names)]; ev.sort(key=lambda q:q[0]); print("lowest eigenvalues at ref",ev[:2],"count<1e-9",sum(e[0]<1e-9 for e in ev))
z,x,y,it=ipm.solve(D.A(),D.M.E,D.M.rhs,ns=D.ns,tol=1e-6,maxit=40); print("LP",z)
sl=D.base@x; D.act=sl<2e-4; print("tight rows",D.act.sum()); n=D.separate(x); print(n)
A=D.A(); print("rows",A.shape,"min at ref",(A@D.x0).min(),flush=True)
t=time.time(); R=P.solve(A,w=w0,tmax=60,verbose=True); print(R["z"],R["bound"],R["it"],R["mu"],time.time()-t)
