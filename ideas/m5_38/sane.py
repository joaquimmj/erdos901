import l11,sdp2,gold,numpy as np,ipm,time
for seed in (0,1):
    E,v=gold.toft(); F=[tuple(sorted(e)) for e in E]
    if seed: F,v=gold.split(F,v,seed); F=[tuple(sorted(e)) for e in F]
    K=len(F); t=time.time(); D=l11.Drv(v,K,0); x=gold.Tvec(D.M,F)/D.M.col; P=sdp2.SDP(D.ns,D.blocks(D.x0)); u=D.ns[1].T@(x-D.ns[0]); print("equalities",np.abs(D.M.E@x-D.M.rhs).max())
    ev=[np.linalg.eigvalsh(b[2]+b[3][:,:,:-1]@u)[0] for b in P.bl]; D.act[:]=True; D.separate(D.x0); D.separate(ipm.solve(D.A(),D.M.E,D.M.rhs,ns=D.ns,tol=1e-6,maxit=40)[1]); A=D.A(); print(f"v={v} K={K}: true point: min block eigenvalue {min(ev):.1e}, min row {(A@x).min():.1e}, rows {len(A)}",flush=True)
    R=P.solve(A,w=D.ns[1].T@(D.x0-D.ns[0]),gap=1e-8,tmax=40); print(f"   solver z {R['z']:.2e} bound {R['bound']:.2e} (must be >= 0) it {R['it']} [{time.time()-t:.0f}s]",flush=True)
