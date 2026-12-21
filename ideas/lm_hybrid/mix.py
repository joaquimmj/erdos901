#!/usr/bin/env python3
"""exclp.py with a mixture over the rank x of v1: for each x use either the bound of expcut.py or P(v is critical | x) <= C(d_v; x) (association),
with C integrated over the chosen x and majorised by a cubic polynomial in the degree (sum d^2, sum d^3 are linear in the triple counts).
Usage: mix.py n v K [w] [--nopairs] [-v] [--no3]"""
import sys, time, numpy as np, highspy
from exclp import ExcLP, can
from expcut import Exp, gl
def major(G,ds,mom,deg=3):
    """polynomial p >= G on the integers ds minimising p.mom (mom_j = sum_v d_v^j)"""
    D=float(max(ds)); h=highspy.Highs(); h.setOptionValue("output_flag",False); m=deg+1
    for j in range(m): h.addVar(-50.,50.); h.changeColCost(j,mom[j]/D**j)
    for d,g in zip(ds,G): h.addRow(g,1e30,m,np.arange(m,dtype=np.int32),np.array([(d/D)**j for j in range(m)]))
    h.run(); p=np.array(h.getSolution().col_value)/np.array([D**j for j in range(m)]); p[0]+=max(0,max(g-sum(p[j]*d**j for j in range(m)) for d,g in zip(ds,G)))+1e-12; return p
class Mix(ExcLP):
    crit=True
    def setup(s,K):
        super().setup(K); L=s.L; n,N,v=s.n,L.N,s.v; X=s.X; m=n-1; s.ds=np.arange(-(-(v-1)//m) if s.pairs else 0,K+1); s.dmin=s.ds[0]
        s.C=np.array([(1-(1-X.X**m)**d)*(1-(1-(1-X.X)**m)**d) for d in s.ds]).T*X.WX[:,None]      # [x, d]
        s.M2=np.zeros(N); s.M3=np.zeros(N)
        for i in range(L.i0,n+1): s.M2[L.Nv(i)]+=i*s.sv
        for t in L.ot: s.M3[L.id[can(t)]]+=t[0]*s.sv
        s.nx=len(X.X); s.sh=(s.nx,-1)
    def __init__(s,n,v,w=1,pairs=True): super().__init__(n,v,w,pairs); s.pairs=pairs
    def F(s,T):
        X=s.X; n,K,v,m=s.n,s.K,s.v,s.n-1; N1=max(T[s.i1]*s.sv,1e-6); g=lambda ix:np.array([T[i]*s.sv if i is not None else 0. for i in ix]); TA,TB=g(s.iA),g(s.iB); mom=[v,n*K,s.M2@T,s.M3@T]
        S0=np.full(len(X.w),1.)
        for _ in range(60): a=np.minimum(X.a,1+S0); b=np.minimum(X.b,1+S0); S0=.5*S0+.5*((TA@a)/N1+(TB@b)/(m*N1))
        a=np.minimum(X.a,1+S0); b=np.minimum(X.b,1+S0); e=X.w*np.exp(-S0); sm=lambda z:z.reshape(s.sh).sum(1); c1=m*sm(e*(1+S0)); cA=-m*np.array([sm(q*e) for q in a]); cB=-np.array([sm(q*e) for q in b])
        r=N1/(K*n); z=1-X.X**m; f=K*n*X.WX*(1-X.X)**m; up=f*(1-z**r); du=f*(-np.log(z)*z**r)/(K*n); tot=up-(c1*N1+TA@cA+TB@cB)
        use=np.ones(s.nx,bool)
        if s.crit:
            q=[major(s.C[i]*1e3,s.ds,mom)/1e3 for i in range(s.nx)]; cr=np.array([p@mom for p in q]); use=tot<cr
        E=np.zeros(s.L.N+1); E[s.i1]=((du-c1)[use]).sum()*s.sv; g0=(up-du*N1)[use].sum(); val=tot[use].sum()
        for c,ix in ((cA,s.iA),(cB,s.iB)):
            for x,i in zip(c[:,use].sum(1),ix):
                if i is not None: E[i]-=x*s.sv
        if not use.all():
            p=major(s.C[~use].sum(0),s.ds,mom); val+=p@mom; g0+=p[0]*v+p[1]*n*K; E[:-1]+=p[2]*s.M2+p[3]*s.M3
        s.use=use; s.parts=(up,tot); return val,E,g0
if __name__=="__main__":
    a=[int(x) for x in sys.argv[1:] if x[0]!="-"]; t0=time.time(); M=Mix(a[0],a[1],a[3] if len(a)>3 else 1,"--nopairs" not in sys.argv); M.setup(a[2]); z,T=M.solve("-v" in sys.argv)
    if T is None: print(*a,"LP infeasible (excluded without the cut, floating)" if z<0 else "?")
    else:
        Q=[T[M.L.Nv(i)] for i in range(M.L.i0,a[0]+1)]; print(*a[:3],"max F = %.5f"%z,"EXCLUDED (floating)" if z<1-1e-6 else "open","N_i",np.round(Q,1),"sum d2 %.0f (min %.0f)"%(M.M2@M.T,(a[0]*a[2])**2/a[1]),"x used",np.round(M.X.X[M.use],2)[[0,-1]] if M.use.any() else "-","%.0fs"%(time.time()-t0),flush=True)
