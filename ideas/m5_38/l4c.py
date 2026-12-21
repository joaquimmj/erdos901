# l4c.py v K [rounds] : level-4 LP + chain (order) rows, re-linearised at the current point. Excluded when a dual certificate y>=0 with y.A<0 appears.
import sys,time; from l4 import *; import chain2
class M3:  # presents the 4-type vector to chain2.Chain as triple types
    def __init__(s,M):
        s.v,s.N=M.v,M.N; m,ix=M.ot[3]; s.id={}; s.i0=max(0,10-M.v)
        for q,i in zip(m,ix): s.id[(int(q[7]),)+tuple(sorted((int(q[3]),int(q[5]),int(q[6]))))]=int(i)
    def Nv(s,i): return s.id[(i,0,0,5-i)]
def crow(M,C,T):
    val,row,c,_=C.row(T); r=row.copy(); r[M.one]+=(c-1)/M.K; r*=M.col; return val,r/np.abs(r).max()
if __name__=="__main__":
    v,K=int(sys.argv[1]),int(sys.argv[2]); R=int(sys.argv[3]) if len(sys.argv)>3 else 3; t0=time.time(); M=setup(v,K); m3=M3(M); C=chain2.Chain(m3,K); A=M.A; msg=""
    stop=lambda po,do,rp,rd: (po<-1e-7 and rp<1e-10) or (do>1e-7 and rd<1e-9)
    # starting linearisations: a few plausible profiles (degree-regular structures with N1 between 480 and 600)
    extra=[]
    for N1 in (480,560,620):
        for s1 in (.75,.95):
            T=np.zeros(M.N); T[C.i1]=2*N1; n=2*N1/(5*K); tot=4*2*N1*n
            for q,f in enumerate((1-s1,s1,0,0,0)):
                if C.S[q]>=0: T[C.S[q]]+=tot*f
            for i in range(5): T[m3.Nv(i)]+=1e-3
            T[m3.Nv(5)]=K; T[m3.Nv(2)]+=120; extra.append(crow(M,C,T)[1])
    A=np.vstack([A,extra])
    for r in range(R):
        z,x,y,it=ipm.solve(A,M.E,M.rhs,ns=M.ns,tol=1e-6,maxit=60,stop=stop); T=np.maximum(x,0)*M.col; po=y@(A@M.ns[0]); val,cr=crow(M,C,T)
        print(f"  v={v} K={K} round {r}: z={z:.2e} dual obj {po:.2e} it={it} chain at T {val:.4f} N0..4={[round(T[m3.Nv(i)]/2) if i>=m3.i0 else 0 for i in range(5)]} [{time.time()-t0:.0f}s]",flush=True)
        if po<-1e-7: print(f"v={v} K={K} EXCLUDED (float) [{time.time()-t0:.0f}s]"); break
        if val>1-1e-6 : print(f"v={v} K={K} NOT excluded [{time.time()-t0:.0f}s]"); break
        A=np.vstack([A,cr[None]])
