# gold2.py seed : the new rows on REAL non-2-colourable hypergraphs: order rows (linearised at T(H) and at noisy points) >= 0, random square rows >= 0, separated base rows never violated
import sys; from l4s import *; from trip import Trip; from rige import RigE; from psd import Psd; from gold import Tvec,toft,split,noncol
s=int(sys.argv[1]); E,v=toft(); E=[tuple(sorted(e)) for e in E]
if s: E,v=split(E,v,s)
K=len(E); t0=time.time(); assert len(set(E))==K; print(f"example {s}: v={v} K={K} non-2-colourable: {noncol(E,v)}",flush=True)
if "info" in sys.argv: sys.exit()
M=LP4(v,K); T=Tvec(M,E); x=T/M.col; rng=np.random.default_rng(s); print(f"  equalities {abs(M.E@x-M.rhs).max():.1e}, base rows min {(M.R@x).min():.1e} [{time.time()-t0:.0f}s]",flush=True)
for k in range(5):
    O=Trip(M,60) if k==0 else RigE(M,k,160); vals=[O.row(T*np.exp(rng.normal(size=M.N)*a))[1]@T/(K if k else 1)+1 for a in (0,.5,1,1.5)]
    if k==0: O.only=3; vals.append(O.row(T)[1]@T+1)
    print(f"  order k={k}: value at H, must be >= 1: {np.round(vals,3)}",flush=True); assert min(vals)>=1
S=Psd(M); mn=min((S.vec(b,rng.normal(size=len(b[1])))@T)/T.sum() for b in S.B for _ in range(5)); R,tg,lo=S.sep(x); print(f"  square rows: min of random ones {mn:.1e}, smallest scaled eigenvalue {lo[0][0]:.1e}, violated {len(R)}",flush=True)
for nf,n in (("2","1500"),("3","6000")): M.env.update(NF=nf,NT="2",SCR="1e-2"); R,tg=seprows(M,x,int(n),50); print(f"  separated rows with {nf} fixed edges violated by H: {len(R)}",flush=True)
