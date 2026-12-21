# tests.py v K seed mode : tests on a concrete hypergraph H with K edges (any H, colourable or not)
#  (1) square rows: row.T(H) equals the sum of squares computed directly from H;  (2) order rows, linearised at other points, dominate the simulated probability / expectation
import sys,random,itertools,pickle; from l4s import *; from trip import Trip; from rige import RigE; from psd import Psd; from gold import Tvec
v,K,seed,mode=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]; rng=np.random.default_rng(seed); random.seed(seed); M=LP4(v,K); E=set()
while len(E)<K:
    if mode=="twin" and E and random.random()<.6: e=set(random.choice(sorted(E))); e.remove(random.choice(sorted(e))); e.add(random.randrange(v))
    elif mode=="tri" and E and random.random()<.6: e=set(random.sample(sorted(random.choice(sorted(E))),3))|set(random.sample(range(v),2))
    elif mode=="lin":   # few large intersections, like the LP optimum
        c=[random.sample(range(v),5) for _ in range(60)]; e=set(min(c,key=lambda q:sum((len(set(q)&set(f))-1)**2 for f in E)))
    else: e=set(random.sample(range(v),5))
    if len(e)==5: E.add(tuple(sorted(e)))
E=np.array(sorted(E)); T=Tvec(M,E); A=np.zeros((K,v),int); A[np.arange(K)[:,None],E]=1; assert abs(M.E@(T/M.col)-M.rhs).max()<1e-9
# --- squares, brute force
S=Psd(M); err=0; mn=np.inf; ntest=0; I2=A@A.T; I3=np.einsum("ax,bx,cx->abc",A,A,A)
def lab3(a,b):    # code of the type of (e_a,e_b,e_c) for all c, as in psd.py: sizes of regions 1..7
    abc=I3[a,b]; ab,ac,bc=I2[a,b],I2[a],I2[b]; r=[5-ab-ac+abc,5-ab-bc+abc,ab-abc,5-ac-bc+abc,ac-abc,bc-abc,abc]; return sum((x+0*abc)*6**i for i,x in enumerate(r))
for b in S.B:
    nm,u,*_=b; w=np.round(rng.normal(size=len(u)),3); val=S.vec(b,w)@T; tot=0.; d={int(x):i for i,x in enumerate(u)}; W=lambda c: np.array([w[d[int(q)]] for q in np.ravel(c)]).reshape(np.shape(c))
    if nm[0]=="A2":
        if ntest%3==seed%3:
            for a in range(K):
                for bb in range(K):
                    if I2[a,bb]!=nm[1]: continue
                    reg=A[a]+2*A[bb]; X=np.nonzero(reg==nm[2])[0]; Yv=np.nonzero(reg==nm[3])[0]; L=lab3(a,bb)
                    for x in X:
                        ys=Yv[Yv!=x]
                        if len(ys): c=L[:,None]*4+A[:,[x]]*2+A[:,ys]; tot+=(W(c).sum(0)**2).sum()
            err=max(err,abs(tot-val)/(1+abs(tot))); mn=min(mn,val)
    else:
        for x in range(v):
            for y in range(v):
                if x!=y: c=I2*16+(A[:,x][:,None]+2*A[:,x][None])*4+(A[:,y][:,None]+2*A[:,y][None]); tot+=W(c).sum()**2
        err=max(err,abs(tot-val)/(1+abs(tot)))
    ntest+=1
print(f"[{mode} v={v} K={K} seed {seed}] square rows: blocks {len(S.B)}, max relative error against brute force {err:.1e}",flush=True)
f=f"g4/pk_{v}_{K}.pkl"; P=pickle.load(open(f,"rb")) if os.path.exists(f) else dict(tags=[],R=np.zeros((0,M.N))); x=T/M.col; q=np.array([not isinstance(t,str) and t[0]=="sq" for t in P["tags"]],bool)
if q.any(): print("  pool square rows at H: min",(P["R"][q]@x).min(),"of",q.sum())
# --- order rows: simulated expectation of #f with the first i free points forced
one=(I2==1); R=5000
def sim(k):
    n=np.zeros(5); ex=0
    for _ in range(R):
        t=rng.random(v)
        if k: e0=E[rng.integers(K)].copy(); rng.shuffle(e0); t[e0[:k]]=-rng.random(k); t[e0[k:]]=1+rng.random(5-k)
        te=t[E]; o=te.argsort(1); la=E[np.arange(K),o[:,4]]; fo=np.zeros((K,v),bool)
        for e in range(K): fo[:,la[e]]|=one[:,e]&(A[:,la[e]]>0)
        f=np.take_along_axis(E,o,1); tf=np.take_along_axis(te,o,1); F=fo[np.arange(K)[:,None],f]|(tf>=1); F[:,0]&=(tf[:,0]>=0)&(tf[:,0]<1); c=np.cumprod(F,1); n+=c.sum(0); ex+=c[:,1].any()
    return n/R,ex/R
Ts=[t[1] for t in P["tags"] if not isinstance(t,str) and t[0]=="o1"]; Ts=[T]+[Ts[i] for i in ([0,len(Ts)//2,-1] if Ts else [])]+[T*np.exp(rng.normal(size=M.N)*.7)]
for k in range(5):
    O=Trip(M,60) if k==0 else RigE(M,k,160); n,ex=sim(k); vals=[(O.row(t)[1]@T)/(1 if k==0 else K)+1 for t in Ts]; print(f"  k={k}: P(some f with first two forced) = {ex:.3f}, E#(two forced) = {n[1]:.3f}; row values at H (linearised at H, LP points, noise): {np.round(vals,3)}  {'ok' if min(vals)>ex-.015 else 'VIOLATION'}",flush=True)
    if k==0: O.only=3; vals=[O.row(t)[1]@T+1 for t in Ts]; print(f"       three-condition kind alone: E#(three forced) = {n[2]:.3f} <= {np.round(vals,3)}  {'ok' if min(vals)>n[2]-.015 else 'VIOLATION'}",flush=True)
