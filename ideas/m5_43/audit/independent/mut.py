from cov import *
# (1) numpy naive full enumeration of the h=2, v=26 polynomial; (2) mutated constants must be caught, witness re-verified
import numpy as np
for f in ('certs/c_26_42.json',):
    for key in prep(f):
        h,s,b,N,mono=key; nv=2<<h
        def run(k,sym=1,pr=1):
            r=subprocess.run([HERE+'/pos',str(sym),str(pr),'0','1'],input=text(k),capture_output=True,text=True).stdout.strip().split('\n'); return r
        print(f,key[:4],'nosym/noprune',run(key,0,0)[-1],flush=True)
        # own minimum over all X (python ints via object-free int64), vectorised over last variable blocks
        def lvl(n,t):
            if n==0: return np.zeros((1,0),dtype=np.int8)
            return np.vstack([np.hstack([np.full((len(z),1),a,dtype=np.int8),z]) for a in range(t+1) for z in [L(n-1,t-a)]])
        import functools
        L=functools.lru_cache(None)(lvl)
        best=None; tot=0; nneg=0; nadm=0
        for a0 in range(N+1):
            for a1 in range(N+1-a0):
                Z=L(nv-2,N-a0-a1) if N-a0-a1<=N else None
                X=np.hstack([np.full((len(Z),1),a0,dtype=np.int64),np.full((len(Z),1),a1,dtype=np.int64),Z]).T
                p=np.zeros(len(Z),dtype=np.int64)
                for k,x in mono:
                    t=np.full(len(Z),x,dtype=np.int64)
                    for c in k: t=t*X[c]
                    p+=t
                tot+=len(Z); H=1<<h; ok=np.ones(len(Z),bool)
                for A in range(H):
                    c=np.zeros(len(Z),bool)
                    for U in range(H):
                        if U&~A==0: c|=X[U]>0
                        if U&A==0: c|=X[H+U]>0
                    ok&=c
                for st in itertools.product((0,1,2),repeat=h):
                    A=st.count(1);B=st.count(2);l=np.zeros(len(Z),dtype=np.int64)
                    for U in range(H):
                        g=[st[t] for t in range(h) if U>>t&1]; o=5-len(g)
                        l+=X[U]*(6-(o+g.count(1))*g.count(2))+X[H+U]*(6-g.count(1)*(o+g.count(2)))
                    ok&=l<=6*K-(s+A)*(b+B)
                nneg+=int((p<0).sum()); nadm+=int(ok.sum())
                if ok.any():
                    m=int(p[ok].min()); best=m if best is None else min(best,m)
        print('  numpy: points',tot,'negative',nneg,'admissible',nadm,'min p on domain',best,'~relative to |p_0|',best/abs(dict(mono)[()]),flush=True)
        for d in (best,best+1):
            mo=dict(mono); mo[()]-=d; k=(h,s,b,N,tuple(sorted(mo.items()))); r=run(k); print('  constant lowered by min%+d:'%(d-best),r[-1], [(peval(k,list(map(int,l.split('X=')[1].split()))),admissible(k,list(map(int,l.split('X=')[1].split())))) for l in r[:-1]][:1],flush=True)
        if f.endswith('20_42.json'): break
