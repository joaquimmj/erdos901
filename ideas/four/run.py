"""best margin for (v,K) and largest continuous K excluded.   python3 run.py v [K=41] [set=paper] [crit] [extra=file.npz]"""
import numpy as np, sys, time, json, os
import four as f, sdp
class Model:
    def __init__(s,n,fam,extra=()): s.O=f.Orders(n); s.n=n; s.fam={k:([n//2] if v=='h' else v) for k,v in fam.items()}; s.keys=set(); s.extra=extra; s.cache={}
    def build(s,K):
        if s.cache.get('K')==K: return
        O,n,F=s.O,s.n,s.fam; h=n//2; L=f.triple_rows(O,K,F.get('sizes')) ; B=f.pair_blocks(O,K,F.get('high',1))
        for q in F.get('S',[h]): B+=f.edge_blocks(O,K,0,q,F.get('roots',range(1,5)),F.get('lr',0))+f.set_blocks(O,K,2,q,1,F.get('or',0))
        if n>=22 and F.get('guest',1):
            for t in (1,2): B+=f.edge_blocks(O,K,1,t,range(t+1),F.get('gr',0))
        if F.get('os') and n>=22:
            for t in (1,2): B+=f.set_blocks(O,K,3,t,f.dmin(n) if t==1 else 1,F['os'])
        for q in F.get('im',[]): L+=f.int_rows(O,K,0,[q],F['ks'])
        if n>=22 and F.get('ip'):
            Lm=f.dmin(n); L+=f.int_rows(O,K,1,[1],range(Lm,Lm+F['ip']))+f.int_rows(O,K,1,[2],range(1,1+F['ip']))
        for q in F.get('oq',[]):
            for l in F['ks']: B+=f.set_blocks(O,K,4,q,l,2)
        if n>=22 and F.get('op'):
            Lm=f.dmin(n)
            for j in range(F['op']): B+=f.set_blocks(O,K,5,1,Lm+j,2)+f.set_blocks(O,K,5,2,1+j,2)
        s.paths=[f.Paths(O,K,i) for i in range(5)] if F.get('path',1) else []
        for q in F.get('panel',[]):
            if (n-q)%2==0: B.append(f.panel_block(O,K,s.paths,(n-q)//2,q))
        for e in s.extra:
            for x in e(O,K): (L if isinstance(x,f.Lin) else B).append(x)
        s.L,s.B=L,B; s.cache={'K':K}
    def pathrows(s):
        out=[]
        for p in s.paths:
            ks=[k for k in s.keys if k[1]==p.i]
            if ks: R=np.array([p.row(k[2:6],k[6:]) for k in ks]); mx=np.abs(R).max(1); out.append(f.Lin(p.cols,R/mx[:,None],ks,mx))
        return out
    def solve(s,K,rounds=30,cap=25,tol=1e-7,verb=False,stop=None):
        s.build(K); t0=time.time()
        for r in range(rounds):
            PL=s.pathrows(); q=s.q=sdp.Prob(s.O.nt,s.L+PL,s.B); t,ub=q.solve(tol=tol,verb=verb>1,stop=stop); new=0; bests=[]
            for p in s.paths:
                b,ks=p.separate(q.y,-1e-9,cap); bests.append(b)
                for k in ks:
                    v=p.row(k[2:6],k[6:]); 
                    if v@q.y[p.cols]/np.abs(v).max()<t-max(1e-3*abs(t),3*tol) and k not in s.keys: s.keys.add(k); new+=1
            if verb: print(f'  n={s.n} K={K:.4f} round {r} t={t:.4e} ub={ub:.4e} it={q.it} paths={len(s.keys)} new={new} {time.time()-t0:.0f}s',flush=True)
            if ub<-1e-9 and stop: break
            if not new: break
        s.done=not new; return t,ub
    def active(s):
        """total multiplier (trace) per family, on the scaled rows"""
        w={}
        for l,a in zip(s.q.L,s.q.lam):
            for k,x in zip(l.keyf,a): w[k[0]]=w.get(k[0],0)+x
        for b,Z in zip(s.q.B,s.q.Z):
            g=b.tag[0]; r=b.tag[2:] if g in('pair','higher') else b.tag[3:]
            g=g+(':'+''.join(map(str,r)) if g in('lr','gr') and sum(r)==1 else ':0' if g in('lr','gr') and sum(r)==0 else '')
            w[g]=w.get(g,0)+np.trace(Z)
        T=sum(w.values()); return {k:round(v/T,4) for k,v in sorted(w.items(),key=lambda x:-x[1]) if v/T>1e-4}
SETS={'paper':dict(high=5,lr=1,gr=0,path=1,panel=[3,4]),
      'nopath':dict(high=5,lr=1,gr=0,path=0),
      'base':dict(high=1,lr=0,gr=0,path=1),
      'full':dict(high=5,lr=5,roots=range(6),gr=5,os=5,path=1,panel=[1,2,3,4,5],**{'or':5}),
      'int':dict(high=5,lr=1,gr=0,path=1,panel=[3,4],ks=(1,2,3),ip=2,op=2,im='h',oq='h'),
      'all':dict(high=5,lr=5,roots=range(6),gr=5,os=5,path=1,panel=[1,2,3,4,5],ks=(1,2,3),ip=2,op=2,im='h',oq='h',**{'or':5}),
      }
def crit(M,lo,hi,rounds=30,verb=False,eps=2e-3):
    """secant on t*(K) : the sign change"""
    a,b=lo,hi; ta=M.solve(a,rounds,verb=verb)[1]; tb=M.solve(b,rounds,verb=verb)[1]; hist=[(a,ta),(b,tb)]
    for _ in range(8):
        if ta*tb>0:
            c=b-tb*(b-a)/(tb-ta) if tb!=ta else b+1; c=min(max(c,min(a,b)-1.5),max(a,b)+1.5)
        else: c=b-tb*(b-a)/(tb-ta)
        tc=M.solve(c,rounds,verb=verb)[1]; hist.append((c,tc))
        if abs(tc)<2e-7: break
        if ta*tb>0: (a,ta),(b,tb)=sorted([(a,ta),(b,tb),(c,tc)],key=lambda u:abs(u[1]))[:2]
        elif ta*tc<0: b,tb=c,tc
        else: a,ta=c,tc
        if abs(a-b)<eps: break
    return c,hist
if __name__=='__main__':
    n=int(sys.argv[1]); K=float(sys.argv[2]); S=sys.argv[3]; M=Model(n,SETS[S]); t0=time.time(); t,ub=M.solve(K,verb=1); print(json.dumps(dict(n=n,K=K,set=S,t=t,ub=ub,sec=round(time.time()-t0),active=M.active())))
