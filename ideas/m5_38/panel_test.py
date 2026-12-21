# panel_test.py: (a) X(T) against the definition, averaged over every order (each red set and each word of free vertices), feature vectors written out;  (b) real non-2-colourable examples;  (c) the saved LP/SDP optima
import sys,random,itertools,time,pickle; import numpy as np; from panel import Panel; from path_test import stub,count,rand_edges
def direct(E,v,s,h):
    """for each kernel {(key,key'): X}, from the definition"""
    X=[{} for _ in range(4)]; n=0
    for free in itertools.permutations(range(v),h):
        rest=[x for x in range(v) if x not in free]
        for red in itertools.combinations(rest,s):
            blue=[x for x in rest if x not in red]; B=count(E,list(red)+list(free)+blue,s,h)-1; n+=1; N=[{} for _ in range(4)]
            if not B: continue
            for J in E:
                a=len(set(J)&set(red)); key=a<<h|sum(1<<j for j,x in enumerate(free) if x in J); ur=np.array([(x in J)-a/s for x in red]); ub=np.array([(x in J) for x in blue],float); ub-=ub.mean()
                for k,u in enumerate((np.ones(1),ur,ub,np.outer(ur,ub).ravel())): N[k][key]=N[k].get(key,0)+u
            for Y,Q in zip(X,N):
                for p in Q:
                    for q in Q: Y[p,q]=Y.get((p,q),0)+B*(Q[p]@Q[q])
    return [{k:x/n for k,x in Y.items()} for Y in X]
def test_a():
    # s >= 5 is needed for a red end, t >= 5 for a blue end, v >= 9 for a pivot
    for v,K,jobs in ((8,7,[(2,None),(3,5),(5,1)]),(9,8,[(2,2),(2,5),(3,None),(4,None),(4,5)]),(10,8,[(2,None),(2,6),(3,5),(3,2)]),(11,8,[(2,None),(2,6)])):
        E=rand_edges(v,K,random.Random(v)); M,T=stub(E,v); P=Panel(M,jobs)
        for h,s in jobs:
            s=(v-h)//2 if s is None else s; D=direct(E,v,s,h); g=0; sc=0
            for b in P.blk:
                (_,hh,ss,k,sg),keys=b[0],b[1]
                if (hh,ss)!=(h,s): continue
                def vec(p):                              # block row -> combination of profiles
                    q=(5-(p>>h)-bin(p&(1<<h)-1).count("1"))<<h|int(format(p&(1<<h)-1,f"0{h}b")[::-1],2); return {p:1} if not sg or q==p else {p:1,q:sg}
                Z=np.array([[sum(x*y*D[k].get((p,q),0) for p,x in vec(int(c)).items() for q,y in vec(int(d)).items()) for d in keys] for c in keys]); g=max(g,np.abs(Z-Panel.matrix(b,T)).max()); sc=max(sc,np.abs(Z).max())
            tot=sum(x for x in D[0].values()); got=sum(b[4]@T[b[5]] for b in P.blk if b[0][1:4]==(h,s,0) and b[0][4]>=0); print(f"(a) v={v} K={K} h={h} s={s}: {sum(b[0][1:3]==(h,s) for b in P.blk)} blocks, largest gap {g:.1e}, largest entry {sc:.2f}, sum of all entries of X_0: {tot:.6f} / {got:.6f}",flush=True); assert g<1e-9 and abs(tot-got)<1e-9
def report(P,T):
    out=[]
    for b in P.blk:
        X=P.matrix(b,T); d=np.sqrt(np.maximum(np.diag(X),1e-9*P.M.K**4)); w=np.linalg.eigvalsh(X/d/d[:,None]); out.append((w[0],int((w<-1e-7).sum()),b[0],len(b[1])))
    return out
def test_b():
    import gold; from lp4 import LP4
    E,v=gold.toft(); E=[tuple(sorted(e)) for e in E]
    for seed in (0,1,3):
        F,w=(E,v) if not seed else gold.split(E,v,seed); assert gold.noncol(F,w); M=LP4(w,len(F)); T=gold.Tvec(M,F); r=[]
        for jobs in ([(h,None) for h in (2,3,4,5)],[(2,5),(3,5),(4,5),(3,9)]): r+=report(Panel(M,jobs),T)
        print(f"(b) v={w} K={len(F)}: {len(r)} blocks, smallest normalised eigenvalue {min(r)[:3]}",flush=True); assert min(r)[0]>-1e-9
def test_c(jobs):
    from lp4 import LP4
    for K in (41,40):
        M=LP4(23,K,1); T=pickle.load(open(f"g4/pb_23_{K}.pkl","rb"))["x"]*M.col; t=time.time(); P=Panel(M,jobs); t1=time.time()-t; c,w=P.cuts(T); assert all(abs(r@T-a@P.matrix(next(b for b in P.blk if b[0]==n),T)@a)<1e-9*max(1,abs(r@T)) and r@T<0 for r,n,a in c)
        print(f"(c) v=23 K={K}: set-up {t1:.1f}s, {len(c)} cuts, worst {w}"); [print(f"   {r[2]} n={r[3]}: smallest normalised eigenvalue {r[0]:.3f}, {r[1]} negative") for r in report(P,T)]
if __name__=="__main__":     # panel_test.py            tests (a), (b) about 80 s;     panel_test.py c 2 3 4:9 5   violation of the blocks (h or h:s)
    if len(sys.argv)>1: test_c([(int(a.split(":")[0]),int(a.split(":")[1]) if ":" in a else None) for a in sys.argv[2:]]); sys.exit()
    t=time.time(); test_a(); print(f"[{time.time()-t:.0f}s]"); t=time.time(); test_b(); print(f"[{time.time()-t:.0f}s]")
