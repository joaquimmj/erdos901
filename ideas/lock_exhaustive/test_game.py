"""Soundness test: on known non-2-colourable H, for every root set T (|T|=1,2,3), LB(residual) must be <= number of edges avoiding T."""
import subprocess, itertools, sys, os
H0=os.path.dirname(os.path.abspath(__file__))
def inst(H,T,stop,mx):
    V=sorted(set().union(*map(set,H))-set(T)); ix={p:i for i,p in enumerate(V)}; F=[(sum(1<<j for j,q in enumerate(T) if q in e),sum(1<<ix[p] for p in e if p in ix)) for e in H if set(e)&set(T)]
    return "%d %d %d %g %d %d\n"%(len(V),len(H[0]),len(T),stop,mx,len(F))+"".join("%d %d\n"%f for f in F),len(H)-len(F)
def run(txt,a="0.3",b="3000",nice=True): return subprocess.run(["nice","-n","10",H0+"/game",a,b],input=txt,capture_output=True,text=True).stdout.split("\n")
if __name__=="__main__":
    fano=[tuple(sorted((i,(i+1)%7,(i+3)%7))) for i in range(7)]; st=[tuple(map(int,l.split())) for l in open(H0+"/../../constructions/seymour_toft.txt") if l.strip()]
    k94=None
    for name,H in (("fano",fano),("K5^3",list(itertools.combinations(range(5),3))),("seymour_toft",st)):
        v=len(set().union(*map(set,H)))
        for t in (1,2,3):
            if v-t<len(H[0])+1: continue
            txt="";need=[]
            for T in itertools.combinations(range(v),t): a,m=inst(H,T,1e8,150); a=a.replace("1e+08","-1",1) if 0 else a; txt+=a; need.append(m)
            out=run(txt.replace(" 1e+08 "," 1e6 ")); ok=[l for l in out if l.startswith("LB")]; lb=[float(l.split()[1]) for l in ok]
            assert len(lb)==len(need); assert all(a<=m+1e-3 for a,m in zip(lb,need)),(name,t); print(name,"t",t,"cases",len(lb),"closest (LB, edges)",max(zip(lb,need),key=lambda z:z[0]/max(z[1],1e-9)))
