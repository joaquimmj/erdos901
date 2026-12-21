"""U(T) on known non-2-colourable 5-uniform hypergraphs (must be >= 1 for every T) and brute-force cross-check of adv output."""
import subprocess,sys,re,itertools,random
from fractions import Fraction as Fr
from math import comb
def U(H,v,T):
    W=[p for p in range(v) if p not in T]; n=len(W); F=[e for e in H if set(e)&set(T)]; r=len(H)-len(F); bad=tot=0; F=[(sum(1<<p for p in e)) for e in F]; cols=[sum(1<<T[j] for j in range(len(T)) if c>>j&1) for c in range(1<<len(T))]
    for R in itertools.combinations(W,n//2):
        S=sum(1<<p for p in R); tot+=1; bad+=all(any((S|c)&e in(0,e) for e in F) for c in cols)
    return r,Fr(bad,tot),r*Fr(comb(n//2,5)+comb(n-n//2,5),comb(n,5))+Fr(bad,tot)
if __name__=="__main__":
    H=[tuple(map(int,l.replace(","," ").split())) for l in open("../../constructions/aht51.txt") if l.strip() and l[0]!="#"]; V=sorted(set(p for e in H for p in e)); ix={p:i for i,p in enumerate(V)}; H=[tuple(ix[p] for p in e) for e in H]; v=len(V); deg=[sum(p in e for e in H) for p in range(v)]
    print("aht51: v",v,"K",len(H),"deg",sorted(deg)); inp="%d %d 5\n"%(v,len(H))+"\n".join(" ".join(map(str,e)) for e in H); print(subprocess.run(["./phi","6","4000"],input=inp,capture_output=True,text=True).stdout)
    o=subprocess.run("COD=1 ./adv 14 37 2 1 9 9 9",shell=True,capture_output=True,text=True).stdout; print(o[:70]); F=[tuple(map(int,re.findall(r"\d+",x))) for x in o.split("F:")[1].split()]; K=37; H=F+[(9,10,11,12,13)]*(K-len(F)); print("exact",*map(float,U(H,14,[0,1,2])))
