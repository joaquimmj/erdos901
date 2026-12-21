"""Compare our rows with the independent exact checker ideas/veille/check41.py on published certificate keys.
usage: check_rows.py CERT_DIR n [per_family]     (certificates are read as data)"""
import sys, json, os, math, random, numpy as np
from collections import defaultdict
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.path.append(os.path.dirname(os.path.abspath(__file__))+'/../veille')
import four as f; from check41 import Checker
d,n,per=sys.argv[1],int(sys.argv[2]),int((sys.argv+[4])[3]); K=int(os.environ.get('EDGES',40)); _,_,ent=json.load(open(f'{d}/cert-{n}-40.json')); O=f.Orders(n); random.seed(n); by=defaultdict(list)
for k,w in ent: by[k[0]].append((k,w))
def quad(b,z): z=np.array(z,float); v=np.zeros(O.nt); v[b.cols]=np.einsum('i,kij,j->k',z,b.T,z); return v
def ours(k):
    """score summed over the 24 orders, in the normalisation of check41"""
    g=k[0]; h=n//2; v=np.zeros(O.nt)
    if g in('c','b','point','both'):
        t=O.tri[k[1]]; c=f.ccells(n,t); I=(O.cell==np.array(c)).all(1); A=O.a[I].astype(int); b=k[2:]
        if g=='c':
            o=np.zeros((1,len(A))); f.L.crow(f.P(f.I32(c)),len(A),f.P(f.I32(A)),1,f.P(f.I32(b)),f.D_(K),f.P(o)); r=o[0]*math.prod(map(math.comb,c,b))
        elif g=='b': r=math.prod(map(math.comb,c,b))-(K-3)*(A==b).all(1)
        elif g=='point': r=(K-3)*A[:,b[0]]-c[b[0]]*(f.dmin(n)-bin(b[0]).count('1'))
        else: i,j=b; r=(K-3)*A[:,i]*(A[:,j]-(i==j))-c[i]*(c[j]-(i==j))
        np.add.at(v,O.typ[I],O.wt[I]*r); return 24*v
    if g in('pair','higher'): return [24*b.mult*quad(b,k[6:]) for b in PB if b.tag==(g,*k[1:6])][0]
    if g=='local': return [24*math.comb(n,h)*quad(b,k[3:]) for b in EB if b.tag==('lr',h,k[2],0,0,0,0)][0]
    if g=='v1':
        e=k[2]; b=[b for b in EB if b.tag==('lr',h,e,0,1,0,0)][0]; oc=[x for x in f.occ((e,5-e,h-e,n-5-h+e),5) if x!=(e,5-e,0,0)]; z=[w for x,w in zip(oc,k[3:]) if 1<=x[1]<=4-e]; return 24*math.comb(n,h)*(5-e)*(4-e)*quad(b,z)
    if g=='guest': return [24*math.comb(n,k[1])*quad(b,k[3:]) for b in GB if b.tag==('gr',k[1],k[2],0,0,0,0)][0]
    if g=='old': return [24*math.comb(n,h)/(K-1)/(K-2)*quad(b,k[4:]) for b in OB if b.tag==('or',h,1,0,0)][0]
    if g=='path': p=PT[k[1]]; v[p.cols]=p.row(k[2:6],k[6:]); return 24*v*math.prod(map(math.factorial,p.D))
    if g=='panel': return 24*math.factorial(n)*quad(f.panel_block(O,K,PT,k[1],k[2]),k[3:])
PB=f.pair_blocks(O,K); EB=f.edge_blocks(O,K,0,n//2,range(1,5),1); GB=f.edge_blocks(O,K,1,1,(0,1),0)+f.edge_blocks(O,K,1,2,(0,1,2),0); OB=f.set_blocks(O,K,2,n//2,1,0); PT=[f.Paths(O,K,i) for i in range(5)]
types=random.sample(range(O.nt),40)+[O.nt-1,O.nt-2,0]
for g,l in by.items():
    worst=0
    for k,w in random.sample(l,min(per,len(l))):
        ck=Checker(n,K,[(k,1)]); a=ours(k); m=1
        if g=='old' : a=a*1                       # check41: z z + z^2/(m-1), G averaged over m-2
        ex=np.zeros(O.nt)
        for q in types: ex[q]=float(sum(ck.score(tuple(map(int,O.cell[x])),tuple(map(int,O.a[x])))*24/int(round(1/O.wt[x])) for x in np.where(O.typ==q)[0]))
        s=np.abs(a).max(); s2=np.abs(ex[types]).max(); worst=max(worst,np.abs(a[types]-ex[types]).max()/max(s,1e-300)) 
    print(n,g,len(l),'tested',min(per,len(l)),'max relative difference %.2e'%worst,flush=True)
