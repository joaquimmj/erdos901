# Independent exact acceptance test (SPEC sections 2, 3, 5) of the base+eq part of a certificate, in Fractions; no code shared with gen4 or check_m5_38.
# If the certificate has no order rows the verdict is complete; otherwise the base+eq vector c is compared with the one of check_m5_38.py.
import sys, json, itertools, time
from fractions import Fraction as Fr
from math import comb
from collections import defaultdict
sys.path.insert(0,"../../ideas/m5_38")
def run(path,mode):
    t0=time.time(); D=json.load(open(path)); v,K=D["v"],D["K"]; n=5; dmin=-(-(v-1)//4); assert K==37 and 19<=v<=26 and D["dmin"]==dmin
    L=[(v,)]; OT={}; by=defaultdict(list)
    for r in range(1,5):
        N=[]
        for m in L:
            for z in itertools.product(*[range(min(n,x)+1) for x in m]):
                if sum(z)==n: N.append(tuple(a-b for a,b in zip(m,z))+z)
        L=N; OT[r]=N
        for nf in range(0,r+1):
            M=1<<nf; H=1<<(r-nf)
            for m in N: by[nf,r-nf,tuple(sum(m[s+h*M] for h in range(H)) for s in range(M))].append(m)
    PM=[[sum(((k>>j)&1)<<p[j] for j in range(4)) for k in range(16)] for p in itertools.permutations(range(4))]; orb={}; dist={}
    for m in OT[4]:
        if m in orb: continue
        im=[]
        for P in PM:
            u=[0]*16
            for k in range(16): u[P[k]]=m[k]
            im.append(tuple(u))
        q=min(im); dist[q]=len({tuple(k for k in range(1,16) if m[k] and k>>j&1) for j in range(4)})
        for u in im: orb[u]=q
    def up(m,r):
        u=[0]*16
        for k,x in enumerate(m): u[k|(sum(1<<j for j in range(r,4)) if k>>(r-1)&1 else 0)]+=x
        return orb[tuple(u)]
    ONE=orb[(v-5,)+(0,)*14+(5,)]; tot=defaultdict(Fr); assert dist[ONE]==1 and sum(d==1 for d in dist.values())==1
    for tag,y in D["base"]:
        y=Fr(y); assert y>=0; name,_,arg=tag.partition(":"); fam=name.rstrip("0123456789"); k=int(name[len(fam):] or 0)
        if fam=="F": a=tuple(map(int,arg.split(","))); s,k,l=a; assert 0<=s<=v; fix,b=(v,),(s,); roots=[k,k+1,l,l+1]; nf=0
        else:
            fix,b=(tuple(map(int,q.split(","))) for q in arg.split("|")); roots=dict(P=[1],I=[k,k+1],T=[1,k,k+1],D=[dmin],DD=[k,k+1],C=[1],CC=[k,k+1])[fam]; nf=4-len(roots)
        M=1<<nf; assert len(fix)==M and sum(fix)==v and min(fix)>=0 and all(sum(x for s,x in enumerate(fix) if s>>j&1)==n for j in range(nf))
        pol=[1]
        for q in roots: pol=[(pol[i-1] if i else 0)-q*(pol[i] if i<len(pol) else 0) for i in range(len(pol)+1)]
        if fam in ("D","DD"): (p,),w0=b,None; den=fix[p]
        elif fam in ("C","CC"): p,q=b; den=fix[p]*(fix[q]-(p==q))
        else:
            assert len(b)==M and all(0<=x<=z for x,z in zip(b,fix)); den=1
            for x,z in zip(b,fix): den*=comb(z,x)
        assert den>0
        for u,a in enumerate(pol):
            if not a: continue
            if nf+u==0: tot[ONE]+=y*Fr(a,K); continue
            full=((1<<u)-1)<<nf
            for m in by[nf,u,fix]:
                if u==0: x=den
                elif fam in ("D","DD"): x=m[p|full]
                elif fam in ("C","CC"): x=m[p|full]*(m[q|full]-(p==q))
                else:
                    x=0
                    for side in range(1<<u):
                        w=1
                        for s in range(M):
                            inn=0
                            for h in range(1,1<<u):
                                z=m[s|h<<nf]
                                if z:
                                    if h&side==h: inn+=z
                                    elif h&side: w=0; break
                            w=w*comb(m[s],b[s]-inn) if w and b[s]>=inn else 0
                            if not w: break
                        x+=w
                if x: tot[up(m,nf+u)]+=y*Fr(a*x,den)
    for sig,mu in D["eq"]:
        mu=Fr(mu); s=(v-sum(sig),)+tuple(sig); X=by[3,1,s]; assert X and len(sig)==7
        for m in X: tot[orb[m]]+=mu
        tot[up(s,3)]-=K*mu
    val=tot[ONE]*K+sum(max(x,Fr(0))*K**dist[o] for o,x in tot.items() if o!=ONE)
    print(f"v={v}: base {len(D['base'])}, eq {len(D['eq'])}, order {len(D['order'])}: own exact value of the base+eq part {float(val):.12g}", ("=> ACCEPT (complete certificate)" if val<0 else "=> REJECT") if not D["order"] else "(order rows not included)",f"[{time.time()-t0:.0f}s]",flush=True)
    if mode=="cmp":
        import check_m5_38 as ck; sp=ck.Space(v,K); c=[0]*len(sp.size); U=ck.UNIT
        for tag,y in D["base"]:
            row,den=sp.base_row(tag); y=int(Fr(y)*U)
            for o,q in row.items(): c[o]+=ck.up(y*q,den)
        for sig,mu in D["eq"]:
            for o,q in sp.eq_row(sig).items(): c[o]+=q*(Fr(mu)*U).__floor__()
        assert len(set(orb.values()))==len(sp.size) and all(sp.distinct[sp.orbit[q]]==d for q,d in dist.items())
        print("   largest |own - checker| coefficient over all orbits:",float(max(abs(Fr(c[sp.orbit[q]],U)-tot.get(q,0)) for q in dist)),"; own largest |coefficient|",float(max(map(abs,tot.values()))),flush=True)
for p in sys.argv[2:]: run(p,sys.argv[1])
