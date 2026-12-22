"""Independent exact evaluator written from SPEC42.md only."""
import json,sys,itertools,subprocess,re,os,collections,time
from fractions import Fraction as F
from math import comb
HERE=os.path.dirname(os.path.abspath(__file__)); K=42
def C(n,k): return comb(n,k) if 0<=k<=n else 0
def ff(u,n):
    r=1
    for i in range(n): r*=u-i
    return r
def pop(x): return bin(x).count('1')
def need(c,msg):
    if not c: raise ValueError(msg)
def isint(x): return type(x) is int
def num(x):
    if isint(x): return F(x)
    need(isinstance(x,str) and re.fullmatch(r'[+-]?\d+(\.\d+)?(/\d+)?',x),'num %r'%(x,)); return F(x)
def comps(cap,tot):
    if len(cap)==1:
        if tot<=cap[0]: yield (tot,)
        return
    for a in range(min(cap[0],tot)+1):
        for r in comps(cap[1:],tot-a): yield (a,)+r
class Ctx:
    def __init__(s,v):
        s.v=v; s.ty=[[(v,)]]
        for r in range(4): s.ty.append([tuple(a-b for a,b in zip(m,h))+h for m in s.ty[r] for h in comps(m,5)])
        s.can={}; s.orb={}
        perms=[[sum(((u>>i)&1)<<p[i] for i in range(4)) for u in range(16)] for p in itertools.permutations(range(4))]
        for m in s.ty[4]:
            if m in s.can: continue
            o=len(s.orb); s.orb[o]=m
            for p in perms: s.can[tuple(m[p[u]] for u in range(16))]=o
        need(len(s.can)==len(s.ty[4]),'orbit closure')
        s.ntypes=[len(t) for t in s.ty[1:]]; s.no=len(s.orb)
        s.L=[None]+[{m:s.can[s.lift(m,r)] for m in s.ty[r]} for r in (1,2,3)]+[s.can]
        s.ONE=s.L[1][s.ty[1][0]]
        s.d={}
        for o,m in s.orb.items():
            eq=lambda i,j: all(m[u]==0 for u in range(16) if (u>>i&1)!=(u>>j&1))
            s.d[o]=sum(1 for i in range(4) if not any(eq(i,j) for j in range(i)))
        s.ext=collections.defaultdict(list); s.ext2=collections.defaultdict(list)
        for m in s.ty[4]:
            s.ext[tuple(m[q]+m[q+8] for q in range(8))].append(m)
            s.ext2[tuple(m[q]+m[q+4]+m[q+8]+m[q+12] for q in range(4))].append(m)
        s.t3=set(s.ty[3]); s.t2=set(s.ty[2])
    def lift(s,m,r):
        o=[0]*16
        for u,x in enumerate(m): o[u+(sum(1<<i for i in range(r,4)) if u>>(r-1)&1 else 0)]+=x
        return tuple(o)
class Form:
    def __init__(s,c): s.x=c; s.c=[F(0)]*c.no
    def a(s,r,m,val): 
        if val: s.c[s.x.L[r][m]]+=val
    def const(s,val): s.c[s.x.ONE]+=F(val)/K
def ints(x,n,lo=0):
    need(isinstance(x,list) and len(x)==n and all(isint(i) and i>=lo for i in x),'int list %r'%(x,)); return tuple(x)
def fields(o,names): need(set(o)==set(names),'fields %r'%sorted(o))
# ------------------------------------------------ rows: add y*row to f
def rP(c,f,o,y):
    fields(o,['f','a','c','y']); a=ints(o['a'],8); k=ints(o['c'],8); need(a in c.t3 and all(p<=q for p,q in zip(k,a)),'P')
    den=1
    for q in range(8): den*=C(a[q],k[q])
    for m in c.ext[a]:
        h=m[8:]; A=B=1
        for q in range(8): A*=C(a[q]-h[q],k[q]-h[q]); B*=C(a[q]-h[q],k[q])
        f.a(4,m,y*F(A+B,den))
    f.a(3,a,-y)
def rD(c,f,o,y):
    fields(o,['f','a','r','y']); a=ints(o['a'],8); r,=ints(o['r'],1); need(a in c.t3 and r<8 and a[r]>=1,'D')
    for m in c.ext[a]: f.a(4,m,y*F(m[8+r],a[r]))
    f.a(3,a,-y*c.dmin)
def rC(c,f,o,y):
    fields(o,['f','a','r','y']); a=ints(o['a'],8); r,t=ints(o['r'],2); need(a in c.t3 and r<8 and t<8,'C'); den=a[r]*(a[t]-(r==t)); need(den>0,'C0')
    for m in c.ext[a]: f.a(4,m,y*F(m[8+r]*(m[8+t]-(r==t)),den))
    f.a(3,a,-y)
def rdist(c,f,o,y):
    fields(o,['f','m','y']); m=ints(o['m'],16); need(m in c.can,'dist'); g=tuple(m[q]+m[q+8] for q in range(8)); W=1
    for q in range(8): W*=C(g[q],m[q+8])
    f.a(3,g,y*W); f.a(4,m,-y)
def rpath(c,f,o,y):
    fields(o,['f','i','b','w','y']); i=o['i']; need(isint(i) and 0<=i<=5 and c.v-10+i>=0,'path i'); b=ints(o['b'],4); w=o['w']; need(isinstance(w,list) and all(isint(l) and 0<=l<4 for l in w),'word')
    D=(c.v-10+i,5-i,5-i,i); z=[b[q]+w.count(q) for q in range(4)]; need(all(z[q]<=D[q] for q in range(4)),'path z')
    for m in c.ty[2]:
        if m[3]==i: f.a(2,m,-y)
    for m in c.ty[3]:
        if m[3]+m[7]==i:
            A=B=G=1
            for q in range(4): g=m[4+q]; A*=ff(b[q],g); B*=ff(D[q]-z[q],g); G*=ff(D[q],g)
            f.a(3,m,y*F(A+B,G))
    pre=[[b[q]+w[:j].count(q) for q in range(4)] for j in range(len(w))]
    for m in c.ty[4]:
        if m[3]+m[7]+m[11]+m[15]==i and sum(m[12:])==1:
            cc=m[12:].index(1); Dp=[D[q]-(q==cc) for q in range(4)]; tot=0; den=D[cc]
            for q in range(4): den*=ff(Dp[q],m[4+q]+m[8+q])
            for j,l in enumerate(w):
                if l==cc:
                    p=1
                    for q in range(4): p*=ff(pre[j][q],m[4+q])*ff(Dp[q]-pre[j][q],m[8+q])
                    tot+=p
            if tot: f.a(4,m,y*F(tot,den))
def group(h,swap):
    G=[]
    for p in itertools.permutations(range(h)):
        g=[sum((U>>t&1)<<p[t] for t in range(h)) for U in range(1<<h)]
        G.append(tuple(g+[x+(1<<h) for x in g]))
        if swap: G.append(tuple([x+(1<<h) for x in g]+g))
    return G
def covpoly(c,o):
    fields(o,['f','h','s','p','y']); h,s=o['h'],o['s']; need(isint(h) and isint(s) and 1<=h<=3 and s>=1 and c.v-h-s>=1,'cov hs')
    b=c.v-h-s; G=group(h,s==b); q=collections.defaultdict(F)
    for e in o['p']:
        need(isinstance(e,list) and len(e)==2 and len(e[0])<=4 and all(isint(x) and 0<=x<2<<h for x in e[0]),'cov p'); x=num(e[1])/len(G)
        for g in G: q[tuple(g[t] for t in e[0])]+=x
    return h,s,b,q
def covexp(c,f,h,s,q,only0=False):
    v=c.v; den=ff(v,h)*C(v-h,s); H=1<<h
    lc=1
    for x in q.values(): 
        from math import gcd
        lc=lc*x.denominator//gcd(lc,x.denominator)
    qi={k:int(x*lc) for k,x in q.items() if x}
    for r in range(1 if only0 else 5):
        for m in c.ty[r]:
            tot=0
            def leaf(mp,w,U):
                nonlocal tot
                reg=[(u,x) for u,x in enumerate(mp) if x and u]
                for col in itertools.product((0,1),repeat=r):
                    B=sum(col[i]<<i for i in range(r)); red=0; ok=True
                    for u,x in reg:
                        z=u&B
                        if z==0: red+=x
                        elif z!=u: ok=False; break
                    if not ok or red>s or s-red>mp[0]: continue
                    k=qi.get(tuple(U[i]+H*col[i] for i in range(r)))
                    if k: tot+=k*w*C(mp[0],s-red)
            def rec(t,mp,w,U):
                if t==h: leaf(mp,w,U); return
                for u in range(1<<r):
                    if mp[u]:
                        n=list(mp); n[u]-=1; rec(t+1,n,w*mp[u],[U[i]+((u>>i&1)<<t) for i in range(r)])
            rec(0,list(m),1,[0]*r)
            if tot:
                if r==0: f.const(F(tot,den*lc))
                else: f.a(r,m,F(tot,den*lc))
def rbr(c,f,o,y,br):
    fields(o,['f','t','j','y']); need(br is not None,'br without branch'); t,j=o['t'],o['j']; a,b=br
    need(isint(t) and isint(j) and t in(0,1,2) and -1<=j<=5 and (t or j==-1),'br'); ci=lambda i:i*(i-1)//2
    for m in c.ty[2]:
        i=m[3]
        if t==0: f.a(2,m,y*(a+b)*ci(i))
        elif j==-1: f.a(2,m,y*(ci(i) if t==1 else -ci(i)))
        elif i==j: f.a(2,m,y*(-a if t==1 else b))
    if t==0: f.const(-y*a*b)
    elif j==-1: f.const(-y*a if t==1 else y*b)
    if j>=0 or t==0:
        for m in c.ty[4]:
            i=m[3]+m[7]+m[11]+m[15]; k=sum(m[12:])
            if t==0: f.a(4,m,-y*ci(i)*ci(k))
            elif k==j: f.a(4,m,y*(ci(i) if t==1 else -ci(i)))
# ------------------------------------------------ blocks
def readY(Y,keyok):
    Z=collections.defaultdict(F); need(isinstance(Y,list),'Y')
    for e in Y:
        need(len(e)==2,'Y entry'); w=num(e[0]); need(w>=0,'omega<0'); z=collections.defaultdict(int)
        for kk in e[1]:
            need(len(kk)==2 and isint(kk[1]),'z'); k=tuple(kk[0]) if isinstance(kk[0],list) else kk[0]; need(keyok(k),'key %r'%(k,)); need(k not in z,'dup key'); z[k]=kk[1]
        it=list(z.items())
        for p,a in it:
            wa=w*a
            for q,b in it: Z[p,q]+=wa*b
    return Z
occ=lambda k: isinstance(k,tuple) and len(k)==4 and all(isint(x) and x>=0 for x in k) and sum(k)==5
def bA(c,f,o):
    fields(o,['f','d','R','Y']); d=ints(o['d'],4); R=o['R']; need(d in c.t2 and isinstance(R,list) and len(set(R))==len(R) and all(isint(q) and 0<=q<4 and d[q]>=1 for q in R),'A')
    Z=readY(o['Y'],occ)
    for m in c.ext2[d]:
        x=tuple(m[4+q]+m[12+q] for q in range(4)); y=tuple(m[8+q]+m[12+q] for q in range(4)); z=Z.get((x,y))
        if z:
            n=dn=1
            for q in R: n*=m[12+q]*d[q]-x[q]*y[q]; dn*=d[q]
            f.a(4,m,z*F(n,dn))
def Kn(n,d,x,y,t):
    return F(sum((-1)**(n-a)*C(n,a)*ff(t,a)*ff(d-x-y+t,a)*ff(x-t,n-a)*ff(y-t,n-a) for a in range(n+1)),ff(d,2*n))
def bG1(c,f,o):
    fields(o,['f','d','n','Y']); d=ints(o['d'],4); n=ints(o['n'],4); need(d in c.t2 and all(2*n[q]<=d[q] for q in range(4)),'G1'); Z=readY(o['Y'],occ)
    for m in c.ext2[d]:
        x=tuple(m[4+q]+m[12+q] for q in range(4)); y=tuple(m[8+q]+m[12+q] for q in range(4)); z=Z.get((x,y))
        if z:
            for q in range(4): z*=Kn(n[q],d[q],x[q],y[q],m[12+q])
            f.a(4,m,z)
def bB0(c,f,o):
    fields(o,['f','Y']); Z=readY(o['Y'],lambda k:isint(k) and 0<=k<=5)
    for m in c.ty[4]: f.a(4,m,Z.get((m[3]+m[7]+m[11]+m[15],sum(m[12:])),0))
def bB1(c,f,o):
    fields(o,['f','Y']); Z=readY(o['Y'],lambda k:isinstance(k,tuple) and len(k)==2 and isint(k[0]) and isint(k[1]) and 0<=k[0]<=5 and k[1] in(0,1))
    for m in c.ty[4]:
        i=m[3]+m[7]+m[11]+m[15]; j=sum(m[12:])
        for p in(0,1):
            for q in(0,1):
                z=Z.get(((i,p),(j,q)))
                if z:
                    cap=sum(m[u] for u in range(16) if u&3==(1 if p else 3) and u>>2==(1 if q else 3))
                    f.a(4,m,z*(cap-F((5-i if p else i)*(5-j if q else j),c.v)))
def cblocks(c,f,bl,tl=None,nslot=None):
    """loc and panel through blk.cpp"""
    if not bl: return
    out=[]; meta=[]
    for o in bl:
        if o['f']=='loc':
            fields(o,['f','s','e','R','mode','Y']); s,e,R,mode=o['s'],o['e'],o['R'],o['mode']; need(all(map(isint,(s,e,mode))) and mode in(0,1),'loc'); sz=(c.v-5-s+e,5-e,s-e,e)
            need(min(sz)>=0 and len(set(R))==len(R) and all(isint(q) and 0<=q<4 and sz[q]>=1 for q in R),'loc sizes'); need(mode==0 or s in(1,2),'loc mode1')
            kap=1 if mode==0 or s==2 else c.dmin
            Z=readY(o['Y'],occ); enc=lambda k:k[0]+6*k[1]+36*k[2]+216*k[3]; head='loc %d %d %d %d %d %s'%(s,e,mode,kap,len(R),' '.join(map(str,R)))
        else:
            fields(o,['f','h','s','Y']); h,s=o['h'],o['s']; need(isint(h) and isint(s) and 1<=h<=7 and s>=0 and c.v-h-s>=0,'panel')
            Z=readY(o['Y'],lambda k:isinstance(k,tuple) and len(k)==2 and isint(k[0]) and isint(k[1]) and 0<=k[1]<1<<h and 0<=k[0]<=5); enc=lambda k,h=h:(k[0]<<h)+k[1]; head='panel %d %d'%(h,s)
        ks=sorted({p for p,_ in Z}); den=1
        from math import gcd
        for z in Z.values(): den=den*z.denominator//gcd(den,z.denominator)
        meta.append(den); out.append(head+'\n%d %s\n'%(len(ks),' '.join(str(enc(k)) for k in ks))+' '.join(str(int(Z.get((p,q),0)*den)) for p in ks for q in ks))
    if tl is None: tl=[(r,c.L[r][m],m) for r in(2,3,4) for m in c.ty[r]]; nslot=c.no
    inp='%d %d %d\n'%(c.v,nslot,len(tl))+'\n'.join('%d %d %s'%(r,s,' '.join(map(str,m+(0,)*(16-len(m))))) for r,s,m in tl)+'\n%d\n'%len(out)+'\n'.join(out)+'\n'
    res=subprocess.run([HERE+'/blk_new'],input=inp,capture_output=True,text=True); need(res.returncode==0,'blk '+res.stderr)
    lines=res.stdout.strip().split('\n'); need(len(lines)==len(out),'blk out')
    for dn,l in zip(meta,lines):
        l=l.split(); D=int(l[0])*dn
        for i,x in enumerate(l[1:]):
            if x!='0': f.c[i]+=F(int(x),D)
def nofloat(x): raise ValueError('float '+x)
def covexp2(c,f,h,s,q):
    from math import gcd
    covexp(c,f,h,s,{k:x for k,x in q.items() if not k},only0=True); lc=1
    for x in q.values(): lc=lc*x.denominator//gcd(lc,x.denominator)
    def code(k):
        t=0
        for a in k: t=16*t+a
        return t
    it=['%d %d %d'%(len(k),code(k),int(x*lc)) for k,x in q.items() if k]; tl=[(r,c.L[r][m],m) for r in(1,2,3,4) for m in c.ty[r]]
    inp='%d %d %d\n'%(c.v,c.no,len(tl))+'\n'.join('%d %d %s'%(r,t,' '.join(map(str,m+(0,)*(16-len(m))))) for r,t,m in tl)+'\n1\ncov %d %d %d\n'%(h,s,len(it))+'\n'.join(it)+'\n'
    r=subprocess.run([HERE+'/blk_new'],input=inp,capture_output=True,text=True); need(r.returncode==0,'cov '+r.stderr); l=r.stdout.split(); need(len(l)==1+c.no,'cov out')
    for i,x in enumerate(l[1:]): f.c[i]+=F(int(x),int(l[0])*lc)
def evaluate(path,dump=None):
    t0=time.time(); o=json.load(open(path),parse_float=nofloat,parse_constant=nofloat)
    need(set(o)-{'branch'}=={'format','v','K','covering','eq','rows','blocks'} and o['format']=='m5-42/1' and o['K']==K,'head'); v=o['v']; cov=o['covering']; need(isint(v) and 17<=v<=29 and type(cov) is bool and (v>17 or not cov),'v/covering')
    br=o.get('branch'); 
    if 'branch' in o: br=ints(br,2); need(br[0]<=br[1],'branch')
    c=Ctx(v); c.dmin=-(-(v-1)//4)
    need(c.ntypes==[1,6,150,{17:15759,18:15784,19:15790}.get(v,15791)] and c.no=={17:1056,18:1060,19:1061}.get(v,1062),'counts')
    f=Form(c); pol=collections.defaultdict(lambda:collections.defaultdict(F)); covs=[]
    for s,mu in o['eq']:
        s=ints(s,8); need(s in c.t3,'eq'); mu=num(mu)
        for m in c.ext[s]: f.a(4,m,mu)
        f.a(3,s,-K*mu)
    fam={'P':rP,'D':rD,'C':rC,'dist':rdist,'path':rpath}
    for r in o['rows']:
        y=num(r['y']); need(y>=0,'y<0'); n=r['f']; need(cov or n not in('C','D','cov'),'needs covering')
        if n=='br': rbr(c,f,r,y,br)
        elif n=='cov':
            h,s,b,q=covpoly(c,r)
            for k,x in q.items(): pol[h,s][k]+=y*x
            if y>0: covs.append((h,s,b,q))
        else: need(n in fam,'family '+n); fam[n](c,f,r,y)
    for (h,s),q in pol.items(): covexp2(c,f,h,s,q)
    cb=[]
    for b in o['blocks']:
        n=b['f']
        if n in('loc','panel'): need(cov or n=='panel' or b['mode']==0,'loc cov'); cb.append(b)
        else: {'A':bA,'B0':bB0,'B1':bB1,'G1':bG1}[n](c,f,b)
    cblocks(c,f,cb)
    V=K*f.c[c.ONE]+sum(x*ff(K,c.d[i]) for i,x in enumerate(f.c) if i!=c.ONE and x>0)
    if dump: dump[:]=[c,f,covs]
    return V,br,v,covs,time.time()-t0
if __name__=='__main__':
    for p in sys.argv[1:]:
        V,br,v,covs,t=evaluate(p); print(os.path.basename(p),'v',v,'branch',br,'VALUE',V,'~%.12e'%float(V),'NEG' if V<0 else 'NOT NEG','%.0fs'%t,flush=True)
