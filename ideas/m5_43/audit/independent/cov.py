"""cov rows: list distinct polynomials, bound, run pos"""
from ev import *
from math import gcd
def prep(path):
    o=json.load(open(path)); c=Ctx.__new__(Ctx); c.v=o['v']; res={}
    for r in o['rows']:
        if r['f']!='cov' or num(r['y'])==0: continue
        h,s,b,q=covpoly(c,r); lc=1
        for x in q.values(): lc=lc*x.denominator//gcd(lc,x.denominator)
        N=K-(-(-s*b//6)); mx=[0]*5; mono=collections.defaultdict(int)
        for k,x in q.items(): mx[len(k)]=max(mx[len(k)],abs(int(x*lc))); mono[tuple(sorted(k))]+=int(x*lc)
        bd=sum(m*N**i for i,m in enumerate(mx)); need(bd<2**62,'overflow'); need(all(-2**63<x<2**63 for x in mono.values()),'coef')
        res[h,s,b,N,tuple(sorted(mono.items()))]=bd
    return res
def text(key,N=None):
    h,s,b,n,mono=key; return '%d %d %d %d %d %d\n'%(h,K,s,b,n if N is None else N,len(mono))+'\n'.join('%d %s %d'%(len(k),' '.join(map(str,k)),x) for k,x in mono)+'\n'
def peval(key,X):
    t=0
    for k,x in key[4]:
        for c in k: x*=X[c]
        t+=x
    return t
def admissible(key,X):  # own direct test
    h,s,b,N,_=key; H=1<<h
    if sum(X)>N: return False
    for col in itertools.product((0,1),repeat=h):   # 1 = red
        if not any(X[U] and all(col[t] for t in range(h) if U>>t&1) or X[H+U] and not any(col[t] for t in range(h) if U>>t&1) for U in range(H)): return False
    for st in itertools.product((0,1,2),repeat=h):  # 0 none 1 red 2 blue
        A=st.count(1);B=st.count(2);l=0
        for U in range(H):
            f=[st[t] for t in range(h) if U>>t&1]; o=5-len(f)
            l+=X[U]*(6-(o+f.count(1))*f.count(2))+X[H+U]*(6-f.count(1)*(o+f.count(2)))
        if l>6*K-(s+A)*(b+B): return False
    return True
if __name__=='__main__':
    import hashlib
    for p in sys.argv[2:]:
        for key,bd in prep(p).items():
            t=text(key); fn='cov_%s.txt'%hashlib.sha1(t.encode()).hexdigest()[:10]; open(HERE+'/'+fn,'w').write(t); print(os.path.basename(p),fn,key[:4],'bound/2^62 %.2g'%(bd/2**62),flush=True)
            if sys.argv[1]=='run':
                t0=time.time(); r=subprocess.run([HERE+'/pos','1','1','0','1'],input=t,capture_output=True,text=True); print('  ',r.stdout.strip(),r.stderr,'rc',r.returncode,'%.0fs'%(time.time()-t0),flush=True)
