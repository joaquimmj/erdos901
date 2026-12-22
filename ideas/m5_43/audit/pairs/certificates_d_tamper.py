# (d) altered certificates through check42.check(); cov_test results and the block part of the vector are cached (keyed by all their inputs), nothing else is changed
import sys,json,copy,os,tempfile,time
sys.path.insert(0,'SCRATCH/m38lp/exact42/check')
import check42 as C
base=json.load(open('SCRATCH/m38lp/exact42/certs/c_25_42.json'))
ct=C.cov_test; cache={}
def cov_test(*a):
    k=(a[0],a[1],a[2],tuple(a[3]))+a[4:]
    if k not in cache: cache[k]=ct(*a)
    return cache[k]
C.cov_test=cov_test
fb=C.fold_blocks; bc={}
def fold_blocks(X,bl,c):
    k=repr((X.v,X.K,[(b[0],b[1],b[2],sorted(b[3].items())) for b in bl]))
    if k not in bc:
        z=[C.F(0)]*X.n; fb(X,bl,z); bc[k]=z
    for i,x in enumerate(bc[k]): c[i]+=x
C.fold_blocks=fold_blocks
ctx=C.Ctx; cc={}
C.Ctx=lambda v,K: cc.setdefault((v,K),ctx(v,K)) if (v,K) not in cc else cc[v,K]
def run(name,fn):
    d=copy.deepcopy(base); r=fn(d); d=r if r is not None else d
    with open('t.json','w') as fh: json.dump(d,fh)
    t=time.time()
    try: v,cov,val=C.check('t.json'); out=('ACCEPT' if val<0 else 'REFUSED value>=0')+' VALUE %.9e'%val+(' same' if val==ref.get('v') else ' changed'); ref.setdefault('v',val)
    except C.Reject as e: out='REFUSED: '+str(e)[:200]
    print('%-55s %s  (%.0fs)'%(name,out,time.time()-t),flush=True)
ref={}
R=788
def setf(f,x,i=R): return lambda d: d['rows'][i].__setitem__(f,x)
def term(fn): 
    return lambda d: fn(d['rows'][R]['p'])
run('unaltered',lambda d:None)
run('h 3->2',setf('h',2)); run('h 3->1',setf('h',1)); run('h 3->4',setf('h',4)); run('s 11->0',setf('s',0)); run('s 11->22',setf('s',22)); run('s "11"',setf('s','11'))
run('y -> -y',setf('y','-1')); run('y -> 0',setf('y',0)); run('y float',setf('y',1.5))
run('covering false',lambda d:d.__setitem__('covering',False)); run('K 43',lambda d:d.__setitem__('K',43))
run('extra field N',setf('N',5))
def neg(j):
    def f(p): p[j][1]=(-p[j][1] if isinstance(p[j][1],int) else '-'+p[j][1])
    return f
p=base['rows'][R]['p']; j4=max(range(len(p)),key=lambda j:(len(p[j][0])==4,abs(int(p[j][1])))); j1=[j for j,x in enumerate(p) if len(x[0])==1][0]
print('largest quartic',p[j4],'linear',p[j1])
run('sign of largest quartic coefficient',term(neg(j4)))
run('sign of linear coefficient',term(neg(j1)))
run('sign of constant (makes p larger)',term(neg(0)))
def add(j,x):
    def f(p): p[j][1]=p[j][1]+x
    return f
MIN=int(sys.argv[1])            # exact minimum of p over admissible X found by full.cpp for this row
run('constant - min p (should pass the cover test)',term(add(0,-MIN)))
run('constant - min p - 1 (must be refused)',term(add(0,-MIN-1)))
run('constant +1',term(add(0,1)))
run('quartic +1',term(add(j4,1)))
run('s 11->10',setf('s',10))
run('v 25->24',lambda d:d.__setitem__('v',24))
