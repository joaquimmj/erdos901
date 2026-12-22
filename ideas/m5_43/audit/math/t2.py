import sys; sys.argv=['x','5']
from t import *
import json,glob
# 1. test vectors of section 8
v=23
m=(11,1,1,1,2,1,1,0,1,1,1,1,1,0,0,0); a=(12,2,2,2,3,1,1,0)
T=[None,{},{},{a:1},{m:1}]
co=lambda f,k:dict(f)[k]
print('P',co(f_P(T,a,(5,1,1,1,1,1,1,0)),m)==F(19,288),'D',co(f_D(T,a,0,6),m)==F(1,12),'C',co(f_C(T,a,0,1),m)==F(1,24))
p=f_path(T,23,2,(6,1,1,0),(0,0,1)); p=dict(p); print('path',p.get(m)==F(89,49140),p.get(a)==F(2,91),p)
T2=[None,{},{(14,4,4,1):1},{a:1},{m:1}]
print('cov',[list(f_mono(T2,23,2,10,k))[0][1]==x for k,x in [((1,5),F(1,7429)),((0,1,2),F(3,7436429)),((0,1,2,3),F(1,178474296))]])
print('A',dict(b_A(T,(15,3,3,2),R=(0,1)))=={((3,1,1,0),(2,1,1,1)):F(-1,5)},'G1',dict(b_A(T,(15,3,3,2),n=(2,1,0,0)))=={((3,1,1,0),(2,1,1,1)):F(11,49140)})
print('B1',dict(b_B1(T,23)))
T4=[None,{},{},{},{m:1}]
M=clean(b_loc(T4,23,11,2,(1,),0,1)); print('loc',len(M),sum(M.values())==F(-7,1020),M[(0,1,3,1),(0,1,4,0)]==F(-1,26520))
M=clean(b_loc(T4,23,2,1,(),1,1)); print('loc1',len(M),sum(M.values())==F(1,15),M[(2,1,1,1),(4,1,0,0)]==F(1,90))
M=clean(b_panel(T4,23,2,10)); print('panel',len(M),sum(M.values())==F(43,104006),M[(0,1),(1,0)]==F(5,2704156))
print('ORB',ck.Ctx(23,42).size[ck.Ctx(23,42).orb[m]])
# 2. my formulas against the checker's at the parameters of the real certificates, all types
n=Counter()
for f in sorted(glob.glob('SCRATCH/m38lp/exact42/certs/*.json')):
    d=json.load(open(f)); v=d['v']; X=ck.Ctx(v,42); assert X.counts()==ck.COUNTS[v]
    TT=[None]+[dict.fromkeys(X.types[r],1) for r in range(1,5)]
    ext=X.ext3
    def same(name,A,B):
        n[name]+=1
        A2=defaultdict(F);B2=defaultdict(F)
        for k,x in A: A2[k]+=x
        for k,x in B: B2[k]+=x
        if clean(A2)!=clean(B2): print('DIFF',f,name)
    rows=d['rows']
    by=defaultdict(list)
    for r in rows: by[r['f']].append(r)
    for fam,l in by.items():
        for r in rnd.sample(l,min(len(l),12)):
            if fam in 'PCD':
                A=tuple(r['a']); Tl=[None,{},{},{},dict.fromkeys(ext[A],1)]
            if fam=='P': same(fam,f_P(Tl,A,tuple(r['c'])),ck.row_P(X,A,tuple(r['c'])))
            if fam=='D': same(fam,f_D(Tl,A,r['r'][0],-(-(v-1)//4)),ck.row_D(X,A,r['r'][0]))
            if fam=='C': same(fam,f_C(Tl,A,*r['r']),ck.row_C(X,A,*r['r']))
            if fam=='path': same(fam,f_path(TT,v,r['i'],r['b'],r['w']),ck.row_path(X,r['i'],tuple(r['b']),tuple(r['w'])))
            if fam=='br': same(fam,f_br(TT,r['t'],r['j'],*d['branch']),ck.row_br(X,r['t'],r['j'],*d['branch']))
            if fam=='cov':
                for k,_ in rnd.sample(r['p'],min(25,len(r['p']))): same(fam,f_mono(TT,v,r['h'],r['s'],tuple(k)),ck.row_cov(X,r['h'],r['s'],[(tuple(k),F(1))]))
print(dict(n))
print('cov rows (v,h,s):',[(json.load(open(f))['v'],r['h'],r['s']) for f in sorted(glob.glob('SCRATCH/m38lp/exact42/certs/*.json')) for r in json.load(open(f))['rows'] if r['f']=='cov'])
print('panel:',[(json.load(open(f))['v'],r['h'],r['s']) for f in sorted(glob.glob('SCRATCH/m38lp/exact42/certs/*.json')) for r in json.load(open(f))['blocks'] if r['f']=='panel'])
