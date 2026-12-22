from ev import *
c=Ctx(23); c.dmin=6
m=(11,1,1,1,2,1,1,0,1,1,1,1,1,0,0,0); a=(12,2,2,2,3,1,1,0); o4=c.can[m]
print('orbit size',sum(1 for x in c.can.values() if x==o4),'d',c.d[o4], a in c.t3)
# isolate the coefficient of the ordered type m: monkeypatch
class One(Form):
    def __init__(s,r,t): s.x=c;s.r=r;s.t=t;s.v=F(0)
    def a(s,r,m,val):
        if r==s.r and m==s.t: s.v+=val
    def const(s,v): pass
def chk(name,got,exp): print(name,got,'OK' if got==F(exp) else 'MISMATCH %s'%exp)
f=One(4,m); rP(c,f,dict(f='P',a=list(a),c=[5,1,1,1,1,1,1,0],y=1),F(1)); chk('P',f.v,'19/288')
f=One(4,m); rD(c,f,dict(f='D',a=list(a),r=[0],y=1),F(1)); chk('D',f.v,'1/12')
f=One(4,m); rC(c,f,dict(f='C',a=list(a),r=[0,1],y=1),F(1)); chk('C',f.v,'1/24')
f=One(3,a); rdist(c,f,dict(f='dist',m=list(m),y=1),F(1)); chk('dist',f.v,'288')
pt=dict(f='path',i=2,b=[6,1,1,0],w=[0,0,1],y=1)
f=One(4,m); rpath(c,f,pt,F(1)); chk('path4',f.v,'89/49140')
f=One(3,a); rpath(c,f,pt,F(1)); chk('path3',f.v,'2/91')
for r,t,k,e in((2,(14,4,4,1),(1,5),'1/7429'),(3,a,(0,1,2),'3/7436429'),(4,m,(0,1,2,3),'1/178474296')):
    f=One(r,t); sv=c.ty; c.ty=[[] for _ in range(5)]; c.ty[r]=[t]; covexp(c,f,2,10,{k:F(1)}); c.ty=sv; chk('cov%d'%r,f.v,e)
d=[15,3,3,2]; e1=[[1,[[[3,1,1,0],1],[[2,1,1,1],1]]]]
def off(fn,o,k1,k2):  # single entry (k1,k2) through a patched readY
    global readY
    import ev
    sv=ev.readY; ev.readY=lambda Y,ok:{(k1,k2):F(1)} if k1 else collections.defaultdict(lambda:F(1)); 
    class DD(dict):
        def get(s,k,d=None): return F(1)
    if not k1: ev.readY=lambda Y,ok:DD()
    f=One(4,m); fn(c,f,o); ev.readY=sv; return f.v
chk('A',off(bA,dict(f='A',d=d,R=[0,1],Y=[]),(3,1,1,0),(2,1,1,1)),'-1/5')
chk('G1',off(bG1,dict(f='G1',d=d,n=[2,1,0,0],Y=[]),(3,1,1,0),(2,1,1,1)),'11/49140')
for x,y,e in(((2,0),(1,0),'-2/23'),((2,0),(1,1),'-8/23'),((2,1),(1,0),'-3/23'),(None,None,'-2/23')): chk('B1',off(bB1,dict(f='B1',Y=[]),x,y),e)
import ev
occs=[k for k in itertools.product(range(6),repeat=4) if sum(k)==5]
def cb(o,Z):
    sv=ev.readY; ev.readY=lambda Y,ok:Z
    class S: pass
    f=S(); f.c=[F(0)]; cblocks(c,f,[o],[(4,0,m)],1); ev.readY=sv; return f.c[0]
def sym(p,q,ks): Z={(x,y):F(0) for x in (p,q) for y in (p,q)}; Z[p,q]=F(1); return Z
L1=dict(f='loc',s=11,e=2,R=[1],mode=0,Y=[]); L2=dict(f='loc',s=2,e=1,R=[],mode=1,Y=[]); PN=dict(f='panel',h=2,s=10,Y=[])
al={(x,y):F(1) for x in occs for y in occs}; pk=[(i,j) for i in range(6) for j in range(4)]; al2={(x,y):F(1) for x in pk for y in pk}
chk('loc sum',cb(L1,al),'-7/1020'); chk('loc e',cb(L1,sym((0,1,3,1),(0,1,4,0),0)),'-1/26520')
chk('loc1 sum',cb(L2,al),'1/15'); chk('loc1 e',cb(L2,sym((2,1,1,1),(4,1,0,0),0)),'1/90')
chk('panel sum',cb(PN,al2),'43/104006'); chk('panel e',cb(PN,sym((0,1),(1,0),0)),'5/2704156')
for v in(17,18,19,20,29): x=Ctx(v); print(v,x.ntypes,x.no,max(x.d.values()))
