import sys, json, random, copy, time, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0,'../../ideas/m5_38')
import check_m5_38 as C
from ref import *
from collections import Counter; import functools; C.space=functools.lru_cache(40)(C.Space); Ref=functools.lru_cache(40)(Ref)
rng=random.Random(int(sys.argv[1])); one='14,0,0,0,0,0,0,5'; G=4; R=Ref(19,2)
L=lambda n:['%.3f'%rng.uniform(0,2) for _ in range(n)]
def order(k):
    J=5 if k else 1
    return dict(k=k,G=G,y='1/500',useV=[rng.randint(0,1) for _ in range(G)],LX=L(G),LY=L(G),L1=[L(G) for _ in range(J)],L2=[L(G) for _ in range(min(J,4))],kind=[[''.join(rng.choice('012') for _ in range(a,G)) for a in range(G)] for _ in range(min(J,4))])
def base(): return dict(v=19,K=2,dmin=5,base=[['P:%s|7,0,0,0,0,0,0,2'%one,'1'],['D:%s|7'%one,'0.01'],['DD2:14,0,0,5|3','1/300'],['T1:14,5|7,2','0.001'],['F:9,1,2','1e-4']],eq=[[[0,0,0,0,0,0,5],'0.01'],[[5,5,0,5,0,0,0],'-3e-3']],order=[order(1),order(0),order(4)])
junk=[None,True,False,-1,0,1,2,5,1.5,-0.5,'','x','0','1','-1','nan','inf','Infinity','1/0','1e3','-1e-3','-0','1_0',' 1 ','٣',[],{},[0],{'0':1},'2','0123','-1.0000001','-1','300','1e400','1e-400',10**30]
def paths(o,p=()):
    yield p
    if isinstance(o,dict):
        for k in o: yield from paths(o[k],p+(k,))
    elif isinstance(o,list):
        for i in range(len(o)): yield from paths(o[i],p+(i,))
def mutate(c):
    p=rng.choice([q for q in paths(c) if q]); o=c
    for x in p[:-1]: o=o[x]
    op=rng.random(); k=p[-1]
    if op<.55: o[k]=rng.choice(junk)
    elif op<.65 and isinstance(o,list): o.pop(k)
    elif op<.75 and isinstance(o,list): o.insert(k,copy.deepcopy(o[k]))
    elif op<.8 and isinstance(o,dict): o.pop(k)
    elif isinstance(o[k],str) and o[k]:
        s=o[k]; i=rng.randrange(len(s)); o[k]=s[:i]+rng.choice('0123456789,|:-.IPTDCF /e')+s[i+rng.randint(0,1):]
    elif isinstance(o[k],int): o[k]+=rng.choice([-1,1])
def ref_value(c):
    R_=R if (c['v'],c['K'])==(19,2) else Ref(c['v'],c['K']); assert c['dmin']==-((1-c['v'])//4); t={}
    def acc(row,y):
        for o,q in row.items(): t[o]=t.get(o,0)+y*Fr(q)
    for tag,y in c['base']: assert Fr(y)>=0; acc(R_.base(tag),Fr(y))
    for s,mu in c['eq']: acc(R_.eq(s),Fr(mu))
    for o in c['order']: assert Fr(o['y'])>=0; acc(R_.order(o),Fr(o['y']))
    return float(t.get(R_.one,0)*c['K']+sum(q*c['K']**R_.ndist(o) for o,q in t.items() if q>0 and o!=R_.one))
st=Counter(); t0=time.time(); odd=Counter(); acc=0
b0=base(); print('unmutated value',float(C.check(json.loads(json.dumps(b0),parse_float=Fr))),'mine',ref_value(b0))
while time.time()-t0<float(sys.argv[2]):
    c=base() if rng.random()<.3 else copy.deepcopy(b0)
    for _ in range(rng.choice([1,1,2])):
        try: mutate(c)
        except (TypeError,IndexError,KeyError): pass
    try: c=json.loads(json.dumps(c),parse_float=Fr,parse_constant=C.bad_constant); 
    except ValueError: continue
    if isinstance(c.get('v'),int) and c['v']>40 or isinstance(c.get('K'),int) and c['K']>10**40: continue
    try: val=C.check(c)
    except (ValueError,KeyError,IndexError,TypeError,ZeroDivisionError,OSError) as e: st['reject']+=1; continue
    except Exception as e: st['CRASH '+type(e).__name__]+=1; odd[repr(e)[:80]]+=1; continue
    st['neg' if val<0 else 'nonneg']+=1
    if val<0:
        try: w=ref_value(c)
        except Exception as e: odd['ref refuses: '+repr(e)[:90]]+=1; continue
        assert abs(w-float(val))<=1e-9*max(1,abs(w)),(c,w,float(val)); acc+=1
print(dict(st),'accepted and confirmed',acc); print(odd.most_common(12))
