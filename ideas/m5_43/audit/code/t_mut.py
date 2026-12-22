import json,sys,copy,random; sys.dont_write_bytecode=True
from fractions import Fraction as F
import check42 as C
rng=random.Random(3); 
C.cov_test=lambda *a,**k:None          # only the VALUE is studied here; positivity of p is tested elsewhere
def run(c):
    open('forged/mut.json','w').write(json.dumps(c))
    try: v,cov,br,val=C.check('forged/mut.json'); return val
    except C.Reject as e: return 'REJECT '+str(e)[:110]
def show(n,r,base): print('  %-34s %s'%(n, r if isinstance(r,str) else ('%s  %.4e  delta %.3e'%('ACC' if r<0 else 'rej',r,r-base) if r!=base else 'UNCHANGED')),flush=True)
def bump(x): return str(F(x)*F(1001,1000)) if F(x) else 1
for f in sys.argv[1:]:
    c0=json.load(open('certs/'+f)); base=run(c0); print(f,'%.6e'%base,flush=True)
    M=lambda: copy.deepcopy(c0)
    c=M(); i=rng.randrange(len(c['eq'])); c['eq'][i][1]=bump(c['eq'][i][1]); show('eq mu',run(c),base)
    for fam in sorted({o['f'] for o in c0['rows']}):
        c=M(); o=rng.choice([o for o in c['rows'] if o['f']==fam]); o['y']=bump(o['y']); show('y '+fam,run(c),base)
    for fam in sorted({o['f'] for o in c0['blocks']}):
        c=M(); o=rng.choice([o for o in c['blocks'] if o['f']==fam]); t=rng.choice(o['Y']); t[0]=bump(t[0]); show('omega '+fam,run(c),base)
        c=M(); o=rng.choice([o for o in c['blocks'] if o['f']==fam]); t=rng.choice(o['Y']); e=rng.choice(t[1]); e[1]+=1+abs(e[1])//50; show('z '+fam,run(c),base)
    if any(o['f']=='cov' for o in c0['rows']):
        c=M(); o=[o for o in c['rows'] if o['f']=='cov'][0]; q=rng.choice([q for q in o['p'] if len(q[0])==3]); q[1]=bump(q[1]); show('cov coefficient',run(c),base)
        c=M(); o=[o for o in c['rows'] if o['f']=='cov'][0]; q=rng.choice([q for q in o['p'] if len(q[0])==3]); q[0][0]^=1; show('cov exponent',run(c),base)
        c=M(); o=[o for o in c['rows'] if o['f']=='cov'][0]; o['s']-=1; show('cov s-1',run(c),base)
        c=M(); c['covering']=False; show('covering false',run(c),base)
    if 'branch' in c0:
        a,b=c0['branch']
        for n,br in (('b+1',[a,b+1]),('b-1',[a,b-1]),('a+1',[a+1,b]),('a-1',[a-1,b]),('b+100',[a,b+100]),('b=17640',[a,17640]),('a=0',[0,b])):
            c=M(); c['branch']=br; show('branch '+n,run(c),base)
        c=M(); del c['branch']; show('branch removed',run(c),base)
        c=M(); 
        for o in c['rows']:
            if o['f']=='br' and o['t']: o['t']=3-o['t']
        show('br t flipped',run(c),base)
    for dv in (1,-1): c=M(); c['v']+=dv; show('v%+d'%dv,run(c),base)
    c=M(); c['K']=41; show('K 41',run(c),base)
