import json,glob,collections
from math import comb
for f in sorted(glob.glob('certs/*.json')):
    c=json.load(open(f)); 
    print(f,{k:c[k] for k in c if k not in('eq','rows','blocks')},'eq',len(c['eq']),set(type(x[1]).__name__ for x in c['eq']), c['eq'][0][1] if c['eq'] else '')
    r=collections.Counter(x['f'] for x in c['rows']); print('  rows',dict(r))
    for x in c['rows']:
        if x['f']=='cov': print('   cov',x['h'],x['s'],len(x['p']),'maxdeg',max(len(k) for k,_ in x['p']),'N',42-(-(x['s']*(c['v']-x['h']-x['s']))//-6 if 0 else -((-x['s']*(c['v']-x['h']-x['s']))//6)),str(x['p'][0][1])[:40],str(x['y'])[:30])
        if x['f'] =='br': print('   br',x['t'],x['j'],str(x['y'])[:40])
    bb=collections.defaultdict(list)
    for b in c['blocks']:
        d={k:b[k] for k in b if k not in('Y','f')}
        bb[b['f']].append((len(b['Y']),max(len(z) for _,z in b['Y']),max(abs(int(q[1])) for _,z in b['Y'] for q in z)))
        if b['f'] in('panel','loc'): print('   ',b['f'],d,bb[b['f']][-1], str(b['Y'][0][0])[:40])
    for k in bb: print('  block',k,len(bb[k]),'max rank/keys/|z|',[max(t[i] for t in bb[k]) for i in range(3)])
