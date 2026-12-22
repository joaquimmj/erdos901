import json,sys
from collections import Counter
from fractions import Fraction as F
for f in sys.argv[1:]:
    c=json.load(open(f)); print(f,c['v'],c['K'],c['covering'],len(c['eq']))
    print(Counter(r['f'] for r in c['rows']),Counter(b['f'] for b in c['blocks']))
    v,K=c['v'],c['K']
    for i,r in enumerate(c['rows']):
        if r['f']=='cov':
            h,s=r['h'],r['s'];b=v-h-s
            print(i,'h',h,'s',s,'b',b,'N',K+(-s*b//6),'n',len(r['p']),'deg',Counter(len(k) for k,_ in r['p']),'y',float(F(r['y'])), 'sample',r['p'][:2])
