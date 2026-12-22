import json,glob,collections,os
for f in sorted(glob.glob('SCRATCH/m38lp/exact42/certs/*.json')):
    c=json.load(open(f)); r=collections.Counter(o['f'] for o in c['rows']); b=collections.Counter(o['f'] for o in c['blocks'])
    print(os.path.basename(f),c['v'],c['covering'],c.get('branch'),len(c['eq']),dict(r),dict(b))
    print('   cov', sorted((o['h'],o['s'],c['v']-o['h']-o['s'],len(o['p'])) for o in c['rows'] if o['f']=='cov'), [ (o['t'],o['j']) for o in c['rows'] if o['f']=='br'])
