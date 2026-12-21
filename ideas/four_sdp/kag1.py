"""Scan: for each order v, manuscript squares ('a') then every isotypic block ('f'), at m edges.  usage: kag1.py m budget_min sets v..."""
import sys, time, pickle
from run import *
m = float(sys.argv[1]); T0 = time.time(); bud = 60 * float(sys.argv[2]); os.makedirs('out', exist_ok=True); store = {}
for S in sys.argv[3].split(','):
    for v in map(int, sys.argv[4:]):
        if time.time() - T0 > bud: print('budget'); sys.exit()
        fam, sel, kw = {'a': ('PLOGH', aziz, {}), 'f': ('PLOQGIJBH', lambda k: True, {}), 'f1': ('PLOQGIJBH', lambda k: True, dict(sl=1)), 'f5': ('PLOQGIJBH', lambda k: True, dict(hmax=5))}[S]
        if v < 22: fam = fam.replace('G', '').replace('I', '').replace('J', '')
        try: M, p, ty, B, Gr = solve(5, v, m, sel, fam, '/tmp/g4', rounds=5, paths=store.get(v), **kw)
        except Exception as e: print(v, S, 'FAILED', repr(e), flush=True); continue
        store[v] = p; W = sorted(M.weights().items(), key=lambda t: -t[1])
        print(f'RESULT v={v} m={m} set={S} tau={M.tau:.5e} gap={M.gap:.1e}', 'EXCLUDED (floating)' if M.tau - 2 * M.gap > 1e-6 and M.res < 1e-6 else 'open', '%.0fs' % (time.time() - T0)); print('   ', ' '.join(f'{k.replace(" ","_")}:{w:.3f}' for k, w in W[:45] if w > 5e-4), flush=True)
        pickle.dump(dict(v=v, m=m, S=S, x=M.x, paths=p, tau=M.tau, gap=M.gap, W=W, x0=M.x0), open(f'out/{S}-{v}-{m:g}.pkl', 'wb'))
