import sys; sys.dont_write_bytecode=True
import check42 as C
from itertools import permutations
for v in range(17,30):
    X=C.Ctx(v,42); assert X.counts()==C.COUNTS[v]; seen={}
    for m in X.types[4]:
        ed=[[],[],[],[]]; x=0
        for u in range(16):
            for _ in range(m[u]):
                for i in range(4):
                    if u>>i&1: ed[i].append(x)
                x+=1
        assert x==v and all(len(e)==5 for e in ed)
        # canonical orbit key by brute permutation
        best=None
        for pi in permutations(range(4)):
            t=[0]*16
            for u in range(16): t[sum(1<<pi[i] for i in range(4) if u>>i&1)]=m[u]
            t=tuple(t); best=t if best is None or t<best else best
        o=X.orb[m]; assert seen.setdefault(best,o)==o
        assert X.d[o]==len({tuple(e) for e in ed})
    assert len(set(seen.values()))==len(seen)==X.n
print('types/orbits/d ok v=17..29')
