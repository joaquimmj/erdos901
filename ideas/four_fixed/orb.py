"""Orbits of m-tuples of balanced cuts (sizes floor(v/2)) under relabelling, order of the cuts and complements (even v)."""
import itertools
def comps(t,k):
    if k==1: yield (t,); return
    for a in range(t+1):
        for r in comps(t-a,k-1): yield (a,)+r
def orbits(v,m,distinct=True):
    N=1<<m; h=v//2; out=set(); flips=range(N) if v%2==0 else (0,)
    maps=[tuple(sum(((j^f)>>p[b]&1)<<b for b in range(m)) for j in range(N)) for p in itertools.permutations(range(m)) for f in flips]
    def rec(j,left,s,c):
        if j==N:
            if left==0 and all(x==h for x in s): yield tuple(c)
            return
        for a in range(left+1):
            t=[x+(a if j>>b&1 else 0) for b,x in enumerate(s)]
            if max(t)>h: break
            yield from rec(j+1,left-a,t,c+[a])
    for a in range(v+1):
        for c in rec(1,v-a,[0]*m,[a]):
            if distinct and any(sum(c[j] for j in range(N) if (j>>x^j>>y)&1) in ((0,v) if v%2==0 else (0,)) for x in range(m) for y in range(x)): continue
            out.add(min(tuple(c[i] for i in q) for q in maps))
    return sorted(out)
if __name__=="__main__":
    for v in range(13,21): print(v,len(orbits(v,2)),len(orbits(v,3)))
