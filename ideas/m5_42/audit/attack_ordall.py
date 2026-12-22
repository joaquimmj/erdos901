"""order rows of c_25_41.json on ALL orbits: checker against the explicit count over P, y1, y2; then the mutant that forgets m_14 = 0"""
import types; from direct import *
C=json.load(open(here+"/../certs/c_25_41.json")); X=ck.Ctx(25,41); D=Direct(dict(C,rows=[r for r in C["rows"] if r["f"]=="ord"],blocks=[])); mem=orbit_members(X)
def chk(mod,X):
    c=[F(0)]*X.n; mod.fold_rows(X,[mod.read_row(X,o,True,"") for o in C["rows"] if o["f"]=="ord"],c); return c
ref=[sum((y*D.ordval(realize(m),k,*q) for r,m in mem[o] for y,k,q in D.ord),F(0)) for o in range(X.n)]; c=chk(ck,X)
print("ord, all",X.n,"orbits: mismatches",sum(a!=b for a,b in zip(c,ref)),"nonzero",sum(1 for a in ref if a))
src=open(ck.__file__).read(); a="m[7] == m[11] == m[14] == m[15] == 0:\n            yield"; assert src.count(a)==1
mod=types.ModuleType("mut"); mod.__file__=ck.__file__; exec(compile(src.replace(a,a.replace(" == m[14]","")),"mut","exec"),mod.__dict__); X2=mod.Ctx(25,41); c2=chk(mod,X2); print("mutant without m_14: differs on",sum(x!=y for x,y in zip(c2,ref)),"orbits")
