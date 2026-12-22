import sys,json
sys.path.insert(0,'../../exact42/check'); import check42 as C
cert=json.load(open('../../exact42/certs/c_25_42.json')); C.cov_test=lambda *a:None
got=[]; ov=C.Ctx.value; C.Ctx.value=lambda s,c:(got.append((s,list(c))),ov(s,c))[1]
X=C.Ctx(25,42); print(float(C.evaluate(X,cert,True))); c=got[0][1]
e=[C.F(0)]*X.n; C.fold_rows(X,[(C.F(cert['rows'][788]['y']),C.row_cov(X,3,11,[((1,6,11,13),C.F(1))]))],e)
nz=[o for o in range(X.n) if e[o]]; print('orbits hit by the monomial',len(nz),'with c>0',sum(c[o]>0 for o in nz),'max shift',float(max(e)),'closest c',float(max(c[o] for o in nz)))
print('orbits with c>0:',sum(x>0 for x in c))
