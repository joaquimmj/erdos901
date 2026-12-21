import sys; sys.argv=["cmp.py","toft"]; import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open("cmp.py").read())
N=0; X={n:np.zeros(10) for n in "VWX"}
for q in "ab":
    for l in open(f"{here}/sim2_{q}.txt"):
        w=l.split()
        if w[0]=="N": N+=int(w[1])
        elif w[0] in X: X[w[0]][int(w[1])]+=float(w[2])
D=tab(0); r={}
for md in ("up","mid"): _,vv,tot,_=total(D,0,60,md); r[md]=(vv.reshape(10,6).sum(1),np.minimum(vv,tot).reshape(10,6).sum(1))
print("toft k=0 N=",N,"cell | simulated E#critical, V bound upper, mid | P(some full f starts), P(t*), min(V,F) upper, mid")
for c in range(10): print(c,*(f"{z:.6f}" for z in (X['V'][c]/N,r['up'][0][c],r['mid'][0][c])),"|",*(f"{z:.6f}" for z in (X['X'][c]/N,X['W'][c]/N,r['up'][1][c],r['mid'][1][c])))
