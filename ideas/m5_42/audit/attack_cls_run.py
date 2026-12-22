"""every cover polynomial with y > 0 in the certificates, through naive.cpp; the G-average is expanded here, not taken from check41.   naive.py h-list maxsupport"""
import sys, os, json, math, itertools, subprocess; from fractions import Fraction as F; from collections import defaultdict
here=os.path.dirname(os.path.abspath(__file__)); hs=[int(x) for x in sys.argv[1]]; ms=sys.argv[2]
for v in range(18,30):
    for i,r in enumerate(json.load(open("%s/../certs/c_%d_41.json"%(here,v)))["rows"]):
        if r["f"]!="cov" or r["h"] not in hs or F(r["y"])<=0: continue
        h,s=r["h"],r["s"]; b=v-h-s; H=1<<h; N=41-math.ceil(F(s*b,6)); q=defaultdict(F); G=[]
        for pi in itertools.permutations(range(h)):
            for ex in ((0,1) if s==b else (0,)):
                G.append([(sum(1<<pi[t] for t in range(h) if (c%H)>>t&1)+H*((c//H)^ex)) for c in range(2*H)])
        for k,x in r["p"]:
            for g in G: q[tuple(sorted(g[c] for c in k))]+=F(x)
        D=math.lcm(*(x.denominator for x in q.values())) if hasattr(math,"lcm") else 1; q={k:x*D for k,x in q.items() if x}; assert all(x.denominator==1 for x in q.values()); g=math.gcd(*(int(x) for x in q.values())); q={k:int(x)//g for k,x in q.items()}
        assert sum(abs(x)*N**len(k) for k,x in q.items())<2**126
        out=subprocess.run([here+"/cls_enum",ms],input="%d %d %d\n"%(h,N,len(q))+"\n".join(" ".join(map(str,(len(k),)+k+(x,))) for k,x in q.items()),capture_output=True,text=True).stdout
        print("v",v,"row",i,"h",h,"s",s,"b",b,"N",N,"|G|",len(G),"monomials",len(q),out.strip(),flush=True)
