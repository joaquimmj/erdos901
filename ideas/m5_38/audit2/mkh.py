# writes the test hypergraphs H_*.txt
import random, sys, ast
src=open("../gold.py").read(); ns={}; exec("import itertools,random\n"+src[src.index("def toft"):src.index("def split")],ns)
def wr(n,v,E): E=sorted({tuple(sorted(e)) for e in E}); assert all(len(e)==5 for e in E); open(f"H_{n}.txt","w").write(f"{v} {len(E)}\n"+"\n".join(" ".join(map(str,e)) for e in E)); print(n,v,len(E),"pairs |e&f|=0..4:",[sum(len(set(a)&set(b))==i for a in E for b in E if a<b) for i in range(5)])
def rnd(v,K,mode,seed):
    random.seed(seed); E=set()
    while len(E)<K:
        if mode=="twin" and E and random.random()<.7: e=set(random.choice(sorted(E))); e.remove(random.choice(sorted(e))); e.add(random.randrange(v))
        elif mode=="tri" and E and random.random()<.7: e=set(random.sample(sorted(random.choice(sorted(E))),3))|set(random.sample(range(v),2))
        else: e=set(random.sample(range(v),5))
        if len(e)==5: E.add(tuple(sorted(e)))
    return E
wr("rand",21,rnd(21,37,"rand",1)); wr("twin",19,rnd(19,42,"twin",2)); wr("tri",20,rnd(20,37,"tri",3)); wr("dense",11,rnd(11,40,"rand",4)); E,v=ns["toft"](); wr("toft",v,E)
