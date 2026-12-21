#!/usr/bin/env python3
"""Checks on explicit hypergraphs: rows of the LP hold (with K as given), equalities hold, F >= Monte Carlo value of the event it bounds.
Usage: test_rooted.py n v file [root ...]"""
import sys, random, numpy as np
from rooted import Rooted, can
def counts(M,E,x):
    n,v=M.n,M.v; L=M.L; T=np.zeros(M.N); S=[(frozenset(e)-{x},int(x in e)) for e in E]
    for a,ma in S:
        for b,mb in S:
            ab=a&b
            for c,mc in S: k=len(ab&c); T[L.id[can((4*ma+2*mb+mc,k,len(ab)-k,len(a&c)-k,len(b&c)-k))]]+=1
    q=np.zeros(M.N)
    for t in L.ot: q[L.id[can(t)]]+=1
    return T/q      # unknown = number of ordered triples of ONE ordered type of the class
def mc(E,v,x,N=100000,seed=1):
    g=random.Random(seed); o=[u for u in range(v) if u!=x]; tot=0; crit=0
    for _ in range(N):
        g.shuffle(o); pos={u:i for i,u in enumerate(o)}; pos[x]=-1; S=[sorted((pos[u] for u in e)) for e in E]; last={}
        for s,e in zip(S,E): last.setdefault(s[-1],[]).append(frozenset(e))
        good=set(); cr=set()
        for s,e in zip(S,E):
            if s[0]<0 or s[0] not in last: continue
            cr.add(s[0]); e=frozenset(e)
            if any(len(q&e)==1 for q in last[s[0]]) and any(len(q&e)==1 for q in last.get(s[1],[])): good.add(s[0])
        tot+=len(good); crit+=len(cr)
    return tot/N,crit/N
if __name__=="__main__":
    n,v=int(sys.argv[1]),int(sys.argv[2]); E=[tuple(map(int,l.split())) for l in open(sys.argv[3]) if l.strip()]; K=len(E); deg=[sum(i in e for e in E) for i in range(v)]
    for x in (map(int,sys.argv[4:]) if len(sys.argv)>4 else [max(range(v),key=lambda i:deg[i])]):
        hh=max(sum(i in e and j in e for e in E) for i in range(v) for j in range(i)); M=Rooted(n,v,K,deg[x],0,rootmax=deg[x]==max(deg),Hm=hh); T=counts(M,E,x); eq=max(abs(e@np.r_[1.,T])/(np.abs(e).max()) for _,e in M.L.eq); f,e=M.F(T); M.crit=False; f2,_=M.F(T); m=mc(E,v,x,30000)
        print("root",x,"deg",deg[x],"eq err %.1e"%eq,"F %.4f, without crit part %.4f, MC good %.4f crit %.4f"%(f,f2,m[0],m[1]),"x used",np.round(M.X[M.use],2),"H",hh,"min codegree row %.2e"%min((M.A@T/M.sv+M.c)[[k for k,i in enumerate(M.ok) if M.L.tags[i][0] in "cqlhC" and not "," in M.L.tags[i]]]),flush=True)
