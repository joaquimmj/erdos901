#!/usr/bin/env python3
"""Separation of integrality ('moment') cuts for the rooted triple LP.  For a class of objects (vertices v != x; pairs (edge e, vertex v); pairs of vertices)
the averages of all monomials of degree <= 3 of small integer parameters are linear in the triple counts; a polynomial that is >= 0 on every
possible parameter value gives a valid row.  Classes:
 V   : v != x, parameters a = #edges at v off x, c = codeg(x,v), cubic polynomials
 E.. : (e, v) with e off/through x and v in/out of e, quadratic polynomials of (a,c)
 P   : unordered pairs {v,w} off x, parameters d_v, d_w, codeg(v,w), symmetric cubic polynomials"""
import numpy as np, highspy
from math import comb
import os, sys
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+"/../triples_lp"); from rlp import can
M3=[(i,j) for s in range(4) for i in range(s,-1,-1) for j in [s-i]]; M2=[m for m in M3 if sum(m)<=2]
class Moments:
    def __init__(s,L,dmax,Hm):
        n,v,K,W,N=L.n,L.v,L.K,L.W,L.N; cn=L.cn; id=L.id; s.cl=[]; c1=[n,n-1]; Hm=Hm or 99
        pts=[(D-c,c) for D in range(L.d0,dmax+1) for c in range(1,min(D,Hm,L.d)+1) if D-c<=K-L.d]
        # V
        R=np.zeros((len(M3),N+1)); ix={m:i for i,m in enumerate(M3)}; R[ix[0,0],0]=W; R[ix[1,0],0]=cn[0]*n; R[ix[0,1],0]=cn[1]*(n-1)
        for (m1,m2),q in (((0,0),(2,0)),((0,1),(1,1)),((1,1),(0,2))):
            for i in L.ir(m1,m2): R[ix[q],1+L.Np(m1,m2,i)]+=i
        for t in L.ot:
            q={0:(3,0),1:(2,1),3:(1,2),7:(0,3)}.get(t[0])
            if q: R[ix[q],1+id[can(t)]]+=t[1]
        s.cl.append(("V",R,np.array([[a**i*c**j for i,j in M3] for a,c in pts],float)))
        for me in (0,1):
            for inn in (1,0):
                R=np.zeros((len(M2),N+1)); ix={m:i for i,m in enumerate(M2)}; R[0,0]=cn[me]*((n-me) if inn else W-n+me)
                for m2 in (0,1):
                    for i in L.ir(me,m2): R[ix[(1,0) if m2==0 else (0,1)],1+L.Np(me,m2,i)]+=i if inn else n-m2-i
                for t in L.ot:
                    if (t[0]>>2&1)!=me: continue
                    m2,m3=t[0]>>1&1,t[0]&1
                    if m2>m3: continue                                   # (0,1) counted once: monomial a*c
                    R[ix[{0:(2,0),1:(1,1),2:(0,2)}[m2+m3]],1+id[can(t)]]+=t[1] if inn else t[4]
                P=[(a,c) for a,c in pts if not inn or (a>=1 if me==0 else c>=1)]; s.cl.append((f"E{me}{inn}",R,np.array([[a**i*c**j for i,j in M2] for a,c in P],float)))
        # P : features symmetric in (dv,dw): list of functions and their sums over ordered pairs v != w
        f=[lambda d,e,g:1,lambda d,e,g:d+e,lambda d,e,g:g,lambda d,e,g:d*d+e*e,lambda d,e,g:d*e,lambda d,e,g:g*(d+e),lambda d,e,g:g*g,lambda d,e,g:d**3+e**3,lambda d,e,g:d*e*(d+e),lambda d,e,g:g*(d*d+e*e),lambda d,e,g:g*d*e,lambda d,e,g:g*g*(d+e),lambda d,e,g:g**3]
        R=np.zeros((13,N+1)); sz=lambda m:n-m; s1=sum(cn[m]*sz(m) for m in (0,1)); R[0,0]=W*(W-1); R[1,0]=2*(W-1)*s1; R[2,0]=sum(cn[m]*sz(m)*(sz(m)-1) for m in (0,1))
        for m1 in (0,1):
            for m2 in (0,1):
                for i in L.ir(m1,m2):
                    e=1+L.Np(m1,m2,i); a,b=sz(m1),sz(m2); R[3,e]+=2*(W-1)*i; R[4,e]+=a*b-i; R[5,e]+=2*i*(a-1); R[6,e]+=i*(i-1)
        for t in L.ot:
            a,b,c=sz(t[0]>>2&1),sz(t[0]>>1&1),sz(t[0]&1); k,ab,ac,bc=t[1],t[1]+t[2],t[1]+t[3],t[1]+t[4]; e=1+id[can(t)]
            R[7,e]+=2*(W-1)*k; R[8,e]+=2*(ab*c-k); R[9,e]+=2*(k*(a-1)); R[10,e]+=ab*ac-k; R[11,e]+=2*(k*(ab-1)); R[12,e]+=k*(k-1)
        P=[(d,e,g) for d in range(L.d0,dmax+1) for e in range(d,dmax+1) for g in range(1,min(d,Hm)+1)]; s.cl.append(("P",R,np.array([[h(*p) for h in f] for p in P],float)))
        s.n=0
    def cuts(s,T,tol=1e-6):
        t1=np.r_[1.,T]; rows=[]; tags=[]
        for nm,R,A in s.cl:
            sc=np.abs(A).max(0); mo=(R@t1)/sc; m=len(sc); z=abs(mo[0])
            h=highspy.Highs(); h.setOptionValue("output_flag",False); h.setOptionValue("threads",1)
            for j in range(m): h.addVar(-1.,1.); h.changeColCost(j,mo[j]/z)
            ix=np.arange(m,dtype=np.int32)
            for r in A/sc: h.addRow(0.,1e30,m,ix,r)
            h.run(); p=np.array(h.getSolution().col_value); low=((A/sc)@p).min(); p[0]+=max(0,-low)+1e-12
            if p@mo/z<-tol: s.n+=1; rows.append((p/sc)@R); tags.append(f"M{nm}:"+",".join("%.12g"%x for x in p/sc))
        return rows,tags
