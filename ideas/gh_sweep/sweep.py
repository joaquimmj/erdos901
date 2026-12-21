#!/usr/bin/env python3
"""Map of the joint LP + local all-blue-edge inequality (jpivot.py) on a clean runner.  Floating point, NOT a proof.
For D = smallest possible maximum degree, D+1, ... : is 'all degrees <= D' excluded at threshold th ?  th = 1 is the true statement; larger th
measures the missing factor.  Usage: sweep.py v w minutes_total [nc]"""
import subprocess, sys, time, os
H=os.path.dirname(os.path.abspath(__file__)); v,w,T=int(sys.argv[1]),sys.argv[2],float(sys.argv[3])*60; nc=sys.argv[4] if len(sys.argv)>4 else "8"; t0=time.time(); lo=-(-(v-1)//4); D=-(-185//v); res=[]
while time.time()-t0<T-60:
    line=[]
    for th in ("1","1.01","1.02","1.04","1.06","1.09","1.13"):
        left=T-(time.time()-t0)
        if left<60: break
        try: o=subprocess.run([sys.executable,H+"/jpivot.py","5",str(v),"37",str(lo),str(D),w,f"--dmax={D}",f"--nc={nc}",f"--th={th}"],capture_output=True,text=True,timeout=min(left,1500)); s=(o.stdout.strip().split("\n") or [""])[-1]; print(v,"D",D,"w",w,"th",th,"|",s[:300],"|",o.stderr[-300:],flush=True)
        except subprocess.TimeoutExpired as e: s="timeout"; print(v,"D",D,"w",w,"th",th,"timeout",(e.stdout or b"")[-500:],flush=True)
        line.append(th+("X" if "EXCLUDED" in s else "o" if "open" in s else "?"))
        if "EXCLUDED" in s: break
    res.append(f"D{D}:"+",".join(line)); D+=1
print(f"SUMMARY v={v} w={w} nc={nc} "+" ".join(res))
