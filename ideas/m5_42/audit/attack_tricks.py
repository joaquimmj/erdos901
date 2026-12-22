"""inputs that try to get a false acceptance through the command line; the checker must never print ACCEPTED for them"""
import json, os, subprocess, sys, tempfile, copy, time
here=os.path.dirname(os.path.abspath(__file__)); L=lambda v: json.load(open(here+"/../certs/c_%d_41.json"%v)); d=tempfile.mkdtemp(); bad=0
def go(name,text,env=None):
    global bad
    p=os.path.join(d,"x.json"); open(p,"w",encoding="utf-8").write(text if isinstance(text,str) else json.dumps(text)); r=subprocess.run([sys.executable,"-O",here+"/../check/check41.py",p],capture_output=True,text=True,env=dict(os.environ,**(env or {})))
    ok="ACCEPTED" not in r.stdout and r.returncode==1 and "PROVED:" not in r.stdout.replace("NOT PROVED:",""); bad+=not ok; print(("refused " if ok else "!!! ACCEPTED ")+name+" | "+r.stdout.split("\n")[0][:110],flush=True)
c=L(17); t=json.dumps(c); triv=dict(c,eq=[],rows=[],blocks=[])
go("empty certificate",triv)
go("weight with unicode minus",t.replace('"blocks": [{','"blocks": [{',1).replace(c["blocks"][0]["Y"][0][0].__repr__(),'"\u22121"',1) if not isinstance(c["blocks"][0]["Y"][0][0],str) else t.replace('"%s"'%c["blocks"][0]["Y"][0][0],'"\u22121"',1))
for w in ("1/-2","-1/2","1e5","0x10","\u0661","1/0","1/00"," 1","1\n","nan","-0/0"): x=copy.deepcopy(triv); x["blocks"]=[{"f":"B0","Y":[[w,[[0,1]]]]}]; go("weight %r"%w,x)
x=copy.deepcopy(triv); x["blocks"]=[{"f":"B0","Y":[[1,[[True,1]]]]}]; go("boolean key",x)
x=copy.deepcopy(triv); x["blocks"]=[{"f":"loc","s":0,"e":0,"R":[],"mode":1,"Y":[]}]; go("mode 1 without covering",x)
go("covering true at v=17",dict(c,covering=True)); go("K=40",dict(c,K=40)); go("K=41.0",t.replace('"K": 41','"K": 41.0')); go("v as string",dict(c,v="17")); go("duplicate field v",t[:-1]+', "v": 18}'); go("trailing data",t+" {}")
c22=L(22); k=[i for i,r in enumerate(c22["rows"]) if r["f"]=="cov"][0]
x=copy.deepcopy(c22); x["rows"][k]["p"].append([[],"-1"+"0"*40]); go("cov constant lowered",x)
x=copy.deepcopy(c22); x["rows"][k]["N"]=1; go("cov with its own N",x)
x=copy.deepcopy(c22); x["rows"][k]["p"]=[[[0,1,2,3,4],1]]; go("cov degree 5",x)
go("no compiler",c22,{"CXX":"/usr/bin/false"}); go("compiler that does nothing",c22,{"CXX":"/usr/bin/true"})
print("false acceptances:",bad); sys.exit(bad)
