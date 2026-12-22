import json, sys, subprocess, copy, os
S='SCRATCH/'
PY=S+'venv/bin/python'
def raw(name, txt, args=()):
    p='forged/%s.json'%name; open(p,'w').write(txt)
    r=subprocess.run([PY,'-W','ignore','check42.py',*args,p],capture_output=True,text=True)
    print('%-26s rc=%d %s %s'%(name,r.returncode,r.stdout.split('\n')[0][:230],r.stderr[-200:]))
E={"format":"m5-42/1","v":20,"K":42,"covering":True,"eq":[],"rows":[],"blocks":[]}
def t(name, **kw):
    c=dict(E); c.update(kw); raw(name,json.dumps(c))
ONE3=[15,0,0,0,0,0,0,5]
t('empty')
t('v_true',v=True); t('v_str',v="20"); t('v30',v=30); t('v8',v=8); t('v17cov',v=17); t('K_float',K=42.0); t('K41',K=41); t('K_true',K=True)
t('cov_int',covering=1); t('cov_null',covering=None)
raw('dupkey',json.dumps(E)[:-1]+',"v":21}')
raw('duprow',json.dumps(dict(E,rows=["@"])).replace('"@"','{"f":"br","t":0,"j":-1,"y":1,"y":2}'))
t('extra',foo=1); t('nan',eq=[[ONE3,float('nan')]]); t('exp',eq=[[ONE3,"1e5"]]); t('neg_y',branch=[0,5],rows=[{"f":"br","t":0,"j":-1,"y":-1}])
t('neg_y_str',branch=[0,5],rows=[{"f":"br","t":0,"j":-1,"y":"-1/3"}]); t('y_true',branch=[0,5],rows=[{"f":"br","t":0,"j":-1,"y":True}])
t('y_div0',eq=[[ONE3,"1/0"]]); t('y_denneg',eq=[[ONE3,"1/-3"]]); t('y_ws',eq=[[ONE3," 1"]]); t('y_nl',eq=[[ONE3,"1\n"]]); t('y_arab',eq=[[ONE3,"\u0661"]]); t('y_under',eq=[[ONE3,"1_0"]])
t('br_nobranch',rows=[{"f":"br","t":0,"j":-1,"y":1}])
for n,b in dict(null=None,neg=[-1,5],rev=[6,5],one=[5],three=[1,2,3],bool=[False,5],float=[0.0,5],str=["0","5"],huge=[10**400,10**401],empty=[]).items(): t('branch_'+n,branch=b)
t('br_t0j0',branch=[0,5],rows=[{"f":"br","t":0,"j":0,"y":1}]); t('br_t3',branch=[0,5],rows=[{"f":"br","t":3,"j":0,"y":1}]); t('br_j6',branch=[0,5],rows=[{"f":"br","t":1,"j":6,"y":1}]); t('br_jm2',branch=[0,5],rows=[{"f":"br","t":1,"j":-2,"y":1}])
for tt in (0,1,2):
  for j in ([-1] if tt==0 else range(-1,6)): t('br_ok_%d_%d'%(tt,j),branch=[3,5000],rows=[{"f":"br","t":tt,"j":j,"y":1}])
# an impossible interval: L > 10K^2; correct to accept (excludes nothing), must not help coverage
t('br_impossible',branch=[17641,20000],rows=[{"f":"br","t":1,"j":-1,"y":1}])
t('hugey',eq=[[ONE3,"9"*400]]); t('hugey-',eq=[[ONE3,"-"+"9"*400]])
raw('hugeint',json.dumps(dict(E,eq=[[ONE3,0]])).replace(' 0]]',' '+'9'*5000+']]'))
cv=lambda **k:dict({"f":"cov","h":2,"s":9,"p":[[[],-1]],"y":1},**k)
t('cov_neg',rows=[cv()]); t('cov_neg_y0',rows=[cv(y=0)]); t('cov_neg_nocov',covering=False,rows=[cv()]); t('cov_h4',rows=[cv(h=4)]); t('cov_s0',rows=[cv(s=0)]); t('cov_b0',rows=[cv(s=18)]); t('cov_deg5',rows=[cv(p=[[[0]*5,1]])]); t('cov_c8',rows=[cv(p=[[[8],1]])]); t('cov_cneg',rows=[cv(p=[[[-1],1]])]); t('cov_empty',rows=[cv(p=[])])
t('cov_big_neg',rows=[cv(p=[[[0,0,0,0],-10**60]])]); t('cov_126',rows=[cv(p=[[[],2**126]])]); t('cov_scaled',rows=[cv(p=[[[],1],[[0,0],-10**30],[[1],10**30]])])
t('cov_dup_cancel',rows=[cv(p=[[[0],5],[[0],-6]])])
t('locmode1',covering=False,blocks=[{"f":"loc","s":1,"e":0,"R":[],"mode":1,"Y":[]}])
t('omega_neg',blocks=[{"f":"B0","Y":[[-1,[[0,1]]]]}]); t('omega_neg2',blocks=[{"f":"B0","Y":[["-1/2",[[0,1]]]]}]); t('z_str',blocks=[{"f":"B0","Y":[[1,[[0,"1"]]]]}]); t('z_true',blocks=[{"f":"B0","Y":[[1,[[0,True]]]]}]); t('key_dup',blocks=[{"f":"B0","Y":[[1,[[0,1],[0,1]]]]}]); t('key_true',blocks=[{"f":"B0","Y":[[1,[[True,1]]]]}])
raw('list','[]'); raw('bom','\ufeff'+json.dumps(E)); raw('trail',json.dumps(E)+' {}'); raw('deep','['*100000); raw('vfloat',json.dumps(E).replace('20','2e1')); raw('neg0',json.dumps(E).replace('"eq": []','"eq": [[[15,-0,0,0,0,0,0,5],-0]]'))
