"""Targeted adversarial certificates: each must be refused, or (value) must not be negative."""
import sys, json, copy, subprocess, os
D='../../ideas/m5_38/'; sys.path.insert(0,D)
import check_m5_38 as C
from fractions import Fraction as F
c=json.load(open(D+'certs/m5_21_37.json')); out=[]
def t(name,f):
    d=copy.deepcopy(c); r=f(d); d=d if r is None else r; json.dump(d,open('adv.json','w')) if not isinstance(d,str) else open('adv.json','w').write(d)
    p=subprocess.run([sys.executable,'-B',D+'check_m5_38.py','adv.json'],capture_output=True,text=True); o=p.stdout.splitlines(); print('%-34s exit %d  %s'%(name,p.returncode,(o[0] if o else p.stderr.splitlines()[-1])[:120]))
def S(*path_val):
    *p,k,x=path_val
    def f(d):
        for q in p: d=d[q]
        d[k]=x
    return f
one='16,0,0,0,0,0,0,5'
t('untouched',lambda d:None)
t('v=20, rows of v=21',S('v',20)); t('v=22, rows of 21',lambda d:d.update(v=22,dmin=6)); t('K=38',S('K',38)); t('K=36',S('K',36)); t('K=51',S('K',51))
t('dmin=6 forged',S('dmin',6)); t('dmin absent',lambda d:d.pop('dmin') and None)
t('y=-1e-300',S('base',0,1,'-1e-300')); t('y=NaN bare',lambda d:json.dumps(d).replace('"%s"'%d['base'][0][1],'NaN',1)); t('y="nan"',S('base',0,1,'nan')); t('y=Infinity',lambda d:json.dumps(d).replace('"%s"'%d['base'][0][1],'Infinity',1)); t('mu="inf"',S('eq',0,1,'inf')); t('order y<0',S('order',0,'y','-1e-9'))
t('all tags doubled (legal, value x2)',lambda d:d.update(base=d['base']*2,eq=d['eq']*2,order=d['order']*2))
t('one base row removed',lambda d:d['base'].sort(key=lambda b:-F(b[1])) or d['base'].pop(0) and None); t('order rows removed',S('order',[])); t('eq removed',S('eq',[]))
t('region sum 22',S('base',0,0,'T4:17,5|10,1')); t('fixed edge of 4 points',S('base',0,0,'T4:17,4|10,1')); t('c larger than region',S('base',0,0,'T4:16,5|17,1')); t('P with 2 fixed edges',S('base',0,0,'P:12,4,4,1|6,2,2,0')); t('D10 (k on D)',S('base',0,0,'D10:'+one+'|7')); t('CC same point region of size 1',S('base',0,0,'CC1:12,4,4,1|3,3')); t('non-integer k',S('base',0,0,'T4.5:16,5|10,1'))
t('missing kinds j=3',lambda d:d['order'][0]['kind'].pop() and None); t('short kind string',S('order',0,'kind',0,0,'2'*199)); t('kind 3',S('order',0,'kind',0,0,'3'*200)); t('kind 0 everywhere',lambda d:[o.update(kind=[['0'*(200-a) for a in range(200)]]*4) for o in d['order']] and None)
t('L1=-2',S('order',0,'L1',0,3,'-2')); t('L1=-1 everywhere j=0',lambda d:d['order'][0]['L1'].__setitem__(0,['-1']*200)); t('k=5',S('order',0,'k',5)); t('k=-1',S('order',0,'k',-1)); t('k=true',S('order',0,'k',True)); t('k swapped 1->3',S('order',0,'k',3)); t('G=199',S('order',0,'G',199)); t('G=0',S('order',0,'G',0)); t('useV=2',S('order',0,'useV',[2]*200)); t('useV="0"*200',S('order',0,'useV','0'*200))
t('eq sigma with 4-point edge',S('eq',0,0,[5,4,0,5,0,0,0])); t('eq negative region',S('eq',0,0,[6,5,0,5,-1,0,0])); t('empty cert',lambda d:d.update(base=[],eq=[],order=[])); t('cert is a list',lambda d:'[1,2]')
# files listed twice do not give the final line
p=subprocess.run([sys.executable,'-B',D+'check_m5_38.py']+[D+'certs/m5_%d_37.json'%v for v in (19,20,21,22,23,24,25,25)],capture_output=True,text=True); print('7 values of v, one twice:',p.stdout.splitlines()[-1][:110])
p=subprocess.run([sys.executable,'-B',D+'check_m5_38.py']+[D+'certs/m5_%d_37.json'%v for v in range(19,27)],capture_output=True,text=True); print('all eight:',p.stdout.splitlines()[-1],'exit',p.returncode)
