import sys,json; sys.dont_write_bytecode=True
for K,d in((42,'exact42'),(43,'exact43')):
    sys.path.insert(0,'%s/%s/check'%(sys.argv[1],d)); C=__import__('check%d'%K); C.THREADS=1
    def t(name,v,cov,rows=(),blocks=(),k=K,fmt=None):
        json.dump(dict(format=fmt or 'm5-%d/1'%K,v=v,K=k,covering=cov,eq=[],rows=list(rows),blocks=list(blocks)),open('f.json','w'))
        try: r=C.check('f.json'); r='well formed, VALUE=%s'%(r[2] if r[2].denominator<99 else float(r[2]))
        except C.Reject as e: r='REJECT '+str(e)
        print(K,name,'->',r)
    cov={"f":"cov","h":1,"s":8,"p":[[[],1]],"y":1}
    a=[v0:=0]
    t('v=17 covering true',17,True); t('v=18 cov row, covering false',18,False,[cov]); t('v=17 cov row, covering false',17,False,[cov]); t('v=18 cov row, covering true',18,True,[cov])
    t('p=-1',18,True,[dict(cov,p=[[[],-1]])]); t('cov y=-1',18,True,[dict(cov,y=-1)])
    t('loc mode1 covering false',18,False,(),[{"f":"loc","s":1,"e":0,"R":[],"mode":1,"Y":[]}])
    a=[13,0,0,0,0,0,0,5]
    t('D covering false',18,False,[{"f":"D","a":a,"r":[0],"y":1}]); t('C covering false',18,False,[{"f":"C","a":a,"r":[0,7],"y":1}])
    t('K=41',18,True,k=41)
