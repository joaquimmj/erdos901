"""sweep.py PROCS out.jsonl  set:v:K|crit ...      one line per job ; 'crit' = largest continuous K excluded, started at 40,41"""
import os,sys; os.environ.setdefault('OMP_NUM_THREADS','1')
import json,time,pickle,multiprocessing as mp
def job(a):
    j,out=a
    try:
        import run; S,v,K=j.split(':'); v=int(v); M=run.Model(v,run.SETS[S]); t0=time.time(); d=dict(set=S,n=v)
        if K.startswith('crit'): lo=float(K[4:] or 40); c,h=run.crit(M,lo,lo+1); d.update(crit=c,hist=h)
        else: t,ub=M.solve(float(K)); d.update(K=float(K),t=t,ub=ub)
        d.update(done=bool(M.done),paths=len(M.keys),active=M.active(),sec=round(time.time()-t0))
        pickle.dump(dict(y=M.q.y,keys=list(M.keys),lam=M.q.lam,Z=M.q.Z,tags=[b.tag for b in M.q.B],lk=[l.keyf for l in M.q.L],info=d),open(f'{os.path.dirname(out)}/{j.replace(":","-")}.pkl','wb'))
    except Exception as e: import traceback; d=dict(job=j,error=traceback.format_exc()[-600:])
    open(out,'a').write(json.dumps(d)+'\n'); print(json.dumps(d),flush=True)
if __name__=='__main__':
    with mp.Pool(int(sys.argv[1]),maxtasksperchild=1) as p: p.map(job,[(j,sys.argv[2]) for j in sys.argv[3:]],chunksize=1)
