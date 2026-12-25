from driver import *
def job(c,n,seed,swap):
 v,z=parse(c);r=1/(n+1+.006);g0,ts=critical(v,z,r,400);best=(g0,v,z,cert(v,z,g0,'micro-start'));pool=list(ts);logs=[]
 for stage in range(3):
  vv,zz,stats,N,K=run_stage(v,z,n,seed,stage,r,pool[-1000:],4500,.22,.015,swap,'structured')
  g,ss=slp_polish_worker((vv,zz,50));_,ts=critical(vv,ss,r,400);pool+=ts;cc=cert(vv,ss,g,'cold-adaptive-structural-SLP')
  logs.append(dict(stage=stage,approx_gamma=g,stats=stats,sampled_points=N,certificate=cc))
  if g<best[0]:best=(g,vv,ss,cc)
  v,z=best[1:3]
  if cc['exact_cover'] and cc['disproves_up_to']>=n:break
 return dict(n=n,seed=seed,swap=swap,initial_approx_gamma=g0,approx_gamma=best[0],certificate=best[3],stages=logs)
if __name__=='__main__':
 candidates=[json.loads(l) for l in open(HERE/'structural_results.jsonl')]
 anneal=[json.loads(l) for l in open(HERE/'anneal_results.jsonl')]
 best={}
 for x in candidates+anneal:
  n=x['n'];g=x['approx_gamma']
  if n not in best or g<best[n]['approx_gamma']:best[n]=x
 specs=[]
 for n in [59,61,62,65,66,68,69,70,71]:
  if n not in best:continue
  for swap in [0,.003]:
   specs.append((best[n]['certificate'],n,260129000+len(specs),swap))
 print('jobs',len(specs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(job,*j):j[1:3] for j in specs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['seed'],x['initial_approx_gamma'],x['approx_gamma'],x['certificate']['disproves_up_to'],flush=True)
    with open(HERE/'micro_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
