"""Warm-start joint CPU continuous gap optimization on the improved n=75 and n=76 vectors
found only in this run, plus one or two structured speed substitutions. Retain raw and SLP."""
from one_free import *
sys.path.insert(0,str(root/'run11'))
from gap_opt import Loss,normalize
from scipy.optimize import minimize
from smooth_speeds import smooth_vector
def job(c,seed,mode):
 n=c['n'];v=c['v'].copy();s=np.array([a/b for a,b in zip(c['s_num'],c['s_den'])]);rng=np.random.default_rng(seed);s=normalize(v,s);tau=1/(n+1)
 edits=[]
 if mode>=2:
  g,peaks=exact_peaks_fast(np.array(v,dtype=float),s);T=np.array([t%1 for h,i,j,t in peaks[:120]])
  deg=collections.Counter(k for h,i,j,t in peaks[:100] for k in (i,j));rank=sorted(range(1,n),key=lambda i:-deg[i]);ids=rng.choice(rank[:20],mode-1,replace=False)
  for i in ids:
   old=v[i];menu=list((set(smooth_vector(n+55,13))|set(range(1,3*n+1)))-set(v));opts=[]
   for w in rng.choice(menu,min(100,len(menu)),replace=False):
    z=(-w*T)%1
    for x in z[:20]:
     score=np.count_nonzero(np.abs((w*T+x+.5)%1-.5)<tau);opts.append((score,int(w),float(x)))
   opts.sort(reverse=True);_,w,z=opts[int(rng.integers(min(8,len(opts))))];v[i]=w;s[i]=z;edits.append([int(i),old,w,z])
 s=(s+rng.normal(0,[.00003,.0008,.00015,.0002][mode],n))%1;s=normalize(v,s)
 rows=[];x=s[1:]
 for offset in [.06,.015,.002]:
  L=Loss(v,[tau*(1-offset),tau*(1-offset/5),tau],[.15,.4,1])
  res=minimize(L,x,method='L-BFGS-B',jac=True,options={'maxiter':90,'ftol':1e-15,'gtol':1e-10});x=res.x;z=np.r_[0.,x]%1;g,_=exact_peaks_fast(np.array(v,dtype=float),z)
  rows.append(dict(offset=offset,calls=L.calls,gamma=g,certificate=cert(v,z,g,'new-seed-CPU-gap-loss')))
 g,z=slp_polish_worker((v,z,35));cc=cert(v,z,g,'new-seed-CPU-gap-loss-SLP');rows.append(dict(gamma=g,certificate=cc,threshold_screen=screen(cc)))
 return dict(n=n,seed=seed,mode=mode,source_certificate=c,edits=edits,results=rows)
if __name__=='__main__':
 C=[json.loads(l)['certificate'] for l in open(here/'exact_improvements.jsonl')]
 jobs=[(c,260178000+i,m) for i,(c,m) in enumerate((c,m) for c in C for m in [0,0,1,1,2,3])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=3) as p:
  fs={p.submit(job,*x):x[1] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],a['mode'],[z['gamma'] for z in a['results']],flush=True)
    with open(here/'new_seed_refine_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
