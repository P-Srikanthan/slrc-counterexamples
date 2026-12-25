"""NumPy CPU adaptation of repository simultaneous softmin-hinge + WalkSAT.
Adaptive exact-peak locations are numerical for optimization only, then SLP + rational verifier."""
import sys,json,math,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction as F
import numpy as np
root=Path(__file__).resolve().parent.parent;HERE=root/'run5';sys.path.insert(0,str(root/'run3'))
from driver import parse,cert,slp_polish_worker,exact_peaks_fast,smooth_vector
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03.json'));S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0416IST_04.json'));best={}
for p in [P,S]:
 for x in p['best_numerical_diagnostics']:
  if x['n'] not in best or x['approx_gamma']<best[x['n']]['approx_gamma']:best[x['n']]=x
def job(n,c,seed,noise):
 rng=np.random.default_rng(seed);v,z=parse(c);va=np.array(v,dtype=float);r=1/(n+1+.01)
 z=(z+rng.normal(0,noise,n))%1
 g0,peaks=exact_peaks_fast(va,z);bestg=g0;bestz=z.copy();m=np.zeros(n);vv=np.zeros(n);points={};history=[];total=0
 for step in range(300):
  f=step/299
  tau=r*(.11*(.006/.11)**f);lr=r*(.0008+.018*(1+math.cos(math.pi*f))/2)
  if step%20==0 or step==299:
   g,peaks=exact_peaks_fast(va,z);history.append(dict(step=step,approx_gamma=g,active_points=len(points)))
   if g<bestg:bestg=g;bestz=z.copy()
   for h,i,j,t in peaks:
    if h<r-.0008:break
    k=round(t%1,12);points[k]=min(8,points.get(k,0)+1)
    if len(points)>2500:break
   # keep recent highest violation weights; grid is just sample control, not proof
   if len(points)>2200:points=dict(sorted(points.items(),key=lambda kv:kv[1],reverse=True)[:1600])
   tt=np.array(list(points));w0=np.array(list(points.values()),dtype=float)
   if len(tt)==0:break
  grid=(np.arange(2048)+rng.random())/2048
  t=np.r_[tt,grid];w=np.r_[w0,np.ones(len(grid))]
  ph=(va[:,None]*t[None,:]+z[:,None])%1;d=np.minimum(ph,1-ph);dmin=d.min(axis=0)
  excess=np.maximum(dmin-r,0.);ds=w*(excess+excess**3/(r*r))
  wsoft=np.exp(-(d-dmin[None,:])/tau);wsoft/=wsoft.sum(axis=0)
  grad=((ds[None,:])*wsoft*np.where(ph<.5,1.,-1.)).mean(axis=1)
  k=step+1;m=.9*m+.1*grad;vv=.999*vv+.001*grad*grad
  z=(z-lr*(m/(1-.9**k))/(np.sqrt(vv/(1-.999**k))+1.e-12))%1;total+=len(t)
 g,s=slp_polish_worker((v,bestz,60));cc=cert(v,s,g,'CPU-adaptive-peak-softmin-hinge-SLP')
 return dict(n=n,seed=seed,noise=noise,source_n=c['n'],initial_gamma=g0,best_adaptive_gamma=bestg,approx_gamma=g,history=history,total_point_evaluations=total,certificate=cc)
if __name__=='__main__':
 jobs=[(n,best[n]['certificate'],260137000+i,noise) for i,(n,noise) in enumerate((n,noise) for n in [58,59,60,61,62,68,71,72,75,78,85,86,87,88,90,92,93,94] for noise in [.00015,.001])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=3) as ex:
  fs={ex.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['seed'],x['initial_gamma'],x['best_adaptive_gamma'],x['approx_gamma'],flush=True)
    with open(HERE/'softmin_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f][0],repr(e),flush=True)
