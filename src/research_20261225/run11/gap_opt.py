"""Continuous interval-gap loss, analytical endpoint gradient, multi-radius continuation.
No grid approximation in objective (floating interval endpoints are numerical only).
Reuses repository SLP and exact rational certificate verifier."""
from pathlib import Path
import sys,json,math,random,time
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import minimize
root=Path(__file__).resolve().parent.parent;here=root/'run11'
sys.path[:0]=[str(root/'run3'),str(root/'run6'),str(root/'run/solver_src')]
from driver import parse,cert,slp_polish_worker,exact_peaks_fast,smooth_vector
from threshold_screen import screen
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1019IST_10.json'));V=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T1041IST_10.json'))
old=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json'))
best={x['n']:x['certificate'] for x in P['global_best_numerical_diagnostics']}
eq={x['n']:x for x in old['best_exact_gamma_diagnostics']};eq.update({x['n']:x for x in P['exact_equality_witnesses']})
def normalize(v,s):
 return (s-np.array(v)*s[0]/v[0])%1
class Loss:
 def __init__(self,v,rs,weights):
  self.v=np.array(v,dtype=float);self.n=len(v);self.rs=np.array(rs);self.weights=np.array(weights);self.calls=0
  self.i=np.repeat(np.arange(len(v)),np.array(v)+3);self.k=np.concatenate([np.arange(-1,w+2) for w in v]);self.inv=1/self.v[self.i]
 def __call__(self,x):
  self.calls+=1;s=np.r_[0.,x]%1
  c=(self.k-s[self.i])*self.inv;order=np.argsort(c,kind='stable')
  # Order of interval starts depends on radius, not only center.
  obj=0.;grad=np.zeros(self.n)
  for r,wgt in zip(self.rs,self.weights):
   l=c-r*self.inv;u=c+r*self.inv;ix=np.argsort(l,kind='stable')
   a=l[ix];b=u[ix];j=self.i[ix];iv=self.inv[ix]
   # retain intervals intersecting [0,1]; anchored first runner covers both endpoints.
   m=(b>0)&(a<1);a=a[m];b=b[m];j=j[m];iv=iv[m]
   front=np.maximum.accumulate(b);last=np.maximum.accumulate(np.where(b>=front,np.arange(len(b)),0))
   g=np.flatnonzero(a[1:]>front[:-1])+1
   if not len(g):continue
   prev=last[g-1];d=a[g]-front[g-1];scale=1/(iv[g]+iv[prev]);q=d*scale
   # weight continuity: scale depends on endpoints, piecewise constant; exact derivatives within cell.
   obj+=wgt*np.dot(q,q);f=2*wgt*q*scale
   np.add.at(grad,j[g],-f*iv[g]);np.add.at(grad,j[prev],f*iv[prev])
  return obj,grad[1:]
def fixture():
 v=[1,2,3,5,7];L=Loss(v,[.031,.042],[1,.3]);x=np.array([.19,.23,.37,.11]);g=L(x)[1]
 h=1e-7;fd=np.array([(L(x+np.eye(len(x))[i]*h)[0]-L(x-np.eye(len(x))[i]*h)[0])/(2*h) for i in range(len(x))])
 assert max(abs(fd-g))<1e-6,(fd,g)
def mutate(v,s,n,mode,rng):
 # Coordinated velocity substitution on near-threshold peaks. Select replacements
 # by continuous phase alignment to actual critical times, weighted by removed-runner unique coverage.
 vv=v.copy();ss=s.copy()
 g,p=exact_peaks_fast(np.array(v,dtype=float),s);T=np.array([t%1 for h,i,j,t in p[:min(180,len(p))]])
 if mode<2:return vv,ss,[]
 ids=np.array(sorted(range(1,n),key=lambda i:-v[i])[:max(10,n//3)])
 k=3 if mode==2 else 6;chosen=list(rng.choice(ids,k,replace=False));ed=[]
 for i in chosen:
  candidates=sorted((set(smooth_vector(n+50,13))|set(range(1,3*n+1))|{k*(n+1)+a for k in range(3,7) for a in range(-2,3)})-set(vv))
  old=vv[i]; # candidate phase hits near-threshold points that old runner did not already cover
  t=T[np.abs((old*T+ss[i]+.5)%1-.5)>1/(n+1)];t=t if len(t) else T
  choices=[]
  for w in rng.choice(candidates,min(90,len(candidates)),replace=False):
   ph=(-w*t)%1
   if not len(ph):continue
   # rank phase options by coverage of exact-peak samples, not a proof
   for a in ph[:min(12,len(ph))]:
    m=np.count_nonzero(np.abs((w*t+a+.5)%1-.5)<1/(n+1))
    choices.append((m,int(w),float(a)))
  if not choices:continue
  choices.sort(reverse=True);_,w,z=choices[int(rng.integers(min(5,len(choices))))];vv[i]=w;ss[i]=z;ed.append(dict(index=int(i),old=old,new=w,shift=z))
 assert len(set(vv))==n
 return vv,ss,ed
def job(n,seed,mode):
 rng=np.random.default_rng(seed);c=eq.get(n,best[n]) if mode in [0,2] else best[n];v,s=parse(c);s=normalize(v,s);s[0]=0.
 g0,_=exact_peaks_fast(np.array(v,dtype=float),s);v,s,ed=mutate(v,s,n,mode,rng);s=(s+rng.normal(0,[.00008,.002,.0003,.001][mode],n))%1;s=normalize(v,s);s[0]=0.
 tau=1/(n+1);records=[];x=s[1:];bestg=float('inf');bestz=None;calls=0
 for stage,offset in enumerate([.18,.055,.012]):
  rs=[tau*(1-offset),tau*(1-offset/4),tau*(1-.00015)];L=Loss(v,rs,[.12,.35,1.])
  before=L(x)[0];res=minimize(L,x,method='L-BFGS-B',jac=True,options={'maxiter':160,'ftol':1e-15,'gtol':1e-10,'maxls':25});x=res.x;calls+=L.calls;z=np.r_[0.,x]%1
  h,_=exact_peaks_fast(np.array(v,dtype=float),z);rec=dict(stage=stage,radii=rs,loss_before=before,loss_after=float(res.fun),iterations=int(res.nit),calls=L.calls,status=int(res.status),approx_gamma=h)
  records.append(rec)
  if h<bestg:bestg=h;bestz=z.copy()
 g,h=slp_polish_worker((v,bestz,55));cc=cert(v,h,g,'continuous-multiradius-gap-loss-SLP')
 pre=cert(v,bestz,bestg,'continuous-multiradius-gap-loss')
 return dict(n=n,seed=seed,mode=mode,source_initial_gamma=g0,edits=ed,stages=records,calls=calls,approx_gamma=g,raw_certificate=pre,certificate=cc,threshold_screen=screen(cc))
if __name__=='__main__':
 fixture();print('gradient fixture PASS',flush=True)
 jobs=[(n,260160000+i,0) for i,n in enumerate(V['remaining_target_dimensions'])]+[(n,260161000+i,mode) for i,(n,mode) in enumerate((n,m) for n in [58,59,60,61,62,68,69,71,72,75,85,86,87,88,94] for m in [1,2,3])]
 with ProcessPoolExecutor(max_workers=6) as p:
  fs={p.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],a['mode'],a['approx_gamma'],a['calls'],a['threshold_screen']['open_target_cover'],flush=True)
    with open(here/'gap_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
