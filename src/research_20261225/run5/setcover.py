"""Multi-runner large-neighborhood search using discrete phase options and MILP set cover.
All optimizing/ranking is numerical; final bound is independently rational checked by repo."""
from pathlib import Path
import sys,json,math,time
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
root=Path(__file__).resolve().parent.parent;HERE=root/'run5';sys.path.insert(0,str(root/'run3'))
from driver import parse,cert,slp_polish_worker,exact_peaks_fast,smooth_vector
from structural import gap_arcs
S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0416IST_04.json'));P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03.json'))
best={}
for p in [P,S]:
 for x in p['best_numerical_diagnostics']:
  if x['n'] not in best or x['approx_gamma']<best[x['n']]['approx_gamma']:best[x['n']]=x
def probes(g):
 if not len(g):return np.array([]),np.array([])
 a,b=g.T;w=1+np.minimum(4.,(b-a)/max(1e-15,np.median(b-a)))
 t=np.r_[a+(b-a)*.08,(a+b)*.5,b-(b-a)*.08];weights=np.tile(w,3)
 return t,weights
def options(v,z,removed,r,t,w,n,mode,rng):
 # each candidate phase hits a set of holes; preserve options with distinct hit signatures.
 d=dict(zip(v,z));base=set(v)-set(removed);top=2*(n+1)
 if mode==0:menu=sorted((set(range(1,top+17))|{k*(n+1)+a for k in range(3,10) for a in range(-3,4)}|set(removed))-base)
 else:menu=sorted((set(smooth_vector(n+85,13))|set(range(1,top+9))|{k*(n+1)+a for k in range(3,9) for a in range(-4,5)}|set(removed))-base)
 opts=[];hits=[]
 for speed in menu:
  ats=(-speed*t)%1
  proposed=np.r_[(ats-r+2e-9)%1,(ats+r-2e-9)%1,ats,[0,.25,.5,.75],[(a+b/(n+1))%1 for a in [0,.25,.5,.75] for b in [-2,-1,-.5,.5,1,2]],d.get(speed,0)]
  # choose all distinct high coverage choices, plus some diverse alternatives.
  proposed=np.unique(np.round(proposed,10));score=[];mat=[]
  for start in range(0,len(proposed),256):
   x=proposed[start:start+256];h=np.abs((speed*t[None,:]+x[:,None]+.5)%1-.5)<=r+1e-14
   score.extend(h@w);mat.append(h)
  mat=np.vstack(mat);score=np.array(score)
  take=[];seen=set()
  for idx in np.argsort(-score,kind='stable'):
   if score[idx]<=0:break
   key=np.packbits(mat[idx]).tobytes()
   if key in seen:continue
   seen.add(key);take.append(idx)
   if len(take)>=10:break
  if speed in removed:
   idx=int(np.argmin(abs((proposed-d[speed]+.5)%1-.5)))
   if idx not in take:take.append(idx)
  for i in take:opts.append((speed,float(proposed[i])));hits.append(mat[i])
 return opts,np.asarray(hits,dtype=bool),len(menu)
def choose(opts,hit,w,k,limit):
 M=len(opts);G=len(w);I=[];J=[];X=[];lo=[];hi=[]
 def row(js,vs,l,u):
  rr=len(lo);I.extend([rr]*len(js));J.extend(js);X.extend(vs);lo.append(l);hi.append(u)
 row(list(range(M)),[1]*M,k,k)
 groups={}
 for i,(v,_) in enumerate(opts):groups.setdefault(v,[]).append(i)
 for ids in groups.values():row(ids,[1]*len(ids),0,1)
 for j in range(G):
  ids=np.flatnonzero(hit[:,j]).tolist();row(ids+[M+j],[1]*(len(ids)+1),1,np.inf)
 mat=coo_matrix((X,(I,J)),shape=(len(lo),M+G)).tocsc()
 res=milp(np.r_[np.zeros(M),w],integrality=np.r_[np.ones(M,dtype=int),np.zeros(G,dtype=int)],bounds=Bounds(np.zeros(M+G),np.ones(M+G)),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':limit,'mip_rel_gap':.03})
 chosen=np.flatnonzero(res.x[:M]>.5).tolist() if res.x is not None else []
 if len(chosen)!=k:chosen=[]
 return [opts[i] for i in chosen],dict(status=res.status,message=res.message,objective=float(res.fun) if res.fun is not None else None,mip_gap=getattr(res,'mip_gap',None),mip_node_count=getattr(res,'mip_node_count',None),rows=len(lo),variables=M+G)
def job(spec):
 n,c,seed,k,mode=spec;rng=np.random.default_rng(seed);v,z=parse(c);r=1/(n+1+.006)
 g0=exact_peaks_fast(np.array(v,dtype=float),z)[0];bestg=g0;bestc=c;out=[]
 for iteration in range(3):
  # Large neighborhoods: 4–6 removable runners, high end mixed with low gadget or near-threshold peaks.
  high=sorted(range(n),key=lambda i:-v[i])[:min(n,14)]
  low=sorted(range(n),key=lambda i:v[i])[:min(n,18)]
  if mode==0:ids=list(rng.choice(high,k-1,replace=False))+[int(rng.choice(low))]
  else:ids=list(rng.choice(high,k//2,replace=False))+list(rng.choice(low,k-k//2,replace=False))
  ids=sorted(set(ids));removed=[v[i] for i in ids];kk=len(ids)
  fixed=[i for i in range(n) if i not in ids];vf=[v[i] for i in fixed];sf=z[fixed]
  gaps=gap_arcs(vf,sf,r);t,w=probes(gaps)
  if not len(t):break
  # Cap excessive points only for selection; full exact cover always checked later.
  if len(t)>1600:
   sel=rng.choice(len(t),1600,replace=False,p=w/w.sum());t=t[sel];w=w[sel]
  opts,hit,menu=options(v,z,removed,r,t,w,n,mode,rng)
  if len(opts)<kk:continue
  selected,status=choose(opts,hit,w,kk,7)
  log=dict(n=n,seed=seed,iteration=iteration,removed=removed,k=kk,mode=mode,menu_size=menu,phase_options=len(opts),gap_count=len(gaps),probes=len(t),MILP=status,selected=selected)
  if not selected:
   log.update(approx_gamma=bestg,certificate=bestc);out.append(log);continue
  vv=vf+[a for a,b in selected];ss=np.r_[sf,[b for a,b in selected]]
  assert len(vv)==n==len(set(vv))
  g,zz=slp_polish_worker((vv,ss,60));cc=cert(vv,zz,g,'large-neighborhood-discrete-setcover-SLP');log.update(approx_gamma=g,certificate=cc);out.append(log)
  if g<bestg-1e-12:bestg=g;bestc=cc;v,z=vv,zz
  if cc['exact_cover'] and F(cc['delta_num'],cc['delta_den'])<F(1,n+1):break
 return out
if __name__=='__main__':
 jobs=[]
 for n in list(range(58,63))+list(range(68,79))+list(range(85,95)):
  jobs.append((n,best[n]['certificate'],260135000+len(jobs),4 if n<79 else 5,0))
 for n in [59,61,62,68,71,85,86,87,88,90,93,94]:
  jobs.append((n,best[n]['certificate'],260135000+len(jobs),6,1))
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=5) as ex:
  fs={ex.submit(job,j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(fs[f][0],fs[f][2],[(x['approx_gamma'],x['MILP']['status'],x['MILP']['objective']) for x in a],flush=True)
    with open(HERE/'setcover_results.jsonl','a') as o:
     for x in a:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f][0],fs[f][2],repr(e),flush=True)
