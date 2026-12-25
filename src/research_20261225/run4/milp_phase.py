"""Adaptive disjunctive MILP over fixed speed families; floating search, exact final check."""
import sys,json,math,time
from fractions import Fraction as F
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
root=Path(__file__).resolve().parent.parent;HERE=root/'run4';sys.path.insert(0,str(root/'run3'))
from driver import parse,cert,exact_peaks_fast,slp_polish_worker
S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03.json'))
best={x['n']:x for x in S['best_numerical_diagnostics']}
def solve(v,s,points,r,trust,limit):
 n=len(v);low=[-1.]*n+[0.]*n;high=[1.]*n+[1.]*n;low[0]=high[0]=0.;ints=[0]*(2*n);obj=[0.]*n+[1.]*n;I=[];J=[];X=[];L=[];U=[]
 def row(d,l=-np.inf,u=np.inf):
  ix=len(L);L.append(l);U.append(u)
  for k,x in d.items():I.append(ix);J.append(k);X.append(x)
 for i in range(n):row({i:1,n+i:-1},u=0);row({i:-1,n+i:-1},u=0)
 multis=0;single=0
 for t in points:
  z=(np.array(v)*t+s+.5)%1-.5
  a=(-r-z)/trust;b=(r-z)/trust
  ids=np.flatnonzero((a<=1)&(b>=-1));opts=[]
  if any(a[i]<=(-1 if i else 0) and b[i]>=(1 if i else 0) for i in ids):continue
  for i in ids:
   l=max(a[i],0 if i==0 else -1);u=min(b[i],0 if i==0 else 1)
   if l<=u:opts.append((int(i),l,u))
  if not opts:return None,dict(status='infeasible-point',points=len(points),binary=len(ints)-2*n)
  if len(opts)==1:
   i,l,u=opts[0];row({i:1},l,u);single+=1;continue
  js=[];multis+=1
  for i,l,u in opts:
   j=len(obj);obj.append(0.);ints.append(1);low.append(0);high.append(1);js.append(j)
   lo=low[i];hi=high[i];Mlo=l-lo;Mhi=hi-u
   if Mlo>0:row({i:1,j:-Mlo},l-Mlo)
   if Mhi>0:row({i:1,j:Mhi},u=u+Mhi)
  row(dict.fromkeys(js,1),1,np.inf)
 mat=coo_matrix((X,(I,J)),shape=(len(L),len(obj))).tocsc()
 result=milp(np.array(obj),integrality=np.array(ints),bounds=Bounds(low,high),constraints=LinearConstraint(mat,L,U),options={'time_limit':limit,'mip_rel_gap':0.01})
 log=dict(status=int(result.status),message=result.message,points=len(points),binary=len(ints)-2*n,single_points=single,multi_points=multis,rows=len(L),mip_node_count=getattr(result,'mip_node_count',None),has_solution=result.x is not None)
 return ((s+trust*result.x[:n])%1 if result.x is not None else None),log
def job(t):
 n,c,seed,trust,margin=t;v,s=parse(c);s=(s-np.array(v)*s[0]/v[0])%1;s[0]=0.
 r=1/(n+1+margin);g0,pk=exact_peaks_fast(np.array(v,dtype=float),s);pool=[];seen=set();cur=s.copy();bestg=g0;bestz=s.copy();logs=[]
 def insert(ts):
  for t in ts:
   t=t%1;k=round(t*10**13)
   if k not in seen:seen.add(k);pool.append(t)
 insert([0.]+[t for g,i,j,t in pk if g>r-0.00015][:400])
 for it in range(10):
  z,l=solve(v,s,pool,r,trust,10.0);l['iteration']=it
  if z is None:logs.append(l);break
  g,pk=exact_peaks_fast(np.array(v,dtype=float),z);l['candidate_approx_gamma']=g;logs.append(l)
  if g<bestg:bestg=g;bestz=z.copy()
  if g<r-1e-9:break
  add=[t for g,i,j,t in pk if g>r+2e-10][:200]
  old=len(pool);insert(add)
  if len(pool)==old:break
 g,z=slp_polish_worker((v,bestz,60));cc=cert(v,z,g,'adaptive-disjunctive-MILP-SLP')
 return dict(n=n,seed=seed,trust=trust,margin=margin,initial_approx_gamma=g0,best_milp_approx_gamma=bestg,approx_gamma=g,iterations=logs,certificate=cc)
if __name__=='__main__':
 jobs=[]
 for n in [59,61,62,68,71,86]:
  for trust in [.003,.012]:
   jobs.append((n,best[n]['certificate'],260133000+len(jobs),trust,.006))
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(job,j):j for j in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['seed'],x['trust'],x['best_milp_approx_gamma'],x['approx_gamma'],[(l['status'],l['binary']) for l in x['iterations']],flush=True)
    with open(HERE/'milp_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f][0],repr(e),flush=True)
