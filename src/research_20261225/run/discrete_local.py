import sys,json
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import milp, LinearConstraint,Bounds
from scipy.sparse import csr_matrix,vstack
sys.path.insert(0,str(Path(__file__).resolve().parent/'solver_src'))
from exact_verifier import check_cover_exact
# Load only the definitions from structural.py, not its search loop.
exec(Path('structural.py').read_text().split('results=[]; attempts=0')[0])
def job(n):
 N=n+1; r=F(1,N+1)
 opts=set((v,F(0)) for v in range(2,2*N+1,2))
 for name,scale in itertools.product(rules,[1,3,5]):
  _,P=rules[name]
  for vs,a,h in P:
   for v in vs:
    v*=scale
    if v%2==0 and v>2*N:continue
    if v%2 and v>2*N:continue
    for refl,half in itertools.product([1,-1],[0,1]):
     opts.add((v,(refl*(F(a,4)+F(h,4)*r)+F(half*(v%2),2))%1))
 opts=sorted(opts); V=np.array([v for v,s in opts]); S=np.array([float(s) for v,s in opts]);q=len(opts)
 # Build cells by endpoints from possible tracks. Checking cell midpoints is a floating diagnostic only.
 ends=[]
 for v,s in opts:
  for k in range(v+2):
   a=(k-s-r)/v;b=(k-s+r)/v
   if 0<a<1:ends.append(float(a))
   if 0<b<1:ends.append(float(b))
 es=np.unique(np.r_[0.,1.,ends]);ts=(es[:-1]+es[1:])/2;ts=ts[np.diff(es)>1e-12]
 rows=[] 
 for j in range(0,len(ts),2048):
  rows.append(np.abs(np.mod(ts[j:j+2048,None]*V+S+.5,1)-.5)<=float(r)+1e-12)
 A0=csr_matrix(np.unique(np.vstack(rows),axis=0).astype(float))
 U=csr_matrix((np.ones(q),(V-1,np.arange(q))),shape=(int(V.max()),q));A=vstack([A0,U,csr_matrix(np.ones((1,q)))],format='csr')
 lb=np.r_[np.ones(A0.shape[0]),np.zeros(U.shape[0]),0]; ub=np.r_[np.full(A0.shape[0],np.inf),np.ones(U.shape[0]),n]
 res=milp(np.ones(q),integrality=np.ones(q),bounds=Bounds(np.zeros(q),np.ones(q)),constraints=LinearConstraint(A,lb,ub),options={'time_limit':4})
 o=dict(n=n,N=N,vars=q,rows=A0.shape[0],status=int(res.status),message=res.message)
 if res.x is not None:
  choose=np.flatnonzero(res.x>.5);v=[opts[i][0] for i in choose];s=[opts[i][1] for i in choose];count=len(v)
  while len(v)<n:v.append(max(v)+1);s.append(F(0))
  ok,ivs,wt=check_cover_exact(v,s,r);o.update(exact_cover=ok,strict_dimension=n if ok and len(v)==n else None,certificate=dict(n=n,disproves_up_to=n,speed_family='local-affine-MILP',max_v=max(v),v=v,s_num=[x.numerator for x in s],s_den=[x.denominator for x in s],delta_num=r.numerator,delta_den=r.denominator,inv_delta=float(1/r),num_intervals=len(ivs)))
 return o
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as pool:
  fs={pool.submit(job,n):n for n in [43,44,45,46,47,48,49,50,55,60,65,70,75,80,85,90,91,92,93,94]}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['status'],a.get('exact_cover'),a['message'],flush=True)
    with open('discrete_local.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e: print('ERROR',fs[f],repr(e),flush=True)
