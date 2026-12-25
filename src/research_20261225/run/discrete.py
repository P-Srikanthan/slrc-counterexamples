import sys,json,math,time
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csr_matrix, vstack
sys.path.insert(0,str(Path(__file__).resolve().parent/'solver_src'))
from exact_verifier import check_cover_exact
def task(n):
 N=n+1;r=F(1,N+1)
 # finite phase menu from Poliakova-style half/quarter offsets, with a few extra phase shifts.
 opts=[]
 for v in range(1,2*N+1):
  labels=[(0,0),(2,2),(2,-2),(0,-4),(0,4),(2,0)] if v%2==0 else [(1,0),(3,0),(1,1),(1,-1),(3,1),(3,-1)]
  # Low odd speeds disproportionately useful; limit high odd choices
  if v%2 and v>min(45,N):continue
  for a,h in labels:opts.append((v,(F(a,4)+F(h,4)*r)%1))
 V=np.array([v for v,s in opts]);S=np.array([float(s) for v,s in opts]); q=len(opts)
 # sample dense grid, plus exact rational seed boundaries and midpoints between seed endpoints
 t=np.unique(np.r_[np.linspace(0,1,4097),np.concatenate([(np.arange(v+1)+x)/v for v in range(2,2*N+1,2) for x in [-float(r),0,float(r)]])]);t=t[(t>=0)&(t<=1)]
 mask=np.abs(np.mod(t[:,None]*V+S+.5,1)-.5)<=float(r)+1e-12
 # simplify repeated rows
 mat=csr_matrix(np.unique(mask,axis=0).astype(float))
 distinct=csr_matrix((np.ones(q),(V-1,np.arange(q))),shape=(2*N,q))
 A=vstack([mat,distinct,csr_matrix(np.ones((1,q)))],format='csr')
 lb=np.r_[np.ones(mat.shape[0]),np.zeros(2*N),0];ub=np.r_[np.full(mat.shape[0],np.inf),np.ones(2*N),n]
 res=milp(np.ones(q),integrality=np.ones(q),bounds=Bounds(np.zeros(q),np.ones(q)),constraints=LinearConstraint(A,lb,ub),options={'time_limit':15,'mip_rel_gap':0})
 result=dict(n=n,N=N,vars=q,coverage_rows=mat.shape[0],status=int(res.status),message=res.message,delta_num=r.numerator,delta_den=r.denominator)
 if res.x is not None:
  choice=np.flatnonzero(res.x>.5);v=[opts[i][0] for i in choice]; s=[opts[i][1] for i in choice]
  while len(v)<n:v.append(max(v)+1);s.append(F(0))
  ok,ivs,gap=check_cover_exact(v,s,r);result.update(exact_cover=ok,gap=str(gap),certificate=dict(n=n,disproves_up_to=n,speed_family='structural-MILP',max_v=max(v),v=v,s_num=[x.numerator for x in s],s_den=[x.denominator for x in s],delta_num=r.numerator,delta_den=r.denominator,inv_delta=float(1/r),num_intervals=len(ivs)))
 return result
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=3) as pool:
  fs={pool.submit(task,n):n for n in [43,44,48,60,72,84,90,94]}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['status'],a.get('exact_cover'),a['message'],flush=True)
    with open('discrete.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
