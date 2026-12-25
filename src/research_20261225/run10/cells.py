"""Variable-boundary interval-chain MILP, not point-only MILP or fixed chain. 
Partition into cells, choose any eligible covering interval; shared cell cuts are variables.
A feasible numerical solution is only a proposal; exact SLP and rational cover follow."""
from pathlib import Path
import sys,json,math
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
root=Path(__file__).resolve().parent.parent;here=root/'run10'
sys.path[:0]=[str(root/'run3'),str(root/'run6'),str(root/'run/solver_src')]
from driver import parse,cert,slp_polish_worker,exact_peaks_fast
from threshold_screen import screen
from exact_verifier import check_cover_exact
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json'));E={c['n']:c for c in P['best_exact_gamma_diagnostics']}
def chain(v,s,r):
 iv=[]
 for i,(w,z) in enumerate(zip(v,s)):
  for k in range(math.ceil(z-r),math.floor(z+w+r)+1):iv.append(((k-z-r)/w,(k-z+r)/w,i,k))
 iv.sort();f=F(0);out=[];j=0
 while f<1:
  b=None
  while j<len(iv) and iv[j][0]<=f:
   if b is None or iv[j][1]>b[1]:b=iv[j]
   j+=1
  assert b is not None and b[1]>f
  out.append(b);f=b[1]
 cuts=[F(0)]
 for a,b in zip(out,out[1:]):cuts.append((a[1]+b[0])/2)
 cuts.append(F(1));assert all(a<=b for a,b in zip(cuts,cuts[1:]))
 return cuts,out
def solve(c,trust,margin,jitter):
 n,v=c['n'],c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];tau=F(1,n+1);r=1/(n+1+margin);cuts,ch=chain(v,s,tau);T=np.array(list(map(float,cuts)));m=len(ch)
 # phase vars ds/trust, cut vars dt/jitter, abs ds auxiliary objective. All variables O(1).
 z=np.array(list(map(float,s)));N=n+m+1+n;lb=[-1.]*n+[-1.]*(m+1)+[0.]*n;ub=[1.]*N;lb[0]=ub[0]=0;lb[n]=ub[n]=lb[n+m]=ub[n+m]=0
 obj=[0.]*(n+m+1)+[1.]*n;integ=[0]*N;I=[];J=[];X=[];lo=[];hi=[];scale=1e4
 def row(d,l=-np.inf,u=np.inf):
  ix=len(lo);lo.append(l);hi.append(u)
  for j,x in d.items():I.append(ix);J.append(j);X.append(x)
 for i in range(n):
  q=n+m+1+i;row({i:1,q:-1},u=0);row({i:-1,q:-1},u=0)
 # Enumerate all intervals which could cover each entire variable cell.
 counts=[];options=[]
 for j in range(m):
  a,b=T[j],T[j+1];row({n+j:jitter*scale,n+j+1:-jitter*scale},u=(b-a)*scale)
  opts=[]
  for i,w in enumerate(v):
   zz=z[i];klo=math.ceil(w*(b-jitter)+zz-r-trust-1e-12);khi=math.floor(w*(a+jitter)+zz+r+trust+1e-12)
   for k in range(klo,khi+1):
    # minimum phase bounds at right, max phase bounds at left:
    # ds + w dt_left >= k-r-z-w*a; ds + w dt_right <= k+r-z-w*b
    L=(k-r-zz-w*a)*scale;U=(k+r-zz-w*b)*scale;opts.append((i,k,L,U))
  counts.append(len(opts));options.append(opts)
  if not opts:return None,dict(status='empty_cell',cells=m,first_empty=j,options_total=sum(counts))
  ys=[]
  for i,k,L,U in opts:
   # select exactly one interval if disjunctive; conservative big-M based on box
   d1={i:trust*scale,n+j:v[i]*jitter*scale};d2={i:trust*scale,n+j+1:v[i]*jitter*scale}
   if len(opts)==1:row(d1,l=L);row(d2,u=U);continue
   bvar=len(obj);ys.append(bvar);obj.append(0.);lb.append(0.);ub.append(1.);integ.append(1)
   M1=max(0,L+trust*scale+v[i]*jitter*scale);M2=max(0,trust*scale+v[i]*jitter*scale-U)
   row(dict(d1,**{})|{bvar:-M1},l=L-M1);row(d2|{bvar:M2},u=U+M2)
  if ys:row({q:1 for q in ys},1,1)
 mat=coo_matrix((X,(I,J)),shape=(len(lo),len(obj))).tocsc()
 ans=milp(np.array(obj),integrality=np.array(integ),bounds=Bounds(lb,ub),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':12,'mip_rel_gap':.05})
 info=dict(status=int(ans.status),message=ans.message,solution=ans.x is not None,cells=m,options_total=sum(counts),multi_cells=sum(x>1 for x in counts),max_options=max(counts),binary=sum(integ),rows=len(lo),objective=float(ans.fun) if ans.fun is not None else None)
 if ans.x is None:return None,info
 return (z+trust*ans.x[:n])%1,info
def job(n,seed,mode):
 c=E[n];trust=[.01,.025,.07][mode];jitter=[.00005,.0002,.0005][mode];margin=.005
 z,log=solve(c,trust,margin,jitter);res=dict(n=n,seed=seed,mode=mode,trust=trust,jitter=jitter,margin=margin,MILP=log)
 if z is not None:
  v=c['v'];g,_=exact_peaks_fast(np.array(v,dtype=float),z);pre=cert(v,z,g,'variable-boundary-cell-MILP');g,ss=slp_polish_worker((v,z,45));cc=cert(v,ss,g,'variable-boundary-cell-MILP-SLP');res.update(raw_certificate=pre,certificate=cc,approx_gamma=g,threshold_screen=screen(cc))
 return res
if __name__=='__main__':
 jobs=[(n,260153000+i,mode) for i,(n,mode) in enumerate((n,mode) for n in sorted(E) for mode in [0,1,2])]
 with ProcessPoolExecutor(max_workers=3) as p:
  fs={p.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['mode'],a['MILP']['status'],a['MILP'].get('cells'),a['MILP'].get('binary'),a.get('approx_gamma'),flush=True)
    with open(here/'cells_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
