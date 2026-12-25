"""Recombine whole rational witness families using exact point-constraint set cover.
Global option menu across different n and phases, not removal of a fixed incumbent subset.
MILP is numerical selection only; exact gap generation, strict coverage and SLP afterwards.
"""
from pathlib import Path
import sys,json,math,time,collections,hashlib
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csr_matrix,coo_matrix
root=Path(__file__).resolve().parent.parent;here=root/'run7'
sys.path[:0]=[str(root/'run3'),str(root/'run/solver_src'),str(root/'run6')]
from driver import cert,slp_polish_worker,exact_peaks_fast,smooth_vector
from exact_verifier import check_cover_exact
from threshold_screen import screen
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json'))
V=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0642IST_06.json'))
targets=V['remaining_target_dimensions']
best={a['n']:a['certificate'] for a in P['best_numerical_diagnostics']}
eq={a['n']:a for a in P['best_exact_gamma_diagnostics']}
known={}
for a in V['audit_records']:
 c=a['raw'];n=c['n'];r=F(c['delta_num'],c['delta_den'])
 if a['status']=='PASS-exact' and 43<=n<=94 and (n not in known or r<F(known[n]['delta_num'],known[n]['delta_den'])):known[n]=c
Q=10**8
def frac(c):return c['v'],[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])]
def normalize(c,sgn=1):
 v,s=frac(c);a=2 if 2 in v else min(v);i=v.index(a);t=-s[i]/a
 return {w:(sgn*(q+w*t))%1 for w,q in zip(v,s)}
def snap(x):return round(x*Q)%Q
def phase_vector(n,sel,r,fam):
 v=[a for a,b in sel];s=[F(b,Q) for a,b in sel];ok,iv,_=check_cover_exact(v,s,r)
 return dict(n=n,v=v,s_num=[x.numerator for x in s],s_den=[x.denominator for x in s],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=math.ceil(1/r)-2 if ok else n-1,max_v=max(v),num_intervals=len(iv),speed_family=fam,exact_cover=ok)
def gaps(sel,r):
 s=[F(b,Q) for a,b in sel];iv=[]
 for (v,b),z in zip(sel,s):
  for k in range(math.ceil(z-r),math.floor(z+v+r)+1):
   a=max(F(0),(k-z-r)/v);b=min(F(1),(k-z+r)/v)
   if a<=b:iv.append((a,b))
 iv.sort();f=F(0);g=[]
 for a,b in iv:
  if a>f:g.append((f,a))
  f=max(f,b)
 if f<1:g.append((f,F(1)))
 return g
def menu(n,mode,rng):
 c=best[n];ref=normalize(c);donors=[(n,c)]
 # Choose nearest certified smaller and larger families, plus near-equality neighbors.
 neighbors=sorted(known,key=lambda a:(abs(a-n),a))[:4]
 if mode==0:neighbors=neighbors[:2]
 for m in neighbors:donors.append((m,known[m]))
 for m in sorted(eq,key=lambda a:abs(a-n))[:3 if mode else 1]:
  if m!=n:donors.append((m,eq[m]))
 if mode==2: # diverse p-smooth alternatives and alternate phase anchors
  families=[7,11,13]
 else:families=[7,11] if mode==1 else [11]
 d=collections.defaultdict(set);inc=set()
 for w,z in ref.items():d[w].add(snap(z));inc.add((w,snap(z)))
 for m,c in donors:
  ds=normalize(c)
  # Align via common-speed anchor 2, choose reflection and half-period translation with most close phases.
  choices=[]
  for sign in [1,-1]:
   for t in [F(0),F(1,2)]:
    z={w:(sign*x+w*t)%1 for w,x in ds.items()}
    score=sum(float(min((x-ref[w])%1,(ref[w]-x)%1)) for w,x in z.items() if w in ref)
    choices.append((score,z))
  ds=min(choices,key=lambda a:a[0])[1]
  for w,z in ds.items():
   d[w].add(snap(z))
   anchor=F(round(z*4),4)
   f=(anchor+(z-anchor)*F(m+1,n+1))%1
   d[w].add(snap(f))
   if mode==1:
    if w in ref and min((ref[w]-f)%1,(f-ref[w])%1)<F(1,8):
     diff=(f-ref[w]+F(1,2))%1-F(1,2);d[w].add(snap(ref[w]+diff/2))
 for w in range(2,2*(n+2)+1,2):d[w].add(0)
 for p in families:
  for w in smooth_vector(n+15,p):
   d[w].add(0 if w%2==0 else Q//4)
   if mode==2 and w%2:d[w].add(3*Q//4)
 if mode==2:
  for w in list(d):
   a=ref.get(w,F(0) if w%2==0 else F(1,4))
   for j in [-2,-1,1,2]:d[w].add(snap(a+F(j,4*(n+1))))
 opts=sorted((w,b) for w,ss in d.items() for b in ss)
 return opts,inc,[m for m,c in donors]
def hit(opts,t,r):
 D=math.lcm(t.denominator,r.denominator,Q);T=int(t*D);R=int(r*D);scale=D//Q
 return tuple(i for i,(v,p) in enumerate(opts) if (z:=(v*T+p*scale)%D)<=R or z>=D-R)
def solve(opts,inc,rows,n,limit,mode):
 m=len(opts); by=collections.defaultdict(list)
 for i,(v,p) in enumerate(opts):by[v].append(i)
 I=[];J=[];lo=[];hi=[]
 def add(ids,l,u):
  h=len(lo);I.extend([h]*len(ids));J.extend(ids);lo.append(l);hi.append(u)
 add(list(range(m)),n,n)
 for ids in by.values():add(ids,0,1)
 # Each finite point receives nonnegative slack; weighted gap constraints prioritize exact coverage.
 # Slack is continuous [0,1], option vars binary; incumbent similarity tiny tie preference.
 for j,ids in enumerate(rows):add(list(ids)+[m+j],1,np.inf)
 mat=coo_matrix((np.ones(len(I)),(I,J)),shape=(len(lo),m+len(rows))).tocsc()
 obj=np.r_[np.array([0.0001*(x not in inc)+1e-7*x[0] for x in opts]),np.ones(len(rows))]
 res=milp(obj,integrality=np.r_[np.ones(m,dtype=int),np.zeros(len(rows),dtype=int)],bounds=Bounds(np.zeros(m+len(rows)),np.ones(m+len(rows))),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':limit,'mip_rel_gap':.02})
 ids=np.flatnonzero(res.x[:m]>.5) if res.x is not None else []
 selected=[opts[i] for i in ids] if len(ids)==n else []
 return selected,dict(status=int(res.status),message=res.message,constraints=len(rows),options=m,objective=float(res.fun) if res.fun is not None else None,nodes=getattr(res,'mip_node_count',None))
def job(n,mode,seed):
 rng=np.random.default_rng(seed);r=F(99999,100000*(n+1));opts,inc,donors=menu(n,mode,rng)
 # exact grid plus exact gap midpoints from incumbent. Finite restrictions are neither proof nor exhaustive over shifts.
 grid=1009 if mode<2 else 1511
 rows=set(hit(opts,F(j,grid),r) for j in range(grid))
 base=sorted(inc);g0=gaps(base,r);rows.update(hit(opts,(a+b)/2,r) for a,b in g0)
 logs=[];bestg=float('inf');bestc=None
 for step in range(4):
  selected,status=solve(opts,inc,sorted(rows),n,5.0,mode)
  status.update(iteration=step,seed=seed,n=n,mode=mode)
  if not selected:logs.append(status);break
  assert len({a for a,b in selected})==n
  g=gaps(selected,r);v=[a for a,b in selected];z=np.array([b/Q for a,b in selected])
  status.update(selected=[[a,b] for a,b in selected],exact_target_gap_count=len(g),total_gap_measure=str(sum((b-a for a,b in g),F(0))))
  if not g:
   cc=phase_vector(n,selected,r,'whole-family-exact-CEGAR');assert cc['exact_cover'];status.update(certificate=cc,approx_gamma=float(r));logs.append(status);bestc=cc;break
  val,zz=slp_polish_worker((v,z,35));cc=cert(v,zz,val,'whole-family-recombination-SLP')
  status.update(certificate=cc,approx_gamma=val);logs.append(status)
  if val<bestg:bestg=val;bestc=cc
  if cc['exact_cover'] and F(cc['delta_num'],cc['delta_den'])<F(1,n+1):break
  old=len(rows)
  # Midpoints and extremes; both exact rational.
  for a,b in g:
   rows.add(hit(opts,(a+b)/2,r))
   if step>=1:rows.add(hit(opts,(3*a+b)/4,r));rows.add(hit(opts,(a+3*b)/4,r))
  if len(rows)==old:break
 return dict(n=n,mode=mode,seed=seed,donor_dimensions=donors,option_count=len(opts),initial_gap_count=len(g0),target_radius=str(r),iterations=logs,certificate=bestc,approx_gamma=float(F(bestc['delta_num'],bestc['delta_den'])) if bestc else None)
if __name__=='__main__':
 jobs=[(n,m,260143000+i) for i,(n,m) in enumerate([(n,m) for n in [58,59,60,61,62,68,69,70,71,72,73,74,75,76,77,78,85,86,87,88,89,90,91,92,93,94] for m in [0,1]]+[(n,2) for n in [59,61,62,69,71,85,86,87,88,94]])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=5) as ex:
  fs={ex.submit(job,*j):j for j in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['mode'],x['approx_gamma'],[(a['status'],a.get('exact_target_gap_count')) for a in x['iterations']],flush=True)
    with open(here/'recombine_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
