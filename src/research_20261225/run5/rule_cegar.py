"""Finite rational phase-rule CEGAR from zero-phase even base with one fewer runner.
MILP feasibility is heuristic; exact rational gap and final certificate determine PASS."""
from pathlib import Path
import sys,json,math,time
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
root=Path(__file__).resolve().parent.parent;HERE=root/'run5';sys.path.insert(0,str(root/'run3'))
from driver import cert,slp_polish_worker,exact_peaks_fast
from structural import gap_arcs
from exact_verifier import check_cover_exact
# rational gap enumeration; no dependence on grid
def gaps(v,s,r):
 a=[]
 for vi,si in zip(v,s):
  for k in range(math.ceil(si-r),math.floor(si+vi+r)+1):
   l=max(F(0),(k-si-r)/vi);u=min(F(1),(k-si+r)/vi)
   if l<=u:a.append((l,u))
 a.sort();f=F(0);g=[]
 for l,u in a:
  if l>f:g.append((f,l))
  f=max(f,u)
 if f<1:g.append((f,F(1)))
 return g
def pattern(n,mode):
 N=n+1;ev=set(range(2,2*N+1,2))
 A={4,8,12,16,20,24,32,36,40,48,60,64,72,80,96,108,120,128,144,180,192,216,240,384,432}
 B={4,8,12,16,20,24,32,40,48,60,80,96,120,128,160}
 if mode==0:variable=ev&A
 else:variable=ev&B|{v for v in ev if v>=2*N-6}
 fixed=sorted(ev-variable)
 odds={3,5,7,9,11,15,21,25,27,33,35,45,49,63,75,81,105,135,189}
 if mode==0:menu=sorted(variable|{x for x in odds if x<=3*N}|{x for x in A if x>2*N and x<=6*N})
 else:menu=sorted(variable|{x for x in odds if x<=2*N}|{2*N+2,2*N+4,3*N,4*N,6*N})
 opts=[]
 for v in menu:
  anchors=[F(0),F(1,2)] if v%2==0 else [F(1,4),F(3,4)]
  beta=range(-8,9) if mode==0 else range(-12,13)
  for p in sorted({(a+F(b,4*(N+1)))%1 for a in anchors for b in beta}):opts.append((v,p))
 return fixed,opts,n-len(fixed)
def hitrow(opts,t,r):
 # All option shifts have denominators dividing 4(N+1). Exact comparison by integral arithmetic.
 D=math.lcm(t.denominator,r.denominator,*(s.denominator for v,s in opts))
 T=int(t*D);R=int(r*D)
 return tuple(i for i,(v,s) in enumerate(opts) if min((v*T+int(s*D))%D,(-v*T-int(s*D))%D)<=R)
def solve(opts,K,rows,limit):
 m=len(opts);I=[];J=[];X=[];lo=[];hi=[]
 def row(ids,l,u):
  ix=len(lo);I.extend([ix]*len(ids));J.extend(ids);X.extend([1]*len(ids));lo.append(l);hi.append(u)
 row(list(range(m)),K,K);by={}
 for j,(v,s) in enumerate(opts):by.setdefault(v,[]).append(j)
 for ids in by.values():row(ids,0,1)
 for ids in rows:row(list(ids),1,np.inf)
 mat=coo_matrix((X,(I,J)),shape=(len(lo),m)).tocsc()
 # prefer simple shifts and original even speeds to anchor rule.
 obj=np.array([.01*(v%2)+.0001*(v/100)+.00001*float(min(s,1-s)) for v,s in opts])
 res=milp(obj,integrality=np.ones(m),bounds=Bounds(np.zeros(m),np.ones(m)),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':limit,'mip_rel_gap':.2})
 ids=np.flatnonzero(res.x>.5).tolist() if res.x is not None else []
 selected=[opts[i] for i in ids] if len(ids)==K else []
 return selected,dict(status=int(res.status),message=res.message,rows=len(rows),vars=m,solution=bool(selected),nodes=getattr(res,'mip_node_count',None))
def job(n,mode,seed):
 r=F(100000-1,100000*(n+1));vf,opts,K=pattern(n,mode);sf=[F(0)]*len(vf);G=gaps(vf,sf,r);rows=set();logs=[];best=None;iterations=[]
 def insert(g):
  ct=0
  for a,b in g:
   for t in [(a+b)/2,(3*a+b)/4,(a+3*b)/4]:
    row=hitrow(opts,t,r)
    if row not in rows:rows.add(row);ct+=1
  return ct
 # Start with midpoints at a subset, then exact counterexample generation.
 insert(G[::max(1,len(G)//150)])
 for j in range(6):
  sel,log=solve(opts,K,rows,8);log['iteration']=j
  if not sel:iterations.append(log);break
  v=vf+[x for x,y in sel];s=sf+[y for x,y in sel];assert len(v)==len(set(v))==n
  gap=gaps(v,s,r);log['exact_gap_count']=len(gap);log['gap_measure']=str(sum((b-a for a,b in gap),F(0)));log['selection']=[[x,str(y)] for x,y in sel]
  g,p=exact_peaks_fast(np.array(v,dtype=float),np.array(list(map(float,s))));gg,zz=slp_polish_worker((v,np.array(list(map(float,s))),35));cc=cert(v,zz,gg,'rational-rule-CEGAR-SLP')
  log.update(approx_gamma=gg,certificate=cc);iterations.append(log)
  if not gap:
   ok,iv,_=check_cover_exact(v,s,r);assert ok
   strict=dict(n=n,v=v,s_num=[x.numerator for x in s],s_den=[x.denominator for x in s],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=n,max_v=max(v),num_intervals=len(iv),speed_family='rational-rule-CEGAR',exact_cover=True)
   log['exact_rule_certificate']=strict
   break
  if cc['exact_cover'] and F(cc['delta_num'],cc['delta_den'])<F(1,n+1):break
  if not insert(gap):break
 return dict(n=n,mode=mode,seed=seed,fixed_count=len(vf),fixed_speeds=vf,option_count=len(opts),slots=K,initial_gaps=len(G),target_radius=str(r),iterations=iterations)
if __name__=='__main__':
 jobs=[(n,mode,260136000+i) for i,(n,mode) in enumerate((n,mode) for n in [79,58,59,60,61,62,68,71,72,75,78,85,86,88,90,92,94] for mode in [0,1])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=3) as ex:
  fs={ex.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['mode'],[(z['status'],z.get('exact_gap_count'),z.get('approx_gamma')) for z in x['iterations']],flush=True)
    with open(HERE/'rule_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
