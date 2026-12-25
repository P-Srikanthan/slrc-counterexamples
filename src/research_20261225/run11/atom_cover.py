"""Full continuous finite-menu covering via exact atom signatures. No sampled constraint rows.
Each exact atom between interval endpoints must be covered; closed coverage follows by closure.
MILP only proposes selections; checked exact afterward; status 2 alone is numerical, not proof."""
from pathlib import Path
import sys,json,math,random,collections,hashlib
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
root=Path(__file__).resolve().parent.parent;here=root/'run11'
sys.path[:0]=[str(root/'run3'),str(root/'run6'),str(root/'run/solver_src')]
from gap_opt import best,eq,P,V
from exact_verifier import check_cover_exact
Q=10**7
def raw(c):return c['v'],[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])]
def norm(c,anchor):
 v,s=raw(c);i=v.index(anchor) if anchor in v else v.index(min(v));t=-s[i]/v[i]
 return {w:(z+w*t)%1 for w,z in zip(v,s)}
def snap(x):return F(round(x*Q),Q)%1
def menu(n,mode,seed):
 rng=random.Random(seed);c=eq.get(n,best[n]);v,s=raw(c);anchor=min(v);base=norm(c,anchor);d=collections.defaultdict(set);tau=F(1,n+1)
 for w,z in base.items():
  d[w].add(z)
  # Smaller radius forces changes; include precise offsets at two scales.
  for k in [-1,1]:d[w].add((z+k*F(1,10**6))%1);d[w].add((z+k*tau/8)%1)
 # Prior exact equality seed and nearby strict donor configurations.
 records=[x['raw'] for x in V['audit_records'] if x['status']=='PASS-exact' and 43<=x['raw']['n']<=94]
 by={}
 for x in records:
  m=x['n'];r=F(x['delta_num'],x['delta_den'])
  if m not in by or r<F(by[m]['delta_num'],by[m]['delta_den']):by[m]=x
 donors=[by[m] for m in sorted(by,key=lambda m:abs(m-n))[:2]]
 if mode:donors += [eq[m] for m in sorted(eq,key=lambda m:abs(m-n)) if m!=n][:2]
 for cc in donors:
  q=norm(cc,anchor)
  # Align by a circular time shift determined from anchor; pick best reflected phase profile.
  opts=[]
  for sign in [1,-1]:
   for k in range(anchor):
    z={w:(sign*x+F(k*w,anchor))%1 for w,x in q.items()}
    score=sum(min((x-base[w])%1,(base[w]-x)%1) for w,x in z.items() if w in base)
    opts.append((score,z))
  z=min(opts,key=lambda a:a[0])[1]
  for w,x in z.items():d[w].add(snap(x))
 # Structural options: zero-phase evens and shifted odd speeds, restricted to moderate speed.
 for w in range(2,2*n+5,2):d[w].add(F(0))
 for w in range(3,2*n+3,2):
  if w in d or w%3==0 or w%5==0:
   d[w].add(F(1,4));d[w].add(F(3,4))
 # exact point-based alternatives for bottleneck forced times, with single phase per chosen new speed.
 A=next((x for x in P['maximum_bottleneck_cycle_jobs'] if x['n']==n),None)
 if A:
  T=[F(x['time']) for x in A['cycle']]
  for w in sorted(set(range(1,2*n+5))-set(d)):
   for t in T:d[w].add(snap(-w*t))
 return sorted((w,z) for w,ss in d.items() for z in ss)
def masks(opts,r):
 D=math.lcm(r.denominator,*(z.denominator for v,z in opts));V=math.lcm(*(v for v,z in opts));L=D*V;R=int(r*D);events={}
 def put(t,start,bit):
  if t not in events:events[t]=[0,0]
  events[t][start]|=bit
 for i,(w,z) in enumerate(opts):
  f=V//w;p=int(z*D);bit=1<<i
  for k in range(math.ceil(z-r),math.floor(z+w+r)+1):
   a=max(0,(k*D-p-R)*f);b=min(L,(k*D-p+R)*f)
   if a<b:put(a,0,bit);put(b,1,bit)
 events.setdefault(0,[0,0]);events.setdefault(L,[0,0]);prev=0;active=0;rows=set();atoms=0
 for t,(beg,end) in sorted(events.items()):
  if t>prev:
   atoms+=1
   if not active:return None,dict(atoms_examined=atoms,events=len(events),gap=[str(F(prev,L)),str(F(t,L))],status='EXACT_MENU_UNCOVERED_ATOM')
   rows.add(active)
  active=(active&~end)|beg;prev=t
 assert prev==L and active==0
 return rows,dict(atoms_examined=atoms,events=len(events),unique_rows=len(rows),status='FULL_MENU_COVERS')
def indices(m):
 while m:
  b=m&-m;yield b.bit_length()-1;m^=b
def reduce_rows(rows):
 # Drop superset rows: any selection hitting a contained row also hits this row.
 kept=[];by=collections.defaultdict(list);comparisons=0
 for m in sorted(rows,key=lambda x:(x.bit_count(),x)):
  found=False;ids=list(indices(m))
  for i in ids:
   for q in by[i]:
    comparisons+=1
    if q&m==q:found=True;break
   if found:break
   if comparisons>=5000000:break
  if not found:
   kept.append(m);i=min(ids,key=lambda x:len(by[x]));by[i].append(m)
  if comparisons>=5000000:
   # Continue without pruning; exact equivalent constraints remain.
   return list(set(kept)|{q for q in rows if q.bit_count()>=m.bit_count()}),comparisons
 return kept,comparisons
def solve(opts,rows,n):
 M=len(opts);I=[];J=[];lo=[];hi=[]
 def add(ids,l,u):
  j=len(lo);I.extend([j]*len(ids));J.extend(ids);lo.append(l);hi.append(u)
 for m in rows:add(list(indices(m)),1,np.inf)
 by=collections.defaultdict(list)
 for i,(v,z) in enumerate(opts):by[v].append(i)
 for ids in by.values():add(ids,0,1)
 add(list(range(M)),0,n)
 mat=coo_matrix((np.ones(len(I)),(I,J)),shape=(len(lo),M)).tocsc()
 ans=milp(np.ones(M),integrality=np.ones(M),bounds=Bounds(np.zeros(M),np.ones(M)),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':15,'mip_rel_gap':.03})
 chosen=np.flatnonzero(ans.x>.5).tolist() if ans.x is not None else []
 return chosen,dict(status=int(ans.status),message=ans.message,objective=float(ans.fun) if ans.fun is not None else None,nodes=getattr(ans,'mip_node_count',None),rows=len(lo),options=M)
def job(n,seed,mode):
 r=F(1,n+1)-F(1,10**9);opts=menu(n,mode,seed);rows,info=masks(opts,r);out=dict(n=n,seed=seed,mode=mode,radius=str(r),option_count=len(opts),menu=[[w,str(z)] for w,z in opts],atom_summary=info)
 if rows is None:return out
 rows2,cmp=reduce_rows(rows);out.update(reduced_rows=len(rows2),dominance_tests=cmp);chosen,log=solve(opts,rows2,n);out['MILP']=log
 if not chosen:return out
 v=[opts[i][0] for i in chosen];s=[opts[i][1] for i in chosen];assert len(v)==len(set(v))<=n
 for w in range(1,10000):
  if len(v)==n:break
  if w not in v:v.append(w);s.append(F(0))
 ok,iv,_=check_cover_exact(v,s,r);out['certificate']=dict(n=n,v=v,s_num=[z.numerator for z in s],s_den=[z.denominator for z in s],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=math.ceil(1/r)-2 if ok else n-1,max_v=max(v),num_intervals=len(iv),speed_family='exact-complete-atom-menu',exact_cover=ok)
 return out
if __name__=='__main__':
 # Synthetic menu verifies atom enumeration with a known full circle single runner.
 a,m=masks([(1,F(0))],F(1,2));assert a=={1} and m['status']=='FULL_MENU_COVERS';a,m=masks([(1,F(0))],F(1,4));assert a is None;print('atom fixtures PASS',flush=True)
 jobs=[(n,260163000+i,m) for i,(n,m) in enumerate((n,m) for n in [58,59,60,61,62,68,69,71,72,75,78,85,86,87,88,94] for m in [0,1])]
 with ProcessPoolExecutor(max_workers=3) as p:
  fs={p.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['mode'],a['atom_summary']['status'],a['atom_summary'].get('unique_rows'),a.get('reduced_rows'),a.get('MILP',{}).get('status'),bool(a.get('certificate')),flush=True)
    with open(here/'atom_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
