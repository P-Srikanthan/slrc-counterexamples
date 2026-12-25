"""Exact two-free-phase disjunction feasibility at rational witness points.
Phase endpoints suffice for finite closed membership constraints. If no endpoint pair covers the points,
no two continuous phases work for these fixed speeds and fixed remaining shifts at this radius.
No claim about other speeds/phase choices/topologies. Recheck full interval union for every potential pass.
"""
from pathlib import Path
import sys,json,math,random,collections
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;here=root/'run7'
sys.path[:0]=[str(root/'run3'),str(root/'run/solver_src'),str(root/'run6')]
from driver import cert,slp_polish_worker,exact_peaks_fast,smooth_vector
from exact_verifier import check_cover_exact
from threshold_screen import screen
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json'))
V=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0642IST_06.json'))
targets=V['remaining_target_dimensions'];best={a['n']:a['certificate'] for a in P['best_numerical_diagnostics']}
pairs={a['n']:a for a in P['exact_disjoint_pair_obstructions']}
def exact_gaps(v,s,r):
 D=math.lcm(r.denominator,*(x.denominator for x in s));L=D*math.lcm(*v);R=int(r*D);iv=[]
 for w,z in zip(v,s):
  f=L//(D*w);p=int(z*D)
  for k in range(math.ceil(z-r),math.floor(z+w+r)+1):
   a=max(0,(D*k-p-R)*f);b=min(L,(D*k-p+R)*f)
   if a<=b:iv.append((a,b))
 iv.sort();front=0;g=[]
 for a,b in iv:
  if a>front:g.append((F(front,L),F(a,L)))
  front=max(front,b)
 if front<L:g.append((F(front,L),F(1)))
 return g
def witness_points(g,limit,rng):
 if not g:return []
 g=sorted(g,key=lambda x:x[1]-x[0],reverse=True)
 long=g[:limit//2];rest=g[limit//2:]
 if len(rest)>limit-len(long):rest=rng.sample(rest,limit-len(long))
 return [(a+b)/2 for a,b in long+rest]
def phase_arcs(w,points,r,D=None):
 D= D or math.lcm(r.denominator,*(t.denominator for t in points));rad=int(r*D);E=collections.defaultdict(lambda:[0,0]);active=0
 for i,t in enumerate(points):
  x=(-w*int(t*D))%D;a=(x-rad)%D;b=(x+rad)%D;bit=1<<i
  E[a][0]|=bit;E[b][1]|=bit
  if a>b:active|=bit
 # Closed arcs: add starts before recording boundary; remove ends after.
 candidates=[]
 for x,(a,b) in sorted(E.items()):
  active|=a;candidates.append((x,active));active&=~b
 return D,candidates
def pair_phase(pa,pb,count):
 D,A=pa;E,B=pb;assert D==E
 allmask=(1<<count)-1
 # For each uncovered point in first phase, bit mask of second phases satisfying it.
 masks=[0]*count
 for j,(p,bits) in enumerate(B):
  while bits:
   k=bits&-bits;i=k.bit_length()-1;masks[i]|=1<<j;bits^=k
 full=(1<<len(B))-1
 for x,a in sorted(A,key=lambda z:z[1].bit_count(),reverse=True):
  missing=allmask^a;y=full
  while missing and y:
   k=missing&-missing;i=k.bit_length()-1;y&=masks[i];missing^=k
  if y:
   j=(y&-y).bit_length()-1
   return F(x,D),F(B[j][0],D)
 return None
def job(n,mode,seed):
 rng=random.Random(seed);c=best[n];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(1,n+1)-F(1,10**10)
 # removal: one obstruction pair (different from prior removal of one endpoint in ALL pairs);
 # non-equality cases select high active peak scores and a low runner.
 if n in pairs and mode==0:
  u,w=pairs[n]['pairs'][rng.randrange(pairs[n]['pair_count'])]['speeds']
  ids=[v.index(u),v.index(w)] if u in v and w in v else rng.sample(range(n),2)
 else:
  ph=np.array(list(map(float,s)));g,pk=exact_peaks_fast(np.array(v,dtype=float),ph)
  deg=collections.Counter(i for h,a,b,t in pk if h>=g-.0001 for i in (a,b))
  rank=sorted(range(n),key=lambda i:-deg[i]);ids=[rng.choice(rank[:min(10,n)]),rng.choice(rank[:min(25,n)])]
  if ids[0]==ids[1]:ids[1]=(ids[1]+1)%n
 fixed=[(w,z) for i,(w,z) in enumerate(zip(v,s)) if i not in ids];vf=[w for w,z in fixed];sf=[z for w,z in fixed];removed=[v[i] for i in ids]
 G=exact_gaps(vf,sf,r);points=witness_points(G,90,rng)
 menu=set(removed)|{x for w in removed for x in range(max(1,w-9),w+10)}|{x for w in removed for x in [max(1,w//2),2*w,3*w]}|set(range(2*n-8,2*n+11))|set(smooth_vector(n+28,[7,11,13][mode]))
 menu=sorted(x for x in menu-set(vf) if 0<x<=8*n)
 # compute exact bitsets for all finite witness constraints once for each speed.
 D=math.lcm(r.denominator,*(t.denominator for t in points));cache={w:phase_arcs(w,points,r,D) for w in menu}
 # Candidate speed pairs: at least one near original speed, then assorted other pairs. Explicit finite budget.
 combos=[(a,b) for i,a in enumerate(menu) for b in menu[i+1:]]
 combos.sort(key=lambda p:(min(abs(p[0]-removed[0])+abs(p[1]-removed[1]),abs(p[1]-removed[0])+abs(p[0]-removed[1]))+rng.random()*4))
 chosen=combos[:100]+rng.sample(combos[100:],min(50,len(combos[100:])))
 stats=collections.Counter();details=[];bestc=None;bestg=float('inf');survivors=[]
 for u,w in chosen:
  stats['speed_pairs_tested']+=1;q=pair_phase(cache[u],cache[w],len(points))
  if q is None:
   stats['exact_finite_point_infeasible']+=1
   if len(details)<10:details.append(dict(speeds=[u,w],status='finite-point-infeasible'))
   continue
  stats['initial_feasible']+=1;tt=list(points)
  for k in range(6):
   vv=vf+[u,w];ss=sf+list(q);gap=exact_gaps(vv,ss,r)
   stats['exact_gap_evaluations']+=1
   if not gap:
    ok,iv,_=check_cover_exact(vv,ss,r);assert ok
    cc=dict(n=n,v=vv,s_num=[x.numerator for x in ss],s_den=[x.denominator for x in ss],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=math.ceil(1/r)-2,exact_cover=True,num_intervals=len(iv),max_v=max(vv),speed_family='exact-two-free-phase-CEGAR')
    details.append(dict(speeds=[u,w],status='strict-exact-pass',certificate=cc));return dict(n=n,mode=mode,seed=seed,removed_speeds=removed,fixed_v=vf,fixed_s=[str(z) for z in sf],initial_points=[str(t) for t in points],target_radius=str(r),initial_gap_count=len(G),selection_menu=menu,stats=dict(stats),details=details,certificate=cc,approx_gamma=float(r))
   survivors.append((float(sum((b-a for a,b in gap),F(0))),vv,ss,u,w))
   tt=sorted(set(tt+witness_points(gap,45,rng)))
   q=pair_phase(phase_arcs(u,tt,r),phase_arcs(w,tt,r),len(tt))
   if q is None:
    stats['refined_finite_point_infeasible']+=1;details.append(dict(speeds=[u,w],status='refined-finite-point-infeasible',points=[str(t) for t in tt]));break
  else:stats['bounded_cegar_unresolved']+=1
 # SLP polish best few *numerically* even if exact infeasible with other shifts held fixed.
 seen=set()
 for gap,vv,ss,u,w in sorted(survivors,key=lambda x:x[0]):
  if (u,w) in seen:continue
  seen.add((u,w));g,zz=slp_polish_worker((vv,np.array(list(map(float,ss))),45));cc=cert(vv,zz,g,'exact-two-free-phase-CEGAR-SLP');details.append(dict(speeds=[u,w],status='polished-diagnostic',gap_measure=gap,approx_gamma=g,certificate=cc));stats['polished']+=1
  if g<bestg:bestg=g;bestc=cc
  if cc['exact_cover'] and F(cc['delta_num'],cc['delta_den'])<F(1,n+1):bestc=cc;break
  if len(seen)>=3:break
 return dict(n=n,mode=mode,seed=seed,removed_speeds=removed,fixed_v=vf,fixed_s=[str(z) for z in sf],initial_points=[str(t) for t in points],target_radius=str(r),initial_gap_count=len(G),selection_menu=menu,tested_pairs=[list(x) for x in chosen],stats=dict(stats),details=details,certificate=bestc,approx_gamma=float(F(bestc['delta_num'],bestc['delta_den'])) if bestc else None)
if __name__=='__main__':
 jobs=[(n,m,260144000+i) for i,(n,m) in enumerate([(n,0) for n in targets]+[(n,1) for n in [59,61,62,69,71,85,86,87,88,94]])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=3) as ex:
  fs={ex.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['mode'],x['stats'],x['approx_gamma'],flush=True)
    with open(here/'pair_cegar_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
