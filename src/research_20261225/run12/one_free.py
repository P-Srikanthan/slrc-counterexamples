"""Exact full-gap completion by one runner. For each removed index, every residual gap
[a,b] must be inside one band of replacement velocity w, so w(b-a)<=2r and
s lies on the circular arc [-r-wa,r-wb]. Exact integer arc intersection, no sampled points.
Finite cap explicitly reported. Also relaxed radius completions for joint SLP."""
from pathlib import Path
import sys,json,math,collections,random
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;here=root/'run12'
sys.path[:0]=[str(root/'run3'),str(root/'run6'),str(root/'run/solver_src')]
from driver import cert,slp_polish_worker,exact_peaks_fast
from exact_verifier import check_cover_exact
from threshold_screen import screen
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1113IST_11.json'))
V=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T1137IST_11.json'))
def integer_intervals(v,s,r):
 D=math.lcm(r.denominator,*(x.denominator for x in s));L=D*math.lcm(*v);R=int(r*L);iv=[]
 for i,(w,z) in enumerate(zip(v,s)):
  p=int(z*D);f=L//(D*w);rad=int(r*D)
  for k in range(math.ceil(z-r),math.floor(z+w+r)+1):
   a=max(0,(k*D-p-rad)*f);b=min(L,(k*D-p+rad)*f)
   if a<=b:iv.append((a,b,i))
 iv.sort();return L,R,iv
def gaps(iv,L,skip):
 end=0;out=[]
 for a,b,i in iv:
  if i==skip or b<=end:continue
  if a>end:out.append((end,a))
  end=b
 if end<L:out.append((end,L))
 return sorted(out,key=lambda ab:ab[1]-ab[0],reverse=True)
def arc_intersect(G,L,R,w):
 cur=[(0,L)]
 for a,b in G:
  width=2*R-w*(b-a)
  if width<0:return []
  x=(-R-w*a)%L;y=x+width
  if y<L:
   arcs=[(x,y)]+([(L,L)] if x==0 else [])
  elif y==L:arcs=[(x,L),(0,0)]
  else:arcs=[(x,L),(0,y-L)]
  cur=[(max(l,c),min(h,d)) for l,h in cur for c,d in arcs if max(l,c)<=min(h,d)]
  if not cur:return []
 # dedup boundary aliases
 return sorted(set(cur))
def raw(v,s,r,tag):
 ok,iv,_=check_cover_exact(v,s,r)
 return dict(n=len(v),v=v,s_num=[x.numerator for x in s],s_den=[x.denominator for x in s],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=math.ceil(1/r)-2 if ok else len(v)-1,max_v=max(v),speed_family=tag,num_intervals=len(iv),exact_cover=ok)
def job(c,seed,mode):
 n=c['n'];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];tau=F(1,n+1);old=F(c['delta_num'],c['delta_den']);rng=random.Random(seed)
 levels=[tau-F(1,10**10)] if mode==0 else [max(old,tau)+F(k,10**6) for k in (25,150,500)]
 stats=[];results=[];seen=set();cap=2400
 for r in levels:
  L,R,iv=integer_intervals(v,s,r);tested=0;cutoffs=0;feas=0;hits=[];maxspeed=0;total_gaps=0;need=0
  for i,u in enumerate(v):
   G=gaps(iv,L,i);total_gaps+=len(G);bound=2*R//(G[0][1]-G[0][0]) if G else cap+1;maxspeed=max(maxspeed,bound)
   if bound>cap:cutoffs+=1
   fixed=set(v)-{u}
   for w in range(1,min(cap,bound)+1):
    if w in fixed:continue
    tested+=1;A=arc_intersect(G,L,R,w)
    if not A:continue
    feas+=1
    # Choose midpoint of largest exact admissible arc; retain genuinely changed vectors.
    a,b=max(A,key=lambda x:x[1]-x[0]);z=F(a+b,2*L)%1
    if w==u and z==s[i]:continue
    vv=v.copy();ss=s.copy();vv[i]=w;ss[i]=z
    key=(i,w,z)
    if key in seen:continue
    seen.add(key)
    # Prefer changes of speed and broad admissible shift ranges.
    hits.append((w!=u,float(F(b-a,L)),rng.random(),i,w,z,vv,ss))
    if mode==0:
     cc=raw(vv,ss,r,'exact-one-free-runner-gap-arc');assert cc['exact_cover']
     results.append(dict(radius=str(r),removed=u,new_speed=w,new_shift=str(z),certificate=cc))
  stats.append(dict(radius=str(r),removed_runners=n,speed_tests=tested,cap_truncated_removals=cutoffs,max_necessary_speed_bound=maxspeed,residual_gap_count=total_gaps,feasible_speed_options=feas,unique_changed_options=len(hits)))
  if mode and hits:
   # retain both exact raw completions and SLP results, ranked by changed speed then arc width.
   hits.sort(reverse=True)
   picks=hits[:3]; other=[h for h in hits[3:] if h[0]]
   if other:picks+=rng.sample(other,min(2,len(other)))
   for change,width,_,i,w,z,vv,ss in picks:
    cc=raw(vv,ss,r,'exact-one-free-runner-relaxed');assert cc['exact_cover']
    gg,zz=slp_polish_worker((vv,np.array(list(map(float,ss))),45))
    polished=cert(vv,zz,gg,'exact-one-free-runner-relaxed-SLP')
    results.append(dict(radius=str(r),removed=v[i],new_speed=w,new_shift=str(z),certificate=cc,polished_certificate=polished,approx_gamma=gg,threshold_screen=screen(polished)))
 return dict(n=n,seed=seed,mode=mode,source_certificate=c,stats=stats,results=results)
def fixture():
 # arc selecting only phase zero, wrap endpoints and exact impossible width.
 assert arc_intersect([(0,2)],10,1,1)==[(9,9)]
 assert arc_intersect([(0,3)],10,1,1)==[]
 for w in range(1,12):
  for a in range(10):
   for b in range(a+1,11):
    A=arc_intersect([(a,b)],10,1,w)
    for z in range(10):
     expected=any(-1<=w*a+z-10*k and w*b+z-10*k<=1 for k in range(-2,15))
     got=any(l<=z<=h or (z==0 and h==10) for l,h in A)
     assert got==expected,(w,a,b,z,A)
if __name__=='__main__':
 fixture();print('exact arc fixture PASS',flush=True)
 C=P['exact_equality_witnesses'];best=[x['certificate'] for x in P['global_best_numerical_diagnostics']]
 jobs=[(c,260170000+i,0) for i,c in enumerate(C+best)]
 jobs += [(c,260171000+i,1) for i,c in enumerate(best)]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=5) as p:
  fs={p.submit(job,*x):x[1] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],a['mode'],[(x['speed_tests'],x['feasible_speed_options']) for x in a['stats']],len(a['results']),flush=True)
    with open(here/'one_free_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
