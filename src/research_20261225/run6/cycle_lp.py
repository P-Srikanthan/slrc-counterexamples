"""Exact cyclic interval-chain difference constraints. Floating point is used ONLY to choose chains;
exact integer Bellman-Ford feasibility at a strict rational radius, then exact interval verification.
"""
from pathlib import Path
import sys,json,math,random,collections,time,hashlib
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;HERE=root/'run6'
sys.path[:0]=[str(root/'run3'),str(root/'run/solver_src'),str(root/'run5')]
from driver import parse,cert,slp_polish_worker,exact_peaks_fast
from exact_verifier import check_cover_exact
from strict_screen import screen
targets=list(range(58,63))+list(range(68,79))+list(range(85,95))
best={n:[] for n in targets}
for p in sorted(root.glob('SLRC_SOLVER_CHECKPOINT_*.json')):
 if 'CERTIFICATES' in p.name:continue
 s=json.load(open(p))
 for a in s.get('best_numerical_diagnostics',[]):
  if a['n'] in best and 'certificate' in a:best[a['n']].append((a['approx_gamma'],a['certificate'],p.name))
for n in best:best[n].sort(key=lambda c:c[0])
def chain(v,s,r,rng,style):
 # Select a cover on [a,a+1] starting with one actual interval; append translated first interval.
 # Need no forward gaps in chosen cyclic chain; source interval labels k are exact integers.
 anchor=0 if style==0 else rng.randrange(len(v));k=round(s[anchor]);centre=(k-s[anchor])/v[anchor]
 st=centre-r/v[anchor];en=centre+r/v[anchor];goal=st+1
 iv=[]
 for i,(w,z) in enumerate(zip(v,s)):
  for j in range(math.floor((st-r/w)*w+z),math.ceil((st+1+r/w)*w+z)+1):
   a=(j-z-r)/w;b=(j-z+r)/w
   if a<goal+1e-12 and b>en+1e-14:iv.append((a,b,i,j))
 iv.sort();out=[(anchor,k)];front=en;pos=0;active=[]
 while front<goal-1e-13:
  while pos<len(iv) and iv[pos][0]<=front+1e-13:
   active.append(iv[pos]);pos+=1
  active=[x for x in active if x[1]>front+2e-14]
  if not active:return None
  active.sort(key=lambda x:x[1],reverse=True)
  # Stochastic choice only among advancing intervals, with minimum progress.
  if style==0:pick=active[0]
  else:
   maxadv=active[0][1]-front;choices=[x for x in active[:8] if x[1]-front>=maxadv*(.85 if style==1 else .40)]
   pick=choices[0] if rng.random()<.60 else rng.choice(choices)
  front=pick[1];out.append((pick[2],pick[3]))
  if len(out)>sum(v)+len(v)+10:return None
 out.append((anchor,k+v[anchor]));return out
def edges(v,chain):
 V=math.lcm(*v);E={}
 for (i,k),(j,l) in zip(chain,chain[1:]):
  A=k*(V//v[i])-l*(V//v[j]);B=V//v[i]+V//v[j]
  key=(j,i)
  if key not in E or A<E[key][0]:E[key]=(A,B)
 return V,[(j,i,A,B) for (j,i),(A,B) in E.items()]
def feasible(n,V,E,r):
 p,q=r.numerator,r.denominator
 costs=[(j,i,A*q+B*p) for j,i,A,B in E]
 d=[0]*n;pred=[None]*n;last=None
 for it in range(n):
  last=None
  for j,i,w in costs:
   if d[i]>d[j]+w:d[i]=d[j]+w;pred[i]=j;last=i
  if last is None:return [F(d[i],V*q) for i in range(n)],None,it+1
 # Negative cycle obstacle, exact integer distances.
 k=last
 for _ in range(n):
  if pred[k] is None:return None,[],n
  k=pred[k]
 cyc=[k];u=pred[k]
 while u!=k and u is not None and len(cyc)<=n:cyc.append(u);u=pred[u]
 return None,cyc,n
def make(v,x,r,tag):
 s=[(a*b)%1 for a,b in zip(v,x)];ok,ivs,_=check_cover_exact(v,s,r)
 return dict(n=len(v),disproves_up_to=math.ceil(1/r)-2 if ok else len(v)-1,v=v,s_num=[a.numerator for a in s],s_den=[a.denominator for a in s],delta_num=r.numerator,delta_den=r.denominator,speed_family=tag,max_v=max(v),num_intervals=len(ivs),exact_cover=ok)
def job(n,seed,rank,attempts):
 rng=random.Random(seed);g,c,source=best[n][min(rank,len(best[n])-1)];v,s=parse(c);r0=F(1,n+1);stats=collections.Counter();obstructions=collections.Counter();bestc=None;best_bound=None;logs=[];signatures=set();nearest=None;best_cycle=None
 # Try multiple relaxed source covers and alternate chains. Exact strict radii down to 1e-14 below threshold.
 for k in range(attempts):
  relax=[0,1e-9,1e-7,1e-5,5e-5,2e-4,8e-4][k%7];rr=max(g+relax+2e-10,float(r0)+2e-10)
  cc=chain(v,s,rr,rng,k%3)
  if cc is None:stats['chain_build_fail']+=1;continue
  V,E=edges(v,cc);sig=hashlib.sha256(str(sorted(E)).encode()).hexdigest()
  if sig in signatures:stats['duplicate_chain']+=1;continue
  signatures.add(sig);stats['unique_chains']+=1
  # First try strict exact radius almost threshold. Bellman-Ford integer arithmetic.
  target=r0-F(1,10**12);x,cyc,it=feasible(n,V,E,target);stats['bf_calls']+=1
  if x is not None:
   d=make(v,x,target,'exact-cyclic-difference-chain')
   assert d['exact_cover'],(n,seed)
   logs.append(dict(iteration=k,chain=cc,exact_radius=str(target),certificate=d))
   bestc=d;best_bound=target;stats['strict_pass']+=1;break
  if cyc:
   for i in cyc:obstructions[v[i]]+=1
  # Exact equality feasible? classify cycles and obtain an exact near-threshold configuration.
  x,cyc2,it=feasible(n,V,E,r0);stats['bf_calls']+=1
  if x is not None:
   stats['threshold_feasible']+=1
   if best_bound is None or r0<best_bound:
    d=make(v,x,r0,'exact-cyclic-difference-chain-equality')
    assert d['exact_cover'];bestc=d;best_bound=r0;best_cycle=cc
  else:
   stats['threshold_infeasible']+=1
   # Bisection rational finite-chain optimal bound, on subset of promising chain candidates.
   if k%7<=1 or best_bound is None:
    hi=F(math.ceil(rr*10**10)+1,10**10);lo=r0
    x0,_,_=feasible(n,V,E,hi);stats['bf_calls']+=1
    if x0 is None:continue
    if best_bound is not None and hi>best_bound:hi=best_bound;x0,_,_=feasible(n,V,E,hi);stats['bf_calls']+=1
    if x0 is None:continue
    for _ in range(22):
     mid=(hi+lo)/2;x1,_,_=feasible(n,V,E,mid);stats['bf_calls']+=1
     if x1 is None:lo=mid
     else:hi=mid;x0=x1
    if best_bound is None or hi<best_bound:
     d=make(v,x0,hi,'exact-cyclic-difference-chain-upper')
     assert d['exact_cover'];bestc=d;best_bound=hi;best_cycle=cc
 if bestc is None:
  # Still record the submitted seed as diagnostic, no new candidate claimed.
  bestc=c;best_bound=F(c['delta_num'],c['delta_den'])
 # Strict equality, if closed cover at threshold, is genuine only if strict open proof fails.
 # Explicit exact check and screen stored later.
 return dict(n=n,seed=seed,seed_rank=rank,source_checkpoint=source,initial_approx_gamma=g,approx_gamma=float(best_bound),attempts=attempts,stats=dict(stats),top_obstruction_speeds=obstructions.most_common(20),best_chain=best_cycle,strict_chains=logs,certificate=bestc)
if __name__=='__main__':
 jobs=[(n,260138000+i,rank,35) for i,(n,rank) in enumerate((n,r) for n in [94,62,59,61,58,60,68,69,70,71,72,73,74,75,76,77,78,85,86,87,88,89,90,91,92,93] for r in [0,1])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(job,*j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],a['approx_gamma'],a['stats'],flush=True)
    with open(HERE/'cycle_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
