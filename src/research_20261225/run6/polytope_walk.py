"""Diversity within exact threshold-feasible difference-constraint polytopes.
Generate feasible rational potentials from randomized upper bounds and regenerate interval chains.
Every strict bound, if any, checked with repository exact verifier.
"""
from pathlib import Path
import sys,json,math,random,collections,hashlib
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
root=Path(__file__).resolve().parent.parent;HERE=root/'run6'
sys.path[:0]=[str(root/'run6'),str(root/'run3'),str(root/'run/solver_src')]
from cycle_lp import best,edges,feasible,make,chain
rows=[json.loads(x) for x in open(HERE/'cycle_results.jsonl')]
def project(n,V,E,r,v,prev,rng,amp):
 p,q=r.numerator,r.denominator;scale=V*q
 costs=[(j,i,A*q+B*p) for j,i,A,B in E]
 # d integer scaled potentials; initialize varying upper potentials then shortest-path closure.
 d=[round(xx*scale)+rng.randint(-max(1,scale//(w*amp)),max(1,scale//(w*amp))) for w,xx in zip(v,prev)]
 for k in range(n):
  changed=False
  for j,i,w in costs:
   if d[i]>d[j]+w:d[i]=d[j]+w;changed=True
  if not changed:return [F(a-d[0],scale) for a in d]
 return None
def job(n,seed,rank,attempts):
 rng=random.Random(seed);tau=F(1,n+1);target=tau-F(1,10**13)
 starts=sorted([x for x in rows if x['n']==n and x['best_chain']],key=lambda z:F(z['certificate']['delta_num'],z['certificate']['delta_den']))
 if not starts:return None
 start=starts[min(rank,len(starts)-1)];c=start['certificate'];r=F(c['delta_num'],c['delta_den']);v=c['v'];ch=[tuple(x) for x in start['best_chain']]
 V,E=edges(v,ch);x,_,_=feasible(n,V,E,r);assert x is not None
 bestc=c;best_r=r;bestch=ch;stats=collections.Counter();seen=set();hist=[];max_den=0
 for k in range(attempts):
  V,E=edges(v,ch);x2=project(n,V,E,r,v,x,rng,[20,80,250,1000][k%4]);stats['projection_calls']+=1
  if x2 is None:stats['projection_fail']+=1;continue
  x=x2;max_den=max(max_den,max(a.denominator for a in x))
  s=[float(a*b) for a,b in zip(x,v)]
  rr=float(r)+[2e-13,1e-8,1e-6,2e-5][k%4]
  ch2=chain(v,s,rr,rng,k%3)
  if ch2 is None:stats['chain_fail']+=1;continue
  V2,E2=edges(v,ch2);sig=hashlib.sha256(str(sorted(E2)).encode()).hexdigest()
  if sig in seen:stats['duplicate_chain']+=1;continue
  seen.add(sig);stats['unique_chains']+=1
  y,cyc,_=feasible(n,V2,E2,target);stats['bf_calls']+=1
  if y is not None:
   d=make(v,y,target,'exact-polytope-chain-walk');assert d['exact_cover'];bestc=d;bestch=ch2;best_r=target;stats['strict_pass']+=1;break
  y,cyc,_=feasible(n,V2,E2,tau);stats['bf_calls']+=1
  if y is not None:
   stats['threshold_feasible']+=1;r=tau;x=y;ch=ch2
   if best_r>tau:
    bestc=make(v,y,tau,'exact-polytope-chain-walk-equality');assert bestc['exact_cover'];best_r=tau;bestch=ch2
    hist.append(dict(step=k,radius=str(tau)))
   continue
  y,_,_=feasible(n,V2,E2,r);stats['bf_calls']+=1
  if y is not None:
   stats['same_radius_feasible']+=1;ch=ch2;x=y
 # Save a new exact rational phase vector from last feasible chain if same radius and no strict.
 if best_r==r and not stats['strict_pass']:
  d=make(v,x,r,'exact-polytope-chain-walk-rational');assert d['exact_cover'];bestc=d;bestch=ch
 return dict(n=n,seed=seed,rank=rank,attempts=attempts,source_cycle_seed=start['seed'],initial_radius=str(F(c['delta_num'],c['delta_den'])),approx_gamma=float(best_r),stats=dict(stats),max_potential_denominator=str(max_den),improvements=hist,best_chain=bestch,certificate=bestc)
if __name__=='__main__':
 jobs=[(n,260141000+i,r,160) for i,(n,r) in enumerate((n,r) for n in [94,62,59,61,69,71,85,86,87,88,58,60,68,70,72,73,74,75,76,77,78,89,90,91,92,93] for r in [0,1])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(job,*j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result()
    if a is None:print('SKIP',fs[f],flush=True);continue
    print(a['n'],a['seed'],a['approx_gamma'],a['stats'],flush=True)
    with open(HERE/'polytope_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
