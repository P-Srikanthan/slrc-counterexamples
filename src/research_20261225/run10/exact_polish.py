"""Exact difference-constraint polishing of NEW numerical near-threshold seeds."""
from pathlib import Path
import sys,json,random,math,hashlib
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent;here=root/'run10'
sys.path[:0]=[str(root/'run6'),str(root/'run3'),str(root/'run/solver_src')]
from cycle_lp import chain,edges,feasible,make
from driver import parse
from threshold_screen import screen
C=[]
for filename in ['results.jsonl','tangent_results.jsonl','cycle_bounds_results.jsonl','cells_results.jsonl']:
 for l in open(here/filename):
  a=json.loads(l)
  for x in a.get('moves',a.get('iterations',[a])):
   c=x.get('certificate');g=x.get('approx_gamma')
   if c and g is not None and g < 1/(c['n']+1)+3e-7:C.append((c,g,a['seed']))
print('new near-threshold seed count',len(C),flush=True)
for q,(c,g,source_seed) in enumerate(C):
 n=c['n'];v,s=parse(c);tau=F(1,n+1);rng=random.Random(260155000+q);seen=set();logs=[];best=None
 for k in range(72):
  ch=chain(v,s,max(g,float(tau))+[2e-10,1e-8,1e-6,3e-5,1e-4,3e-4][k%6],rng,k%3)
  if ch is None:continue
  V,E=edges(v,ch);sig=hashlib.sha256(str(sorted(E)).encode()).hexdigest()
  if sig in seen:continue
  seen.add(sig);r=tau-F(1,10**12);x,cyc,_=feasible(n,V,E,r)
  if x is not None:
   d=make(v,x,r,'new-seed-exact-cyclic-polish');assert d['exact_cover'];best=d;logs.append(dict(chain=ch,radius=str(r),status='strict'));break
  x,_,_=feasible(n,V,E,tau)
  if x is not None and best is None:
   d=make(v,x,tau,'new-seed-exact-cyclic-polish-equality');assert d['exact_cover'];best=d;logs.append(dict(chain=ch,radius=str(tau),status='equality'))
  else:logs.append(dict(status='infeasible-or-already-equality',cycle=cyc))
 a=dict(n=n,seed=260155000+q,source_seed=source_seed,source_certificate=c,attempted=72,unique_chains=len(seen),logs=logs,certificate=best,threshold_screen=screen(best) if best else None)
 print(n,source_seed,len(seen),a['threshold_screen'],flush=True)
 with open(here/'exact_polish_results.jsonl','a') as f:f.write(json.dumps(a)+'\n')
