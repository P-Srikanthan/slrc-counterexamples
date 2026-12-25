"""Exact integer difference-constraint polishing of new promising numerical candidates."""
from pathlib import Path
import sys,json,random,math,hashlib
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
root=Path(__file__).resolve().parent.parent;here=root/'run11'
sys.path[:0]=[str(root/'run6'),str(root/'run3'),str(root/'run/solver_src')]
from cycle_lp import chain,edges,feasible,make
from driver import parse
from threshold_screen import screen
def job(c,g,source_seed,seed):
 n=c['n'];v,s=parse(c);tau=F(1,n+1);rng=random.Random(seed);seen=set();logs=[];best=None
 for k in range(36):
  ch=chain(v,s,max(g,float(tau))+[2e-9,1e-8,1e-6,3e-5,1e-4,3e-4][k%6],rng,k%3)
  if ch is None:continue
  V,E=edges(v,ch);sig=hashlib.sha256(str(sorted(E)).encode()).hexdigest()
  if sig in seen:continue
  seen.add(sig);r=tau-F(1,10**12);x,cyc,_=feasible(n,V,E,r)
  if x is not None:
   d=make(v,x,r,'new-continuous-seed-exact-cyclic-polish');assert d['exact_cover'];best=d;logs.append(dict(chain=ch,radius=str(r),status='strict'));break
  x,_,_=feasible(n,V,E,tau)
  if x is not None and best is None:
   d=make(v,x,tau,'new-continuous-seed-exact-cyclic-equality');assert d['exact_cover'];best=d;logs.append(dict(chain=ch,radius=str(tau),status='equality'))
  else:logs.append(dict(status='infeasible-or-already-equality',cycle=cyc))
 return dict(n=n,seed=seed,source_seed=source_seed,source_certificate=c,attempted=36,unique_chains=len(seen),logs=logs,certificate=best,threshold_screen=screen(best) if best else None)
if __name__=='__main__':
 C=[]
 for filename in ['gap_results.jsonl','beam_results.jsonl','extend_results.jsonl']:
  if not (here/filename).exists():continue
  for l in open(here/filename):
   a=json.loads(l)
   for x in a.get('iterations',[a]):
    c=x.get('certificate');g=x.get('approx_gamma')
    if c and g is not None and g<1/(c['n']+1)+3e-7:C.append((c,g,a['seed']))
 print('new near-threshold seeds',len(C),flush=True)
 with ProcessPoolExecutor(max_workers=3) as ex:
  fs={ex.submit(job,*a,260165000+i):a[2] for i,a in enumerate(C)}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['source_seed'],a['unique_chains'],a['threshold_screen'],flush=True)
    with open(here/'exact_polish_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
