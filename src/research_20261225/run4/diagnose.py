from check_external import *
from pathlib import Path
rows=[]
for name in ['continuous','seed','milp','mv2_seed']:
 p=HERE/(name+'_results.jsonl')
 if p.exists():
  rows += [dict(json.loads(x),method=name) for x in p.read_text().splitlines()]
best={}
for a in rows:
 if a['n'] not in best or a['approx_gamma']<best[a['n']]['approx_gamma']:best[a['n']]=a
out=[]
for n,a in sorted(best.items()):
 c=a['certificate'];v=c['v'];s=[F(x,y) for x,y in zip(c['s_num'],c['s_den'])];target=F(1,n+1)
 ok,_,t=check_cover_exact(v,s,target,strict=True)
 if not ok:
  assert t is not None
  q=min(min(x,1-x) for x in [(si+vi*t)%1 for vi,si in zip(v,s)])
  assert q>=target
  d=dict(n=n,method=a['method'],seed=a['seed'],beam_index=a.get('beam_index'),threshold=str(target),attaining_or_falsifying_time=str(t),distance_at_time=str(q),status='NOT-COUNTEREXAMPLE for this rational vector',certificate=c)
 else:
  d=dict(n=n,method=a['method'],seed=a['seed'],status='strict target open cover passed; exact tightening needed',certificate=c)
 print(n,d['status'],d.get('distance_at_time'),flush=True);out.append(d)
json.dump(out,open(HERE/'diagnostics.json','w'),indent=2)
