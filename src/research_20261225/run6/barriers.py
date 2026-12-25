"""Extract exact negative cycle lower bounds for selected finite cyclic cover topology."""
import sys,json,collections
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parent.parent;here=root/'run6'
sys.path.insert(0,str(here))
from cycle_lp import edges,feasible
def explain(a):
 c=a['certificate'];v=c['v'];n=len(v);ch=a.get('best_chain')
 if not ch:return None
 V,E=edges(v,ch);tau=F(1,n+1);r=tau-F(1,10**12)
 x,cyc,_=feasible(n,V,E,r)
 if x is not None:return dict(n=n,seed=a['seed'],strict_chain_feasible=True)
 if not cyc:return None
 lookup={(j,i):(A,B) for j,i,A,B in E};cycle=[];Sa=Sb=0
 for i,j in zip(cyc,cyc[1:]+cyc[:1]):
  A,B=lookup[j,i];Sa+=A;Sb+=B
  cycle.append(dict(from_index=j,to_index=i,from_speed=v[j],to_speed=v[i],constant=str(F(A,V)),radius_coefficient=str(F(B,V))))
 bound=F(-Sa,Sb);assert bound>r
 return dict(n=n,seed=a['seed'],strict_chain_feasible=False,cycle_edges=cycle,negative_cycle_bound=str(bound),threshold=str(tau),bound_minus_threshold=str(bound-tau),chosen_chain_upper=str(F(c['delta_num'],c['delta_den'])),interpretation='Lower bound applies solely to this cyclic interval chain, not all shifts or the dimension.')
if __name__=='__main__':
 out=[]
 for method in ['cycle','repair','polytope']:
  p=here/(method+'_results.jsonl')
  if not p.exists():continue
  for a in map(json.loads,p.read_text().splitlines()):
   try:
    x=explain(a)
    if x:out.append(dict(method=method,**x))
   except Exception as e:print('ERROR',method,a['n'],a['seed'],repr(e),flush=True)
 json.dump(out,open(here/'barriers.json','w'),indent=2)
 print('count',len(out),'exact threshold obstructions',collections.Counter(x['n'] for x in out if x.get('bound_minus_threshold')=='0'),flush=True)
