import sys,json,math,hashlib
from fractions import Fraction as F
from pathlib import Path
root=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(root/'run/solver_src'),str(root/'run2')]
from exact_verifier import exact_gamma,check_cover_exact
from verify_positive import check
HERE=root/'run3'
def tighten(c):
 v=c['v'];s=[F(a,b) for a,b in zip(c['s_num'],c['s_den'])]
 g,t=exact_gamma(v,s);ok,ivs,_=check_cover_exact(v,s,g);assert ok and min(min(z,1-z) for z in [(a+b*t)%1 for a,b in zip(s,v)])==g
 d=dict(c,delta_num=g.numerator,delta_den=g.denominator,exact_gamma_witness_t=str(t),disproves_up_to=math.ceil(1/g)-2,num_intervals=len(ivs))
 return d
if __name__=='__main__':
 allr=[x['certificate'] for x in map(json.loads,open(HERE/'anneal_results.jsonl')) if x['strict_dimension']>=x['n']]
 for method in ('structural','micro','insert'):
  file=HERE/(method+'_results.jsonl')
  if file.exists():
   allr += [x['certificate'] for x in map(json.loads,open(file)) if F(x['certificate']['delta_num'],x['certificate']['delta_den'])<F(1,x['n']+1) and x['certificate']['exact_cover']]
 best={}
 for c in allr:
  n=c['n']
  if n not in best or F(c['delta_num'],c['delta_den'])<F(best[n]['delta_num'],best[n]['delta_den']):best[n]=c
 own=[tighten(c) for c in best.values()]
 ext=json.load(open(HERE/'external_verified.json'))+json.load(open(HERE/'external_mv2_verified.json'))
 results=[]
 for origin,cs in [('own_search',own),('external',ext)]:
  for c in cs:
   z=check(c);results.append(dict(origin=origin,certificate=c,verification=z));print(origin,c['n'],z['radius'],z['strict_margin'],z['greedy_count'],c.get('exact_gamma_witness_t'),flush=True)
   for m in range(c['n']+1,min(94,c['disproves_up_to'])+1):
    extra=list(range(max(c['v'])+1,max(c['v'])+1+m-c['n']));d=dict(c,n=m,v=c['v']+extra,s_num=c['s_num']+[0]*len(extra),s_den=c['s_den']+[1]*len(extra),exact_gamma_witness_t=None)
    z=check(d);results.append(dict(origin=origin+'_chain',source_n=c['n'],added_speeds=extra,added_shifts=['0']*len(extra),certificate=d,verification=z));print('chain',origin,m,z['radius'],z['strict_margin'],flush=True)
 json.dump(results,open(HERE/'proofs.json','w'),indent=2)
