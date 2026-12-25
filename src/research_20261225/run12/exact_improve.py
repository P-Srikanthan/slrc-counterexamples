from one_free import *
from validator_helper import gap_contacts
# compute exact max via certified upper, exact gap bracket, rational contact candidates.
def dist(v,s,t):
 return min(min(x,1-x) for x in [(z+w*t)%1 for w,z in zip(v,s)])
def exact_max(c,lower=None):
 v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(c['delta_num'],c['delta_den']);n=c['n'];lo=F(1,n+1) if lower is None else lower
 def covered(r):
  L,R,iv=integer_intervals(v,s,r);return not gaps(iv,L,-1)
 assert covered(r)
 if covered(lo):
  if not screen(dict(c,delta_num=lo.numerator,delta_den=lo.denominator))['open_target_cover']:
   z=screen(c);t=F(z['falsification_time']);assert dist(v,s,t)==lo
   return dict(c,delta_num=lo.numerator,delta_den=lo.denominator,exact_gamma_witness_t=str(t),exact_cover=True)
  return None
 for j in range(55):
  G=gap_contacts(v,s,lo);cand=[(dist(v,s,F(0)),F(0))]
  for a,b,L,R in G:
   if L and R:
    u,i,k=L;w,h,l=R;t=(u*a+w*b)/(u+w)
   else:t=(a+b)/2
   if 0<=t<=1:cand.append((dist(v,s,t),t))
  g,t=max(cand)
  if g>=lo and covered(g):
   cc=raw(v,s,g,'exact-max-from-rational-gap-contacts');assert cc['exact_cover'];return dict(cc,exact_gamma_witness_t=str(t),exact_gamma_iterations=j)
  if g>lo:lo=g
  mid=(lo+r)/2
  if covered(mid):r=mid
  else:lo=mid
 return None
if __name__=='__main__':
 old={x['n']:F(x['certificate']['delta_num'],x['certificate']['delta_den']) for x in P['global_best_numerical_diagnostics']}
 best={}
 for fn in ['one_free_results.jsonl','frozen_extend_results.jsonl']:
  for l in open(here/fn):
   a=json.loads(l)
   for x in a['results']:
    for k in ['certificate','polished_certificate']:
     if k not in x:continue
     c=x[k];n=c['n'];r=F(c['delta_num'],c['delta_den'])
     if c['exact_cover'] and r<old[n] and (n not in best or r<F(best[n]['delta_num'],best[n]['delta_den'])):best[n]=c
 for n,c in sorted(best.items()):
  d=exact_max(c);print(n,str(old[n]),F(c['delta_num'],c['delta_den']),F(d['delta_num'],d['delta_den']) if d else None,flush=True)
  with open(here/'exact_improvements.jsonl','a') as o:o.write(json.dumps(dict(n=n,previous=str(old[n]),source_certificate=c,certificate=d))+'\n')
