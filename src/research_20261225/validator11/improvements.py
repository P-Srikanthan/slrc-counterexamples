from checker import *
from pathlib import Path
import json
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent
s=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1113IST_11.json'))
p=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1019IST_10.json'))
def endpoints(v,sh,r):
 iv=[]
 for i,(w,z) in enumerate(zip(v,sh)):
  for k in range(ceil(z-r),floor(z+w+r)+1):
   a=max(F(0),(k-z-r)/w);b=min(F(1),(k-z+r)/w)
   iv.append((a,b,w,i,k))
 iv.sort(key=lambda x:(x[0],-x[1]))
 front=F(0);left=None;gaps=[]
 for a,b,w,i,k in iv:
  if a>front:gaps.append((front,a,left,(w,i,k)))
  if b>front:front=b;left=(w,i,k)
 if front<1:gaps.append((front,F(1),left,None))
 return gaps
def exact_max(v,sh,upper,lower):
 # Narrow radius bracket by exact integer sweep, then test opposing interval endpoint
 # contacts in uncovered gaps. No shift or speed optimization.
 if sweep(v,sh,lower):
  op,t=strictly_open_cover(v,sh,lower)
  if not op and distance(v,sh,t)==lower:return lower,t,0
  return None
 for step in range(65):
  candidates=[(distance(v,sh,F(0)),F(0))]
  for a,b,L,R in endpoints(v,sh,lower):
   if L and R:
    u,i,k=L;w,j,l=R;t=(u*a+w*b)/(u+w)
   else:t=(a+b)/2
   if 0<=t<=1:candidates.append((distance(v,sh,t),t))
  g,t=max(candidates)
  if g>=lower and sweep(v,sh,g) and union(v,sh,g)['covered']:
   return g,t,step
  if g>lower:lower=g
  mid=(lower+upper)/2
  if sweep(v,sh,mid):upper=mid
  else:lower=mid
 return None
results=[]
for n in [72,73,89,90]:
 a=next(x['certificate'] for x in s['global_best_numerical_diagnostics'] if x['n']==n)
 old=next(x['certificate'] for x in p['global_best_numerical_diagnostics'] if x['n']==n)
 _,v,sh,r=parse(a);_,ov,osh,orr=parse(old);tau=F(1,n+1)
 assert r<orr and union(v,sh,r)['covered'] and sweep(v,sh,r)
 # Old claimed upper bounds are verified too.
 assert union(ov,osh,orr)['covered'] and sweep(ov,osh,orr)
 ans=exact_max(v,sh,r,tau)
 z=dict(n=n,id=id_of(n,v,sh,r),prior_upper=str(orr),reported_upper=str(r),threshold=str(tau),reported_margin=str(tau-r),strict_improvement_in_upper_bound=True,reported_cover=True,previous_cover=True)
 if ans:
  g,t,it=ans;assert distance(v,sh,t)==g and g<=r and union(v,sh,g)['covered'] and sweep(v,sh,g)
  z.update(exact_gamma=str(g),attaining_time=str(t),exact_margin=str(tau-g),iterations=it,classification='REJECT-exact-equality' if g==tau else 'REJECT-positive-gap' if g>tau else 'PASS-exact')
 else:z.update(exact_gamma=None,classification='REJECT' if not sweep(v,sh,tau) else 'PENDING')
 print(z,flush=True);results.append(z)
(root/'validator11/improvements.json').write_text(json.dumps(results,separators=(',',':')))
