"""Independent verifier for fixed-neighborhood finite-point exclusions and rational dual bounds.
Uses ordered circular point centers and maximal contiguous windows, not solver phase-event masks.
No new search: evaluates only submitted neighborhoods and submitted dual weights.
"""
from pathlib import Path
import json,math,collections,random,itertools
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
from checker import parse,union,sweep,distance,id_of
root=Path(__file__).resolve().parent.parent;here=root/'validator7'
S=root/'SLRC_SOLVER_CHECKPOINT_20261225T0719IST_07.json';s=json.load(open(S))
def circular_groups(w,T,D):
 groups=collections.defaultdict(int)
 for i,t in enumerate(T):groups[(-w*int(t*D))%D]|=1<<i
 return sorted(groups.items())
def masks(w,T,r,D=None,strict=False):
 D=D or math.lcm(r.denominator,*(t.denominator for t in T));R=int(r*D);groups=circular_groups(w,T,D);N=len(groups)
 X=groups+[(a+D,b) for a,b in groups];ans={};j=0;active=0
 for i,(x,bits) in enumerate(groups):
  # Radius < 1/2, every window has length < D. Any covered finite set is contained
  # in the maximal window starting at its first center; all maximal windows realizable.
  while j<i+N and (X[j][0]-x<2*R if strict else X[j][0]-x<=2*R):
   active|=X[j][1];j+=1
  # For closed arc, phase x+R. Strict arc midpoint spans the hit set and is interior.
  phase=(F(x+X[j-1][0],2*D) if strict else F(x+R,D))%1
  ans.setdefault(active,phase)
  active^=bits
 return sorted(ans.items(),key=lambda x:-x[0].bit_count())
def possible(arr,N):
 full=(1<<N)-1;K=len(arr);maxs=[a[0][0].bit_count() for a in arr]
 if sum(maxs)<N:return None
 # Work in original order so any constructive witness is attached to the proper speed.
 B=arr[-1];support=[0]*N
 for j,(m,ph) in enumerate(B):
  while m:
   b=m&-m;support[b.bit_length()-1]|=1<<j;m^=b
 def last(need):
  z=(1<<len(B))-1
  while need and z:
   b=need&-need;z&=support[b.bit_length()-1];need^=b
  return None if not z else B[(z&-z).bit_length()-1][1]
 if K==2:
  for a,x in arr[0]:
   if a.bit_count()+maxs[1]<N:break
   y=last(full^a)
   if y is not None:return [x,y]
 else:
  for a,x in arr[0]:
   need=full^a
   if need.bit_count()>maxs[1]+maxs[2]:break
   for b,y in arr[1]:
    if need.bit_count()>b.bit_count()+maxs[2]:break
    rem=need&~b
    if rem.bit_count()>maxs[2]:continue
    z=last(rem)
    if z is not None:return [x,y,z]
 return None
def neighborhood(item):
 K,a=item;n=a['n'];r=F(a['target_radius']);v=a['fixed_v'];sh=list(map(F,a['fixed_s']));T=list(map(F,a['initial_points']));W=a['tested_pairs' if K==2 else 'tested_triples']
 assert len(v)==len(sh)==n-K and len(set(v))==len(v) and all(type(w)==int and w>0 for w in v)
 assert 0<r<F(1,n+1) and T and len(set(T))==len(T) and all(0<=t<=1 for t in T)
 assert all(distance(v,sh,t)>r for t in T)
 assert all(len(w)==len(set(w))==K and all(type(x)==int and x>0 and x not in v for x in w) for w in W)
 assert len({tuple(w) for w in W})==len(W)
 # Independently reconstruct fixed cover gaps; all witness points must lie in missed intervals.
 fixed=union(v,sh,r);assert not fixed['covered'] and fixed['gap_count']==a['initial_gap_count']
 D=math.lcm(r.denominator,*(t.denominator for t in T));cache={w:masks(w,T,r,D) for w in sorted({w for combo in W for w in combo})}
 bad=[];infeasible=0
 for combo in W:
  q=possible([cache[w] for w in combo],len(T))
  if q is None:infeasible+=1;continue
  assert all(distance(combo,q,t)<=r for t in T)
  bad.append(dict(speeds=combo,phases=list(map(str,q)),reason='finite-point constraints feasible; solver claim contradicted'))
 return dict(n=n,seed=a['seed'],arity=K,radius=str(r),fixed_count=len(v),points=len(T),fixed_gap_count=fixed['gap_count'],tested=len(W),infeasible=infeasible,contradictions=bad,verified=infeasible==len(W),distinct_speeds_valid=True,all_witness_points_strictly_uncovered_by_fixed=True)
def exact_attainment(v,sh,r):
 # Sweep *unclipped* covering intervals using an integer common time denominator.
 # For open intervals, at an event time remove intervals ending there, before adding starting ones.
 # Closed coverage separately implies any point with no open interval has exact equality.
 D=math.lcm(r.denominator,*(a.denominator for a in sh));V=math.lcm(*v);L=D*V;R=int(r*D);ev=collections.defaultdict(lambda:[0,0]);active=0
 for w,z in zip(v,sh):
  f=V//w;p=int(z*D)
  for k in range(-1,w+2):
   a=(D*k-p-R)*f;b=(D*k-p+R)*f
   if b<0 or a>L:continue
   if a<0 and b>=0:active+=1
   if 0<=a<=L:ev[a][0]+=1
   if 0<=b<=L:ev[b][1]+=1
 ev[0];ev[L];T=[];prev=0
 for t,(starts,ends) in sorted(ev.items()):
  if t>prev:assert active>0 # closed coverage forbids a positive open gap
  active-=ends;assert active>=0
  if active==0:T.append(F(t,L)%1)
  active+=starts;prev=t
 T=sorted(set(T))
 assert all(distance(v,sh,t)==r for t in T)
 return T
def weighted_window(w,T,weights,r,D):
 # Sort time-induced phase centers; use sliding open arcs. Any covered subset has center span < 2r.
 # Nonnegative weights permit extension to maximal windows. Includes duplicate centers exactly.
 groups=collections.defaultdict(int)
 for t,z in zip(T,weights):groups[(-w*int(t*D))%D]+=z
 A=sorted(groups.items());N=len(A);X=A+[(a+D,b) for a,b in A];R=int(r*D)
 j=0;total=0;maxw=0;arg=None
 for i,(x,z) in enumerate(A):
  while j<i+N and X[j][0]-x<2*R:
   total+=X[j][1];j+=1
  if total>maxw or arg is None:maxw=total;arg=F(x+X[j-1][0],2*D)%1
  total-=z
 return maxw,arg
def dual(a):
 c=a['certificate'];n,v,sh,r=parse(c);assert n==a['n'] and r==F(1,n+1)
 z=union(v,sh,r);assert z['covered'] and sweep(v,sh,r)
 T=exact_attainment(v,sh,r);given=list(map(F,a['attaining_times']));assert T==given and len(T)==a['number_attainment_times']
 q=a['dual_weights_num'];d=a['dual_weights_den'];assert len(T)==len(q) and type(d)==int and d>0 and all(type(w)==int and w>=0 for w in q)
 cap=a['cap'];assert type(cap)==int and cap>0;D=math.lcm(r.denominator,*(t.denominator for t in T));M=0;arg=None;violations=[]
 for w in range(1,cap+1):
  value,phase=weighted_window(w,T,q,r,D)
  if value>M:M=value;arg=(w,str(phase))
  if value>d:violations.append(dict(speed=w,phase=str(phase),weight=value,denominator=d))
 assert arg is not None
 # Directly evaluate the maximizing speed/phase, separately from the window algorithm.
 w,ph=arg;ph=F(ph);direct=sum(qi for t,qi in zip(T,q) if distance([w],[ph],t)<r)
 assert direct==M
 bound=F(sum(q),d);assert bound==F(a['weighted_rational_bound']) and math.ceil(bound)==a['minimum_changed_runners']
 return dict(n=n,certificate_id=id_of(n,v,sh,r),attaining_times=[str(t) for t in T],attainment_count=len(T),cap=cap,denominator=d,dual_weights_num=q,sum_weight=str(bound),minimum_changed_runners=math.ceil(bound),speeds_exhaustively_checked=cap,max_weight_numerator=M,maximizing_speed=w,maximizing_phase=str(ph),maximum_directly_rechecked=direct,violations=violations,status='PASS-exact-bound' if not violations else 'REJECT-bound',scope='Only modifications of this fixed equality seed, with every changed speed <= cap, arbitrary changed phases; no global lower bound.')
def fixtures():
 rng=random.Random(7781);N=100
 for i in range(N):
  T=sorted(set(F(rng.randrange(31),31) for j in range(1+rng.randrange(7))));r=F(rng.randrange(1,5),17);W=[rng.randrange(1,17) for j in range(3)];D=math.lcm(r.denominator,*(t.denominator for t in T));q=[rng.randrange(1,11) for t in T]
  def ev(w):return sorted({(-w*t+eps*r)%1 for eps in [-1,1] for t in T})
  for k in [2,3]:
   z=possible([masks(w,T,r,D) for w in W[:k]],len(T))
   brute=next((x for x in itertools.product(*(ev(w) for w in W[:k])) if all(distance(W[:k],x,t)<=r for t in T)),None)
   assert (z is None)==(brute is None)
   if z is not None:assert all(distance(W[:k],z,t)<=r for t in T)
  w=W[0];E=ev(w);ph=[(x+(y if y>x else y+1))/2%1 for x,y in zip(E,E[1:]+E[:1])]
  maxw=max(sum(a for t,a in zip(T,q) if distance([w],[b],t)<r) for b in ph)
  got,_=weighted_window(w,T,q,r,D);assert maxw==got
 return dict(fixtures=N,pair_triple_and_open_weighted_window_brute_force='PASS')
if __name__=='__main__':
 f=fixtures();print(f,flush=True)
 D=[];N=[]
 with ProcessPoolExecutor(max_workers=2) as ex:
  for x in ex.map(dual,s['exact_attainment_dual_bounds']):
   D.append(x);print('DUAL',x['n'],x['status'],x['attainment_count'],x['max_weight_numerator'],x['denominator'],x['minimum_changed_runners'],flush=True)
  jobs=[(2,a) for a in s['exact_pair_cegar_jobs']]+[(3,a) for a in s['exact_triple_cegar_jobs']]
  for i,x in enumerate(ex.map(neighborhood,jobs),1):
   N.append(x)
   if i%10==0:print('NEIGHBORHOOD',i,'/',len(jobs),'infeasible',sum(a['infeasible'] for a in N),flush=True)
 result=dict(fixtures=f,dual_checks=D,neighborhood_checks=N,summary=dict(dual_pass=sum(x['status']=='PASS-exact-bound' for x in D),speed_cap_checks=sum(x['speeds_exhaustively_checked'] for x in D),neighborhood_jobs=len(N),exact_pair_checked=sum(x['tested'] for x in N if x['arity']==2),exact_triple_checked=sum(x['tested'] for x in N if x['arity']==3),infeasible=sum(x['infeasible'] for x in N),contradictions=sum(len(x['contradictions']) for x in N)))
 print(result['summary'],flush=True);(here/'bounds_audit.json').write_text(json.dumps(result,separators=(',',':')))
