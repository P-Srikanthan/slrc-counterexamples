"""Independent exact verification of phase-local cycle exclusion, no solver imports."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,Counter
from hashlib import sha256
import json,sys
from checker import *
root=Path(__file__).resolve().parent.parent;here=root/'validator10'
S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1019IST_10.json'))
P=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0742IST_07.json'))
prior={z['id']:z for z in P['audit_records']}
def attain(v,s,tau):
 # Equality in a continuous closed cover cannot occur away from simultaneous
 # ending and starting endpoints: otherwise an adjacent open interval is uncovered.
 # Reconstruct candidates by set intersection on the circle, not an event sweep.
 plus=defaultdict(list);minus=defaultdict(list)
 for i,(w,z) in enumerate(zip(v,s)):
  for k in range(w):
   plus[((k+tau-z)/w)%1].append(i)
   minus[((k-tau-z)/w)%1].append(i)
 both=set(plus)&set(minus);out={}
 for t in sorted(both):
  z=[(p+w*t)%1 for w,p in zip(v,s)];d=[min(x,1-x) for x in z]
  if min(d)!=tau:continue
  A=tuple(i for i,x in enumerate(z) if x==tau);B=tuple(i for i,x in enumerate(z) if x==1-tau)
  assert list(A)==plus[t] and list(B)==minus[t]
  margin=min((x-tau for x in d if x>tau),default=F(1,2)-tau)
  out[t]=(A,B,margin,d)
 assert out
 return out
def epsilon_for(v,tau,i,j,d):
 w=min(v[i],v[j]);h=[]
 for k,vk in enumerate(v):
  # For every time displaced by at most epsilon/w, runner k moves by
  # at most epsilon*(1+vk/w), including its signed phase perturbation.
  # Keep nonactive runners strictly outside tau, active pair in linear branches.
  allowance=min(tau,F(1,2)-tau) if k in (i,j) else d[k]-tau
  assert allowance>0
  h.append(allowance*F(w,2*(w+vk)))
 return min(h)
def acyclic(n,pairs):
 adj=[[] for i in range(n)];ind=[0]*n
 for i,j in pairs:adj[i].append(j);ind[j]+=1
 q=[i for i in range(n) if not ind[i]]
 for i in q:
  for j in adj[i]:
   ind[j]-=1
   if not ind[j]:q.append(j)
 return len(q)==n
def verify_cycle(v,s,tau,T,edges,eps):
 assert len(edges)>=2 and eps>0
 # If every phase displacement lies in [-eps,+eps], let h_i=ds_i/v_i.
 # For forced edge i->j, failure of h_i<h_j gives midpoint t-(h_i+h_j)/2
 # at which both active distances >=tau and every other runner >tau.
 # Verify the sufficient exact inequalities individually for all runners.
 for k,(i,j,t) in enumerate(edges):
  assert j==edges[(k+1)%len(edges)][0]
  A,B,margin,d=T[t];assert A==(i,) and B==(j,)
  w=min(v[i],v[j])
  for l,vl in enumerate(v):
   change=eps*(1+F(vl,w))
   if l in (i,j):assert change<min(tau,F(1,2)-tau)
   else:assert change<d[l]-tau
 return True
# fixtures: classical two runner equality and translated/scaled variants, verify full attained sets
fixtures=[]
for v,s in [([1,2],[F(0),F(0)]),([2,4],[F(0),F(0)]),([1,2],[F(1,7),F(2,7)])]:
 t=F(1,3);assert union(v,s,t)['covered'] and sweep(v,s,t)
 a=attain(v,s,t);assert len(a)==2*(v[0])
 E={(x[0],y[0]):(z,epsilon_for(v,t,x[0],y[0],d)) for z,(x,y,m,d) in a.items()}
 assert set(E)=={(0,1),(1,0)}
 bound=min(q for z,q in E.values());verify_cycle(v,s,t,a,[(0,1,E[0,1][0]),(1,0,E[1,0][0])],bound)
 fixtures.append(dict(v=v,shifts=list(map(str,s)),attaining_times=list(map(str,a)),bound=str(bound),status='PASS'))
tangent=[];cache={}
for a in S['tangent_local_order_jobs']:
 n,v,s,r=parse(a['source_certificate']);tau=F(1,n+1);assert r==tau and union(v,s,r)['covered'] and sweep(v,s,r)
 ident=id_of(n,v,s,r);T=attain(v,s,tau);cache[ident]=T
 assert sorted(map(F,a['attaining_times']))==list(T)
 assert len(a['active_pairs'])==len(T)
 for x in a['active_pairs']:
  A,B,margin,d=T[F(x['t'])];assert tuple(x['left'])==A and tuple(x['right'])==B and F(x['nonactive_margin'])==margin
 C={(x,y) for x,y,m,d in T.values()};forced={(x[0],y[0]) for x,y in C if len(x)==len(y)==1}
 assert len(C)==a['unique_disjunctions'] and len(forced)==a['forced_edges']
 assert a['status']=='FORCED_CYCLE'
 cyc=a['order_or_cycle'];points={(x[0],y[0]):z for z,(x,y,m,d) in T.items() if len(x)==len(y)==1}
 E=[(i,j,points[i,j]) for i,j in zip(cyc,cyc[1:]+cyc[:1])]
 eps=F(a['local_radius'])
 expected=min([tau,F(1,2)-tau]+[m for x,y,m,d in T.values()])/(4*(1+max(v)));assert eps==expected
 verify_cycle(v,s,tau,T,E,eps)
 tangent.append(dict(n=n,seed=a['seed'],source_id=ident,source_previously_audited=ident in prior,attainment_count=len(T),unique_disjunctions=len(C),forced_edges=len(forced),cycle=[dict(left=i,right=j,t=str(t)) for i,j,t in E],local_radius=str(eps),status='PASS-exact-local-bound'))
 print('TANGENT',n,len(T),len(forced),len(cyc),flush=True)
strong=[]
for a in S['maximum_bottleneck_cycle_jobs']:
 n,v,s,r=parse(a['source_certificate']);tau=F(1,n+1);ident=id_of(n,v,s,r)
 T=cache[ident];pairs={}
 for t,(A,B,m,d) in T.items():
  if len(A)==len(B)==1:
   i,j=A[0],B[0];q=epsilon_for(v,tau,i,j,d)
   pairs[i,j]=max(q,pairs.get((i,j),F(0)))
 assert len(pairs)==a['distinct_forced_pairs']
 E=[]
 for e in a['cycle']:
  i,j,t=e['left'],e['right'],F(e['time']);q=epsilon_for(v,tau,i,j,T[t][3]);assert q==F(e['edge_safe_radius'])==pairs[i,j];E.append((i,j,t))
 eps=F(a['strong_local_radius']);assert eps==min(pairs[i,j] for i,j,t in E)
 verify_cycle(v,s,tau,T,E,eps)
 assert not acyclic(n,[k for k,q in pairs.items() if q>=eps])
 assert acyclic(n,[k for k,q in pairs.items() if q>eps])
 assert F(a['improvement_factor'])==eps/F(a['prior_local_radius'])
 prior_row=next(x for x in tangent if x['source_id']==ident);assert F(prior_row['local_radius'])==F(a['prior_local_radius'])
 strong.append(dict(n=n,seed=a['seed'],source_id=ident,cycle=a['cycle'],local_radius=str(eps),initial_radius=a['prior_local_radius'],factor=a['improvement_factor'],forced_pairs=len(pairs),max_bottleneck_check=True,status='PASS-exact-local-bound'))
 print('STRONG',n,eps,a['improvement_factor'],flush=True)
out=dict(fixtures=fixtures,tangent=tangent,strong=strong,summary=dict(tangent_count=len(tangent),attainment_count=sum(x['attainment_count'] for x in tangent),forced_edges=sum(x['forced_edges'] for x in tangent),strong_count=len(strong),scope='Only the listed fixed positive integer velocity and shift seed, every normalized shift displacement bounded by epsilon in absolute circular turns. No global impossibility or speed-change exclusion.',all_cycle_lengths=dict(Counter(len(x['cycle']) for x in tangent))))
(here/'cycle_audit.json').write_text(json.dumps(out,separators=(',',':')))
print(out['summary'],flush=True)
