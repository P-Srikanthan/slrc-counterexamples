from pathlib import Path
import json,math,hashlib,collections
from checker import *
root=Path(__file__).resolve().parent.parent;here=root/'validator7'
s=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0719IST_07.json'))
p=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json'))
best={a['n']:a['certificate'] for a in p['best_numerical_diagnostics']}
L=[]
for j in s['modular_mutation_jobs']:
 n=j['n'];_,v,sh,r=parse(best[n])
 for x in j['iterations']:
  P=x['period'];t0=F(x['lattice_origin']);w=x['pre_slp_v'];z=[F(a)%1 for a in x['pre_slp_s']];assert n==len(w)==len(z)==len(set(w)) and min(w)>0
  # Independent full rational grid comparison via common denominator; not a claim on continuous cover.
  D=math.lcm(P,t0.denominator,*(a.denominator for a in sh+z));t0n=int(t0*D);a=[int(q*D) for q in sh];b=[int(q*D) for q in z]
  for k in range(P):
   t=t0n+k*(D//P)
   x1=sorted(min((i*t+j)%D,(-i*t-j)%D) for i,j in zip(v,a))
   x2=sorted(min((i*t+j)%D,(-i*t-j)%D) for i,j in zip(w,b))
   assert x1==x2,(n,j['seed'],k)
  L.append(dict(n=n,seed=j['seed'],period=P,lattice_origin=str(t0),points=P,verified=True))
R=[]
for j in s['whole_family_recombination_jobs']:
 for x in j['iterations']:
  if 'selected' not in x:continue
  n=j['n'];v=[a for a,b in x['selected']];sh=[F(b,10**8)%1 for a,b in x['selected']];r=F(j['target_radius'])
  assert len(v)==len(set(v))==n and min(v)>0
  # Raw vector identity correspondence to audited list (actual coverage checked separately).
  ident=id_of(n,v,sh,r)
  R.append(dict(n=n,seed=j['seed'],iteration=x['iteration'],raw_id=ident,reported_gap_count=x['exact_target_gap_count']))
fixtures=[]
for v,sh,r,e in [([1],[F(0)],F(1,2),True),([1],[F(0)],F(1,4),False),([1,2],[F(0),F(0)],F(1,3),True),([1],[F(1,2)],F(1,4),False),([1],[F(0)],F(0),False),([1,2],[F(3),F(-2)],F(1,3),True)]:
 z=examine(raw(len(v),v,sh,r));assert z['coverage']['covered']==e;fixtures.append(z)
for c in [raw(2,[1,1],[F(0)]*2,F(1,4)),raw(1,[0],[F(0)],F(1,4)),raw(1,[-1],[F(0)],F(1,4)),dict(raw(1,[1],[F(0)],F(1,4)),s_den=[0]),dict(raw(1,[1],[F(0)],F(1,4)),n=2),raw(1,[1.0],[F(0)],F(1,4)),raw(1,[1],[F(0)],F(-1,4))]:
 try:parse(c)
 except ValueError as e:fixtures.append(dict(raw=c,rejected=True,reason=str(e)))
 else:raise AssertionError
n,v,sh,r=parse(json.load(open(root/'validator/data/certificates_18_to_41.json'))[-1]);g=F(3801,160000);t=F(237889,1440000);assert distance(v,sh,t)==g and union(v,sh,g)['covered'] and sweep(v,sh,g)
out=dict(modular_grid_checks=L,recombination_record_checks=R,fixtures=fixtures,baseline_n41=dict(n=n,exact_gamma=str(g),attaining_time=str(t),reported_radius=str(r),strict_below_n43=g<F(1,44)),dual_milp_status=[dict(n=a['n'],seed=a['seed'],status=[x['status'] for x in a['iterations']],returned_candidate=a['certificate'] is not None) for a in s['dual_targeted_jobs']])
(here/'extras_audit.json').write_text(json.dumps(out,separators=(',',':')))
print('modular',len(L),'grid points',sum(x['points'] for x in L),'recombine',len(R),'fixtures',len(fixtures),'n41',g,flush=True)
