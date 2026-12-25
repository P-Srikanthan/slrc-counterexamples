"""Independent fixture, symmetry-deduplication, and exact baseline attaining proof."""
from pathlib import Path
from checker import *
from math import gcd
from functools import reduce
import json,collections
root=Path(__file__).resolve().parent.parent;here=root/'validator10'
S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1019IST_10.json'))
V=json.load(open(here/'vector_audit.json'));P=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0742IST_07.json'))
def canonical(c):
 n,v,s,r=parse(c);g=reduce(gcd,v);pairs=sorted(zip([w//g for w in v],s));v=[x for x,y in pairs];s=[y for x,y in pairs];w=v[0];a=s[0]
 # Translation of time, simultaneous reflection of all phases, integer common velocity scaling.
 # Normalize an anchor phase to zero and enumerate all possible choices of its roots.
 cs=[]
 for sign in [-1,1]:
  for k in range(w):
   t=(k-sign*a)/w
   cs.append(tuple((sign*z+u*t)%1 for u,z in zip(v,s)))
 z=min(cs)
 return sha256(json.dumps([n,v,list(map(str,z))],separators=(',',':')).encode()).hexdigest()
eq=[x for x in V['current_submission_audit'] if x.get('configuration_status')=='REJECT-exact-equality'];dims={x['raw']['n'] for x in eq}
index=collections.defaultdict(list)
for x in P['audit_records']:
 if x['raw']['n'] in dims:index[canonical(x['raw'])].append(x['id'])
eqchecks=[]
for x in eq:
 c=x['raw'];n,v,s,r=parse(c);sig=canonical(c);t=F(x['threshold_equality_witness']);assert r==F(1,n+1) and distance(v,s,t)==r and union(v,s,r)['covered']
 eqchecks.append(dict(n=n,id=x['id'],gamma=str(r),attaining_time=str(t),symmetry_hash=sig,prior_equivalent_ids=index[sig],status='REJECT-exact-equality'))
# Test exact coverage and malformed inputs.
fixtures=[]
for v,s,r,cov in [([1],[F(0)],F(1,2),True),([1],[F(0)],F(1,4),False),([1,2],[F(0),F(0)],F(1,3),True),([1],[F(1,2)],F(1,4),False),([1],[F(0)],F(0),False),([1,2],[F(3),F(-2)],F(1,3),True)]:
 z=examine(raw(len(v),v,s,r));assert z['coverage']['covered']==cov;fixtures.append(z)
for c in [raw(2,[1,1],[F(0)]*2,F(1,4)),raw(1,[0],[F(0)],F(1,4)),raw(1,[-1],[F(0)],F(1,4)),dict(raw(1,[1],[F(0)],F(1,4)),s_den=[0]),dict(raw(1,[1],[F(0)],F(1,4)),n=2),raw(1,[1.0],[F(0)],F(1,4)),raw(1,[1],[F(0)],F(-1,4))]:
 try:parse(c)
 except ValueError as e:fixtures.append(dict(raw=c,rejected=True,reason=str(e)))
 else:raise AssertionError
c=raw(2,[1,2],[F(0),F(0)],F(1,3));assert canonical(c)==canonical(raw(2,[3,6],[F(1,7),F(2,7)],F(1,3)))
n,v,s,r=parse(json.load(open(root/'validator/data/certificates_18_to_41.json'))[-1]);g=F(3801,160000);t=F(237889,1440000);assert distance(v,s,t)==g and union(v,s,g)['covered'] and sweep(v,s,g)
print('equality checks',eqchecks,flush=True)
out=dict(equality=eqchecks,fixtures=fixtures,baseline_n41=dict(n=n,exact_gamma=str(g),attaining_time=str(t),reported_radius=str(r),strict_below_n43=g<F(1,44)),numerical_cells_status=collections.Counter(str(x['MILP']['status']) for x in S['variable_boundary_cell_jobs']),sampled_zero_gap_stages=sum(x['stats'][1]==0 for j in S['focused_cover_jobs'] for x in j['iterations']))
(here/'extras_audit.json').write_text(json.dumps(out,separators=(',',':')))
