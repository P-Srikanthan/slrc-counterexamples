from audit_frozen import build_events,complement,possible
from audit_pair import masks_for_speed
from fractions import Fraction as F
from math import lcm
import json
from pathlib import Path
out=[]
for v,s,r,expected in [([1,2],[F(0),F(0)],F(1,3),[(F(1,3),F(1,3)),(F(2,3),F(2,3))]),([1],[F(0)],F(1,4),[(F(1,4),F(3,4))]),([1],[F(1,2)],F(1,4),[(F(0),F(1,4)),(F(3,4),F(1))])]:
 L,R,E=build_events(v,s,r);G=complement(E,L,None);assert [(F(a,L),F(b,L)) for a,b in G]==expected
 out.append(dict(v=v,s=list(map(str,s)),tau=str(r),complement=[[str(F(a,L)),str(F(b,L))] for a,b in G]))
# Exact arc intersections: two isolated t=0 & 1/2 can both be hit by w=2
# but not by w=1 at tau=1/4 because strict arcs only touch.
assert possible([(0,0),(2,2)],4,1,2)
assert not possible([(0,0),(2,2)],4,1,1)
T=[F(0),F(1,3),F(2,7),F(3,4)];r=F(1,10);D=lcm(r.denominator,*(t.denominator for t in T));R=int(r*D)
for w in range(1,8):
 endpoints=sorted(set([(int((-w*t-r)*D))%D for t in T]+[(int((-w*t+r)*D))%D for t in T]+[0,D]))
 expected=set()
 for a,b in zip(endpoints,endpoints[1:]):
  z=F(a+b,2*D);expected.add(sum(1<<i for i,t in enumerate(T) if min((z+w*t)%1,1-(z+w*t)%1)<r))
 assert masks_for_speed(w,[int(t*D) for t in T],D,R)==expected
print('3 gap fixtures; 2 strict arc intersection fixtures; 7 exact phase-mask fixtures: PASS')
(Path(__file__).resolve().parent/'exclusion_fixtures.json').write_text(json.dumps(dict(gap_fixtures=out,strict_arc_fixtures=2,exact_phase_mask_fixtures=7,status='PASS')))
