"""Redundant exact integer-weight endpoint sweep for checkpoint dual inequalities."""
import json,math
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
p=Path(__file__).parent
for l in (p/'attainment_results.jsonl').read_text().splitlines():
 a=json.loads(l);T=list(map(F,a['attaining_times']));q=a['dual_weights_num'];d=a['dual_weights_den'];n=a['n'];r=F(1,n+1)
 D=math.lcm(r.denominator,*(x.denominator for x in T));R=int(r*D);Tn=[int(t*D) for t in T];mx=0;arg=None
 assert all(isinstance(w,int) and w>=0 for w in q) and len(q)==len(T)
 for w in range(1,a['cap']+1):
  ev=defaultdict(int);active=0
  for t,z in zip(Tn,q):
   k=(-w*t)%D;u=(k-R)%D;v=(k+R)%D;ev[u]+=z;ev[v]-=z
   if u>v:active+=z
  for x,z in sorted(ev.items()):
   active+=z
   if active>mx:mx=active;arg=w
  assert mx<=d
 assert F(sum(q),d)==F(a['weighted_rational_bound'])
 print('PASS',n,'cap',a['cap'],'max_weight',mx,'den',d,'speed',arg,'lower_bound',a['weighted_rational_bound'],'ceil',a['minimum_changed_runners'],flush=True)
