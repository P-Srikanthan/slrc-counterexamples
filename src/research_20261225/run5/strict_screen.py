from fractions import Fraction as F
from math import lcm,ceil,floor
from pathlib import Path
import json,sys,hashlib
root=Path(__file__).resolve().parent.parent;here=root/'run5'
def screen(c):
 n=c['n'];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(1,n+1)
 assert n==len(v)==len(s)==len(set(v)) and min(v)>0
 D=lcm(r.denominator,*(q.denominator for q in s));V=lcm(*v);L=D*V;R=int(r*D)
 iv=[]
 for vi,si in zip(v,s):
  a=int(si*D);f=V//vi
  for k in range(ceil(si-r),floor(si+vi+r)+1):
   x=(k*D-a-R)*f;y=(k*D-a+R)*f
   if x< L and y>0:iv.append((x,y))
 iv.sort();end=0
 for x,y in iv:
  if y<=end:continue
  if x>=end:break
  end=y
  if end>L:return dict(open_target_cover=True,intervals=len(iv))
 t=F(end,L)
 d=min(min(q,1-q) for q in [(a+b*t)%1 for a,b in zip(s,v)])
 assert d>=r,(n,t,d,r)
 return dict(open_target_cover=False,intervals=len(iv),falsification_time=str(t),distance_at_time=str(d),threshold=str(r))
def run():
 cache={};records=[]
 for m in ['setcover','softmin','rule']:
  p=here/(m+'_results.jsonl')
  for row in map(json.loads,p.read_text().splitlines()):
   for x in row.get('iterations',[row]):
    for field in ['certificate','exact_rule_certificate']:
     c=x.get(field)
     if not c:continue
     key=json.dumps([c['n'],sorted((v,str(F(a,b)%1)) for v,a,b in zip(c['v'],c['s_num'],c['s_den']))],separators=(',',':'))
     ident=hashlib.sha256(key.encode()).hexdigest()
     if ident not in cache:cache[ident]=screen(c)
     z=dict(n=c['n'],method=m,seed=row['seed'],iteration=x.get('iteration'),phase_vector_sha256=ident,field=field,**cache[ident])
     if z['open_target_cover']:z['certificate']=c
     records.append(z)
 print('records',len(records),'distinct',len(cache),'strict',sum(x['open_target_cover'] for x in records),flush=True)
 json.dump(records,open(here/'strict_screen.json','w'),indent=2)
if __name__=='__main__':run()
