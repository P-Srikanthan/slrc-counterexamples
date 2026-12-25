"""Independent verification of the solver's reported frozen-context exclusions.
No velocity/shift refinement: replay only its bounded negative claims.
Use scaled interval event sweep for fixed-runner complement, and intersection of lifted
open phase intervals, without the solver's phase-cell routine.
"""
from checker import *
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import collections,json
root=Path(__file__).resolve().parent.parent;h=root/'validator12'
S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1222IST_12.json'))
def build_events(v,s,tau):
 D=lcm(tau.denominator,*(a.denominator for a in s));L=D*lcm(*v);R=int(tau*L)
 ev=collections.defaultdict(lambda:[0,0,collections.Counter(),collections.Counter()])
 ev[0];ev[L]
 for w,z in zip(v,s):
  for k in range(-1,w+2):
   a=int((k-z-tau)*L/w);b=int((k-z+tau)*L/w)
   if b<=0 or a>=L:continue
   ev[a][0]+=1;ev[a][2][w]+=1
   ev[b][1]+=1;ev[b][3][w]+=1
 return L,R,sorted(ev.items())
def complement(events,L,skip):
 active=0;prev=None;g=[]
 def add(a,b):
  if g and g[-1][1]>=a:g[-1]=(g[-1][0],max(g[-1][1],b))
  else:g.append((a,b))
 for x,(starts,ends,ss,ee) in events:
  if prev is not None and active==0 and max(0,prev)<min(L,x):add(max(0,prev),min(L,x))
  active-=ends-ee.get(skip,0)
  if 0<=x<=L and active==0:add(x,x)
  active+=starts-ss.get(skip,0);prev=x
  assert active>=0
 assert active==0
 return g
def possible(G,L,R,w):
 # Each connected uncovered component must lie wholly within one strict band.
 # Lift the first allowable circular arc to a real interval and intersect with
 # each other arc's periodic translations. Endpoints are excluded throughout.
 a,b=G[0];width=2*R-w*(b-a)
 if width<=0:return False
 lo=(-R-w*a)%L;allowed=[(lo,lo+width)]
 for a,b in G[1:]:
  width=2*R-w*(b-a)
  if width<=0:return False
  x=(-R-w*a)%L
  nxt=[]
  for p,q in allowed:
   for k in range((p-x-width)//L,(q-x)//L+1):
    A=max(p,x+k*L);B=min(q,x+k*L+width)
    if A<B:nxt.append((A,B))
  if not nxt:return False
  allowed=nxt
 return True
def audit(j):
 n,v,s,r=parse(j['source_certificate']);tau=F(1,j['n']+1);L,R,E=build_events(v,s,tau)
 records=[]
 for z in j['stats']:
  skip=z['removed_speed'];G=complement(E,L,skip);G.sort(key=lambda x:x[1]-x[0],reverse=True);M=G[0][1]-G[0][0];assert M>0
  bound=(2*R-1)//M;vs=set(v)-{skip};tests=[w for w in range(1,bound+1) if w not in vs]
  feas=[w for w in tests if possible(G,L,R,w)];assert not feas
  vals=dict(removed_speed=skip,gap_count=len(G),singleton_contacts=sum(a==b for a,b in G),max_gap_width=str(F(M,L)),strict_max_speed_bound=bound,speed_tests=len(tests),feasible_speeds=feas)
  differences={k:[z[k],x] for k,x in vals.items() if z[k]!=x}
  records.append(dict(**vals,solver_differences=differences,status='PASS-frozen-exclusion'))
 return dict(n=j['n'],seed=j['seed'],mode=j['mode'],source_id=id_of(n,v,s,r),contexts=records)
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=5) as ex:
  out=[]
  for i,x in enumerate(ex.map(audit,S['open_threshold_single_jobs'],chunksize=1),1):
   out.append(x)
   if i%10==0:print(i,'/',len(S['open_threshold_single_jobs']),flush=True)
 (h/'frozen_audit.json').write_text(json.dumps(out,separators=(',',':')))
 print('jobs',len(out),'contexts',sum(len(x['contexts']) for x in out),'speed_tests',sum(y['speed_tests'] for x in out for y in x['contexts']),'differences',sum(bool(y['solver_differences']) for x in out for y in x['contexts']),flush=True)
