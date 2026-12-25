"""Check only solver's recorded finite-menu infeasibility evidence at strict threshold.
Exact phase-cell enumeration and inverted bit index; no optimizer, no new search contexts.
"""
from checker import *
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import collections,json
root=Path(__file__).resolve().parent.parent;h=root/'validator12'
S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1222IST_12.json'))
def masks_for_speed(w,times,D,R):
 # A finite set of strict inequalities is locally open in phase, so at least
 # one interior cell realizes any feasible witness. At exact end events remove
 # ending arcs and add starting arcs, obtaining membership just to the right.
 events=collections.defaultdict(lambda:[0,0]);active=0
 for i,t in enumerate(times):
  c=(-w*t)%D;a=(c-R)%D;b=(c+R)%D;bit=1<<i
  events[a][0]|=bit;events[b][1]|=bit
  if a>b:active|=bit
 events[0];out=set()
 for x,(start,end) in sorted(events.items()):
  active=(active&~end)|start;out.add(active)
 return out
def audit(j):
 n,v,s,r=parse(j['source_certificate']);tau=F(j['threshold']);assert tau==F(1,n+1)
 rem=set(j['removed_speeds']);assert len(rem)==2 and rem<=set(v)
 fv=[w for w in v if w not in rem];fs=[z for w,z in zip(v,s) if w not in rem];menu=j['menu'];assert len(set(menu))==len(menu) and all(type(w)==int and w>0 and w not in fv for w in menu)
 stage=[]
 for z in j['steps']:
  pts=[F(t)%1 for t in z['points']];T=sorted(set(t for t in pts if distance(fv,fs,t)>=tau));assert T
  D=lcm(tau.denominator,*(t.denominator for t in T));R=int(tau*D);ti=[int(t*D) for t in T];P=len(T);full=(1<<P)-1
  # Group all attainable point sets by motion, including empty sets.
  choices=[];ranges={}
  for w in menu:
   masks=masks_for_speed(w,ti,D,R);a=len(choices);choices.extend((m,w) for m in sorted(masks));ranges[w]=(a,len(choices))
  # Bit i of idx[k] corresponds to an option covering point k. A pair solves
  # every point iff second option belongs to all indices of missing points.
  N=len(choices);wid=(N+7)//8;cols=[bytearray(wid) for _ in range(P)]
  for i,(mask,w) in enumerate(choices):
   m=mask
   while m:
    low=m&-m;k=low.bit_length()-1;cols[k][i>>3]|=1<<(i&7);m-=low
  idx=[int.from_bytes(x,'little') for x in cols];order=sorted(range(P),key=lambda i:idx[i].bit_count());anchor=order[0];checked=0;possible=None
  for i,(m,w) in enumerate(choices):
   if not (m>>anchor)&1:continue
   checked+=1;missing=full^m;a,b=ranges[w];allowed=((1<<N)-1)^(((1<<(b-a))-1)<<a)
   for p in order:
    if (missing>>p)&1:
     allowed&=idx[p]
     if not allowed:break
   if allowed:
    q=(allowed&-allowed).bit_length()-1;possible=[w,choices[q][1]];break
  assert possible is None,(j['seed'],possible)
  stage.append(dict(points=P,reported_points=len(pts),exact_masks_with_empty=N,anchor_options_checked=checked,solver_reported_feasible=z['feasible'],status='PASS-finite-menu-exclusion'))
 return dict(n=n,seed=j['seed'],removed_speeds=sorted(rem),menu_size=len(menu),source_id=id_of(n,v,s,r),stages=stage)
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as ex:
  out=[]
  for i,x in enumerate(ex.map(audit,S['open_threshold_pair_jobs'],chunksize=1),1):
   out.append(x)
   if i%10==0:print(i,'/',len(S['open_threshold_pair_jobs']),flush=True)
 (h/'pair_audit.json').write_text(json.dumps(out,separators=(',',':')))
 print('jobs',len(out),'phase masks',sum(y['exact_masks_with_empty'] for x in out for y in x['stages']),flush=True)
