"""Exact local tangent disjunction at every equality point. Solves ordering constraints, 
and attempts cycle-guided nonlocal coordinated phase moves. No global impossibility inference."""
from pathlib import Path
import sys,json,math,random,collections
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;here=root/'run10'
sys.path[:0]=[str(root/'run3'),str(root/'run6'),str(root/'run/solver_src')]
from driver import cert,slp_polish_worker,exact_peaks_fast
from exact_verifier import check_cover_exact
from threshold_screen import screen
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json'))
def active_times(v,s,r):
 # Exact circular endpoint sweep: count intervals covering immediately left, remove ends then
 # inspect interior coverage at the endpoint. Account for wrapping separately.
 events=collections.defaultdict(lambda:[0,0]);count=0
 for w,z in zip(v,s):
  for k in range(w):
   a=((k-z-r)/w)%1;b=((k-z+r)/w)%1
   events[a][0]+=1;events[b][1]+=1
   if a>b:count+=1
 T=[]
 for t,(starts,ends) in sorted(events.items()):
  interior=count-ends
  assert interior>=0
  if interior==0:T.append(t)
  count=interior+starts
 return T
def active(v,s,r,t):
 x=[(z+w*t)%1 for w,z in zip(v,s)];A=tuple(i for i,z in enumerate(x) if z==r);B=tuple(i for i,z in enumerate(x) if z==1-r)
 assert A and B and all(min(z,1-z)>=r for z in x)
 margin=min((min(z,1-z)-r for z in x if min(z,1-z)>r),default=F(1,2)-r)
 return A,B,margin
def close_edge(reach,a,b):
 if a==b or reach[b]>>a&1:return None
 c=reach.copy();targets=c[b]|1<<b
 for i in range(len(c)):
  if i==a or c[i]>>a&1:c[i]|=targets
 return c
def solve(n,C,limit=100000):
 # Each equality point requires some left end to extend past a right start; choose directed edge h_A<h_B.
 # Transitive closure makes every branch exact (integer bitsets); if cutoff, UNKNOWN.
 nodes=0;forced=[(a[0],b[0]) for a,b in C if len(a)==len(b)==1];R=[0]*n;path=[]
 for a,b in forced:
  x=close_edge(R,a,b)
  if x is None:
   # reconstruct path b -> a using already accepted edges
   adj=collections.defaultdict(list)
   for i,j in path:adj[i].append(j)
   q=[b];par={b:None}
   for u in q:
    for w in adj[u]:
     if w not in par:par[w]=u;q.append(w)
   assert a in par
   cyc=[a]
   while cyc[-1]!=b:cyc.append(par[cyc[-1]])
   return 'FORCED_CYCLE',list(reversed(cyc)),1
  R=x;path.append((a,b))
 def dfs(R):
  nonlocal nodes;nodes+=1
  if nodes>limit:return 'CUTOFF',None
  options=None
  for a,b in C:
   if any(R[i]>>j&1 for i in a for j in b):continue
   opts=[(i,j) for i in a for j in b if not R[j]>>i&1]
   if not opts:return 'UNSAT',None
   if options is None or len(opts)<len(options):options=opts
  if options is None:
   # topological order: descending number of successors; strict edges decrease count
   return 'SAT',sorted(range(n),key=lambda i:-R[i].bit_count())
  for i,j in options:
   new=close_edge(R,i,j);assert new is not None
   status,ans=dfs(new)
   if status!='UNSAT':return status,ans
  return 'UNSAT',None
 status,ans=dfs(R);return status,ans,nodes
def job(c,seed):
 n=c['n'];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(1,n+1);assert check_cover_exact(v,s,r)[0]
 T=active_times(v,s,r);assert T
 data=[active(v,s,r,t) for t in T];C=sorted(set((a,b) for a,b,_ in data));eps=min([r,F(1,2)-r]+[m for a,b,m in data])/ (4*(1+max(v)))
 status,order,nodes=solve(n,C);moves=[];rng=random.Random(seed)
 result=dict(n=n,seed=seed,source_certificate=c,attaining_times=[str(t) for t in T],active_pairs=[dict(t=str(t),left=list(a),right=list(b),nonactive_margin=str(m)) for t,(a,b,m) in zip(T,data)],unique_disjunctions=len(C),forced_edges=sum(len(a)==len(b)==1 for a,b in C),local_radius=str(eps),status=status,order_or_cycle=order,nodes=nodes)
 # Exact constructive search when a feasible infinitesimal phase order is found.
 if status=='SAT':
  rank={j:i for i,j in enumerate(order)}
  for k in range(0,75):
   h=eps/(max(v)*n*2**k);ss=[(z+w*rank[i]*h)%1 for i,(w,z) in enumerate(zip(v,s))]
   d=F(1,n+1)-h/4;ok,iv,_=check_cover_exact(v,ss,d)
   if ok:
    result['strict_certificate']=dict(n=n,v=v,s_num=[z.numerator for z in ss],s_den=[z.denominator for z in ss],delta_num=d.numerator,delta_den=d.denominator,disproves_up_to=math.ceil(1/d)-2,max_v=max(v),num_intervals=len(iv),exact_cover=True,speed_family='exact-tangent-order')
    break
 # Mutate phase(s) of nearest alternate runner at obstructing cycle times, then simultaneous SLP.
 if status=='FORCED_CYCLE':
  cyc=set(order);critical=[(t,a,b) for t,(a,b,m) in zip(T,data) if len(a)==len(b)==1 and a[0] in cyc and b[0] in cyc]
  for trial in range(3):
   vv=v.copy();zz=list(s);edits=[];chosen=rng.sample(critical,min(len(critical),2+trial))
   for t,a,b in chosen:
    # Bring an alternate near-boundary runner into the obstruction point; change no velocity initially.
    cand=[]
    for i,w in enumerate(v):
     if i in a+b or i in [x['index'] for x in edits]:continue
     x=(zz[i]+w*t)%1
     for sign in [1,-1]:
      target=(sign*r/2)%1;diff=(target-x+F(1,2))%1-F(1,2)
      cand.append((abs(diff),i,diff))
    cand.sort();_,i,diff=rng.choice(cand[:max(1,min(5,len(cand)))])
    zz[i]=(zz[i]+diff)%1;edits.append(dict(index=i,speed=v[i],time=str(t),shift_change=str(diff)))
   g,z=slp_polish_worker((vv,np.array(list(map(float,zz))),35));cc=cert(vv,z,g,'tangent-cycle-alternate-runner-SLP')
   moves.append(dict(trial=trial,edits=edits,approx_gamma=g,certificate=cc,threshold_screen=screen(cc)))
 result['moves']=moves;return result
if __name__=='__main__':
 C=P['exact_equality_witnesses'];jobs=[(c,260152000+i) for i,c in enumerate(C)]
 with ProcessPoolExecutor(max_workers=4) as p:
  fs={p.submit(job,*x):x[0]['n'] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['status'],a['unique_disjunctions'],a['forced_edges'],a['nodes'],[x['approx_gamma'] for x in a['moves']],bool(a.get('strict_certificate')),flush=True)
    with open(here/'tangent_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
