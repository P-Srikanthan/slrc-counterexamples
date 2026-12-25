"""Strengthen tangent-cycle local exclusion by max-bottleneck forced-edge cycle.
Use exact individual phase margin per edge; then try minimally invasive alternate entrants and SLP."""
from pathlib import Path
import sys,json,math,random,collections
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;here=root/'run10'
sys.path[:0]=[str(root/'run3'),str(root/'run6'),str(root/'run/solver_src')]
from driver import cert,slp_polish_worker
from threshold_screen import screen
from tangent import active_times, active
def job(a,seed):
 c=a['source_certificate'];n=c['n'];v=c['v'];s=[F(x,y)%1 for x,y in zip(c['s_num'],c['s_den'])];r=F(1,n+1);rng=random.Random(seed);edges={}
 for t in active_times(v,s,r):
  A,B,_=active(v,s,r,t)
  if len(A)!=1 or len(B)!=1:continue
  i,j=A[0],B[0];w=min(v[i],v[j]);xs=[(z+q*t)%1 for q,z in zip(v,s)]
  # If h_i>=h_j, midpoint between shifted left end and right start is within e/w of t.
  # Nonactive runner distance drops by at most e*(1+v_k/w). Active linear distances stay positive <1/2.
  eps=min([min(r,F(1,2)-r)/(1+F(v[k],w)) for k in [i,j]]+[(min(x,1-x)-r)/(1+F(v[k],w)) for k,x in enumerate(xs) if k not in [i,j]])/2
  assert eps>0
  if (i,j) not in edges or eps>edges[i,j][0]:edges[i,j]=(eps,t)
 # Add forced directed edges by decreasing safety radius. First cycle is maximum bottleneck.
 adj=collections.defaultdict(list);cyc=None
 for (i,j),(rad,t) in sorted(edges.items(),key=lambda q:q[1][0],reverse=True):
  adj[i].append(j);q=[j];par={j:None}
  for p in q:
   for k in adj[p]:
    if k not in par:par[k]=p;q.append(k)
  if i in par:
   path=[i]
   while path[-1]!=j:path.append(par[path[-1]])
   path=path[::-1];cyc=list(zip(path,path[1:]+path[:1]));break
 assert cyc
 bound=min(edges[k][0] for k in cyc)
 wit=[dict(left=i,right=j,time=str(edges[i,j][1]),edge_safe_radius=str(edges[i,j][0])) for i,j in cyc]
 out=dict(n=n,seed=seed,source_certificate=c,prior_local_radius=a['local_radius'],strong_local_radius=str(bound),improvement_factor=str(bound/F(a['local_radius'])),cycle=wit,distinct_forced_pairs=len(edges),moves=[])
 # Find small alternate-entry shift for every edge in cycle; choose several and coordinate with SLP.
 for trial in range(3):
  z=s.copy();edits=[];occ=set()
  for i,j in rng.sample(cyc,min(len(cyc),1+trial)):
   t=edges[i,j][1];alts=[]
   for k,ww in enumerate(v):
    if k in [i,j] or k in occ:continue
    x=(z[k]+ww*t)%1
    for sign in [-1,1]:
     tar=(sign*(r-F(1,10**7)))%1;d=(tar-x+F(1,2))%1-F(1,2);alts.append((abs(d),k,d))
   alts.sort();_,k,d=alts[0 if trial==0 else rng.randrange(min(3,len(alts)))];z[k]=(z[k]+d)%1;occ.add(k);edits.append(dict(index=k,v=v[k],time=str(t),shift_change=str(d)))
  g,ss=slp_polish_worker((v,np.array(list(map(float,z))),55));cc=cert(v,ss,g,'maximum-bottleneck-cycle-minimal-entry-SLP');out['moves'].append(dict(trial=trial,edits=edits,approx_gamma=g,certificate=cc,threshold_screen=screen(cc)))
  if cc['exact_cover'] and F(cc['delta_num'],cc['delta_den'])<r:break
 return out
if __name__=='__main__':
 rows=[json.loads(x) for x in open(here/'tangent_results.jsonl')];S={}
 for a in rows:
  if a['status']=='FORCED_CYCLE' and (a['n'] not in S or F(a['local_radius'])>F(S[a['n']]['local_radius'])):S[a['n']]=a
 jobs=[(a,260154000+i) for i,a in enumerate(S.values())]
 with ProcessPoolExecutor(max_workers=3) as p:
  fs={p.submit(job,*x):x[0]['n'] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],float(F(a['prior_local_radius'])),float(F(a['strong_local_radius'])),float(F(a['improvement_factor'])),[x['approx_gamma'] for x in a['moves']],flush=True)
    with open(here/'cycle_bounds_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
