"""Remove a vertex from every disjoint exact-threshold two-cycle of a selected chain at once.
Reinsert same number of speeds using continuous gap beam. This changes topology and velocity family;
the obstruction applies only to the retained old chain, not to all possible solutions.
"""
import sys,json,subprocess,math
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;HERE=root/'run6';sys.path[:0]=[str(HERE),str(root/'run3'),str(root/'run/solver_src')]
from cycle_lp import edges
from driver import parse,cert,slp_polish_worker,smooth_vector
rows=[json.loads(l) for l in open(HERE/'cycle_results.jsonl')]
def pairs(a):
 c=a['certificate'];v=c['v'];n=c['n'];V,E=edges(v,a['best_chain']);E={(i,j):(A,B) for i,j,A,B in E};out=[]
 for (i,j),(A,B) in E.items():
  if i<j and (j,i) in E:
   C,D=E[j,i]
   if F(-(A+C),B+D)==F(1,n+1):out.append(dict(speeds=[v[i],v[j]],indices=[i,j],edge_constants=[str(F(A,V)),str(F(C,V))],radius_coefficients=[str(F(B,V)),str(F(D,V))],bound=str(F(1,n+1))))
 return out
def job(n,seed,mode):
 a=next(x for x in rows if x['n']==n and x.get('best_chain') and F(x['certificate']['delta_num'],x['certificate']['delta_den'])==F(1,n+1))
 v,z=parse(a['certificate']);P=pairs(a);ids=set()
 for x in P:
  i,j=x['indices'];ids.add(min([i,j],key=lambda k:v[k]) if mode==0 else max([i,j],key=lambda k:v[k]))
 vf=[w for i,w in enumerate(v) if i not in ids];sf=[q for i,q in enumerate(z) if i not in ids]
 menu=sorted(set(v)|set(range(1,2*n+8))|set(smooth_vector(n+30,7))|set(smooth_vector(n+35,11))|set(smooth_vector(n+40,13))|{k*(n+1)+j for k in range(2,8) for j in range(-2,3)})
 r=1/(n+1+.006);inp=f'{n} {len(vf)} {len(menu)} 2 1 {seed} {r:.18g}\n'+' '.join(map(str,vf))+'\n'+' '.join(map(str,sf))+'\n'+' '.join(map(str,menu))+'\n'
 p=subprocess.run([str(root/'run4/seed_insert')],input=inp,text=True,capture_output=True,check=True);L=p.stdout.splitlines();count,trials,sweeps=map(int,L[0].split());out=[]
 for i in range(count):
  f=float(L[1+i*3]);vv=list(map(int,L[2+i*3].split()));zz=np.array(list(map(float,L[3+i*3].split())));g,ss=slp_polish_worker((vv,zz,35));cc=cert(vv,ss,g,'all-complementary-cycle-vertex-replacement')
  out.append(dict(n=n,seed=seed,mode=mode,source_cycle_seed=a['seed'],pair_count=len(P),removed_speeds=[v[i] for i in sorted(ids)],added_speeds=sorted(set(vv)-set(vf)),pairs=P,phase_option_sweeps=trials,coordinate_sweeps=sweeps,beam_index=i,uncovered_measure=f,approx_gamma=g,certificate=cc))
 return out
if __name__=='__main__':
 audit=[]
 for n in sorted({x['n'] for x in rows}):
  a=next((x for x in rows if x['n']==n and x.get('best_chain') and F(x['certificate']['delta_num'],x['certificate']['delta_den'])==F(1,n+1)),None)
  if a:
   P=pairs(a);allv=[v for x in P for v in x['speeds']];audit.append(dict(n=n,source_cycle_seed=a['seed'],pair_count=len(P),pairs=P,all_pairs_vertex_disjoint=len(set(allv))==len(allv),note='Count of vertex-disjoint pairs bounds required deleted vertices if all original chain transitions are retained; does not bound changes for other topologies.'))
 json.dump(audit,open(HERE/'pair_obstructions.json','w'),indent=2)
 jobs=[(n,260142000+i,mode) for i,(n,mode) in enumerate((n,m) for n in [59,62,69,61] for m in [0,1])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=3) as ex:
  fs={ex.submit(job,*j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a[0]['n'],a[0]['seed'],a[0]['pair_count'],[(x['approx_gamma'],x['added_speeds']) for x in a],flush=True)
    with open(HERE/'pair_results.jsonl','a') as o:
     for x in a:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
