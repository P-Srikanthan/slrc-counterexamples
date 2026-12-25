"""Active peak cycle-directed speed substitution + continuous folded gap insertion + SLP."""
from pathlib import Path
import sys,json,math,time,subprocess
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.optimize import linprog
root=Path(__file__).resolve().parent.parent;HERE=root/'run6'
sys.path[:0]=[str(root/'run3'),str(root/'run/solver_src')]
from driver import parse,cert,slp_polish_worker,exact_peaks_fast,smooth_vector
from cycle_lp import best,targets
def job(n,seed,mode):
 rng=np.random.default_rng(seed);g0,c,src=best[n][0];v,z=parse(c);va=np.array(v,dtype=float)
 g,pk=exact_peaks_fast(va,z);threshold=1/(n+1);sel=[x for x in pk if x[0]>=g-0.00003][:max(200,8*n)];A=np.zeros((len(sel),n));b=np.zeros(len(sel));graph=np.zeros((n,n),dtype=bool);deg=np.zeros(n)
 for k,(h,i,j,t) in enumerate(sel):
  graph[i,j]=1;deg[i]+=1;deg[j]+=1
  if i>0:A[k,i-1]+=va[j]/(va[i]+va[j])
  if j>0:A[k,j-1]-=va[i]/(va[i]+va[j])
  A[k,-1]=-1;b[k]=-h
 obj=np.zeros(n);obj[-1]=1
 lp=linprog(obj,A_ub=A,b_ub=b,bounds=[(-.002,.002)]*(n-1)+[(0,.5)],method='highs')
 dual=np.zeros(n)
 if lp.success:
  for (h,i,j,t),w in zip(sel,-lp.ineqlin.marginals):dual[i]+=w;dual[j]+=w
 nc,labels=connected_components(csr_matrix(graph),directed=True,connection='strong');sizes=np.bincount(labels)
 cyc=(sizes[labels]>1)|np.diag(graph)
 # Unique coverage estimate to avoid replacing exceptionally indispensable runners.
 tt=(np.arange(10007)+.37)/10007;covered=np.abs((va[:,None]*tt+z[:,None]+.5)%1-.5)<=threshold
 uniques=(covered&(covered.sum(axis=0)==1)).sum(axis=1)
 score=(dual*max(1,len(sel))+deg*(cyc+.2))/(1+uniques/np.median(uniques+1))**.25
 score+=rng.random(n)*max(1,score.max())*.08
 if mode==0:k=1
 else:k=2
 # remove one high dual/support cycle vertex; second from a different active SCC where possible.
 order=np.argsort(-score);ids=[int(order[0])]
 if k==2:
  choices=[int(i) for i in order[1:] if labels[i]!=labels[ids[0]] and cyc[i]] or [int(i) for i in order[1:]]
  ids.append(choices[0])
 removed=[v[i] for i in ids];vf=[w for i,w in enumerate(v) if i not in ids];sf=[a for i,a in enumerate(z) if i not in ids]
 # Use continuous gap phase sweep. Include multiple smooth families and off-lattice neighbors.
 menu=sorted(set(v)|set(range(1,2*n+12))|set(smooth_vector(n+35,7))|set(smooth_vector(n+45,11))|set(smooth_vector(n+55,13))|{k*(n+1)+a for k in range(2,10) for a in range(-3,4)})
 r=1/(n+1+.008);B=3 if mode==0 else 2
 inp=f'{n} {len(vf)} {len(menu)} {B} 2 {seed} {r:.18g}\n'+' '.join(map(str,vf))+'\n'+' '.join(map(str,sf))+'\n'+' '.join(map(str,menu))+'\n'
 p=subprocess.run([str(root/'run4/seed_insert')],input=inp,text=True,capture_output=True,check=True);L=p.stdout.splitlines();count,trials,sweeps=map(int,L[0].split());out=[]
 for i in range(count):
  f=float(L[1+i*3]);vv=list(map(int,L[2+i*3].split()));ss=np.array(list(map(float,L[3+i*3].split())))
  g1,ss=slp_polish_worker((vv,ss,40));cc=cert(vv,ss,g1,'active-cycle-dual-directed-continuous-replacement')
  out.append(dict(n=n,seed=seed,mode=mode,source_checkpoint=src,initial_approx_gamma=g,active_peak_count=len(sel),active_SCC_sizes=sorted(sizes.tolist(),reverse=True)[:12],critical_speeds=[v[i] for i in order[:10]],removed_speeds=removed,inserted_speeds=sorted(set(vv)-set(vf)),phase_option_sweeps=trials,coordinate_sweeps=sweeps,beam_index=i,approx_gamma=g1,uncovered_measure=f,certificate=cc))
 return out
if __name__=='__main__':
 jobs=[(n,260139000+i,mode) for i,(n,mode) in enumerate((n,m) for n in [94,62,59,61,58,60,68,71,85,86,93,92,91,90,89,88,87,78,77,76,75,74,73,72,70,69] for m in [0,1])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(job,*j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a[0]['n'],a[0]['seed'],a[0]['removed_speeds'],[(x['inserted_speeds'],x['approx_gamma']) for x in a],flush=True)
    with open(HERE/'graph_results.jsonl','a') as o:
     for x in a:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
