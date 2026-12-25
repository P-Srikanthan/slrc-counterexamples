"""Focused weighted set cover, global 1-exchange of velocity/phase, adaptive exact peak rows, SLP and strict rational screen."""
from pathlib import Path
import sys,json,subprocess,random,os,math
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;here=root/'run10'
sys.path[:0]=[str(root/'run3'),str(root/'run6'),str(root/'run/solver_src')]
from driver import parse,cert,slp_polish_worker,exact_peaks_fast,smooth_vector
from threshold_screen import screen
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0719IST_07.json'))
V=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0742IST_07.json'))
prev=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json'))
best={x['n']:x['certificate'] for x in P['global_best_numerical_diagnostics']}
eq={x['n']:x for x in prev['best_exact_gamma_diagnostics']}
att={x['n']:list(map(F,x['attaining_times'])) for x in P['exact_attainment_dual_bounds']}
def job(n,seed,mode):
 c=eq.get(n,best[n]) if mode==0 else best[n];v,z=parse(c);Q=1024; r=1/(n+1+([.01,.06][mode]))
 menu=sorted(set(v)|set(range(1,2*n+7))|set(smooth_vector(n+35,13))|{k*(n+1)+a for k in range(3,6) for a in range(-3,4)})
 rng=np.random.default_rng(seed);logs=[];pool=[float(x) for x in att.get(n,[])]
 for stage in range(2):
  g,peaks=exact_peaks_fast(np.array(v,dtype=float),z);pool += [t%1 for h,i,j,t in peaks[:min(65,len(peaks))] if h>r-0.0002]
  pool=list(dict.fromkeys(round(t,13) for t in pool))[-180:]
  G=1536 if stage==0 else 3072;t=np.r_[(np.arange(G)+rng.random())/G,pool];w=[1]*G+[4]*len(pool)
  inp=f'{n} {len(t)} {Q} {len(menu)} {1800 if stage==0 else 2200} {seed+stage} {r:.17g}\n'+'\n'.join(f'{x:.17g} {y}' for x,y in zip(t,w))+'\n'+' '.join(map(str,v))+'\n'+' '.join(str(round(float(x)*Q)%Q) for x in z)+'\n'+' '.join(map(str,menu))+'\n'
  p=subprocess.run([str(here/'focused')],input=inp,text=True,capture_output=True,check=True)
  a,b,d=p.stdout.splitlines();stats=list(map(int,a.split()));vv=list(map(int,b.split()));zz=np.array(list(map(int,d.split())),dtype=float)/Q
  gg,_=exact_peaks_fast(np.array(vv,dtype=float),zz);pre=cert(vv,zz,gg,'focused-set-cover-raw')
  h,ss=slp_polish_worker((vv,zz,24));cc=cert(vv,ss,h,'focused-set-cover-SLP')
  logs.append(dict(stage=stage,radius=r,rows=len(t),critical_rows=len(pool),initial_gamma=g,raw_gamma=gg,approx_gamma=h,stats=stats,raw_certificate=pre,certificate=cc,threshold_screen=screen(cc)))
  if cc['exact_cover'] and F(cc['delta_num'],cc['delta_den'])<F(1,n+1):break
  if h<g+0.00015:v,z=vv,ss
  else:v,z=parse(c)
 return dict(n=n,seed=seed,mode=mode,menu_size=len(menu),iterations=logs)
if __name__=='__main__':
 targets=V['remaining_target_dimensions'];jobs=[(n,260150000+i,0) for i,n in enumerate(targets)]+[(n,260151000+i,1) for i,n in enumerate([58,59,61,62,68,69,71,85,86,87,88,94])]
 with ProcessPoolExecutor(max_workers=5) as p:
  fs={p.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],[(x['stats'][:2],x['approx_gamma']) for x in a['iterations']],flush=True)
    with open(here/'results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
