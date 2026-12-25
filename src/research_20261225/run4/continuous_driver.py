import sys,json,math,time,subprocess,os
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;HERE=root/'run4'
sys.path.insert(0,str(root/'run3'))
from driver import parse,cert,slp_polish_worker,exact_peaks_fast,smooth_vector
S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03.json'))
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02.json'))
V=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0337IST_03.json'))
best={x['n']:x for x in S['best_numerical_diagnostics']}
def runjob(job):
 n,c,seed,margin,mode,steps,rounds,B=job;v,z=parse(c)
 r=1/(n+1+margin);rng=np.random.default_rng(seed)
 if mode=='structured': menu=sorted(set(v)|set(range(1,2*n+7))|{k*(n+1)+a for k in range(3,10) for a in range(-4,5)})
 else:menu=sorted(set(v)|set(smooth_vector(n+45,13))|set(range(1,3*n+1)))
 g0,_=exact_peaks_fast(np.array(v,dtype=float),z)
 # target strict radius with continuous uncovered measure; no sampled points.
 inp=f'{n} {len(menu)} {steps} {rounds} {B} {seed} {r:.18g} {0.00005 if margin>.04 else 0.000002}\n'+' '.join(map(str,v))+'\n'+' '.join(map(str,z))+'\n'+' '.join(map(str,menu))+'\n'
 start=time.monotonic();p=subprocess.run([str(HERE/'continuous')],input=inp,text=True,capture_output=True,check=True)
 lines=p.stdout.strip().splitlines();stats=list(map(float,lines[0].split()));vv=list(map(int,lines[1].split()));zz=np.array(list(map(float,lines[2].split())))
 g1,s1=slp_polish_worker((vv,zz,55));cc=cert(vv,s1,g1,'continuous-gap-pair-beam-SLP')
 return dict(n=n,seed=seed,margin=margin,menu=mode,menu_size=len(menu),steps=steps,rounds=rounds,beam=B,initial_approx_gamma=g0,initial_uncovered_measure=stats[0],best_uncovered_measure=stats[1],phase_event_sweeps=int(stats[2]),coordinate_updates=int(stats[3]),pair_moves=int(stats[4]),accepted_pair_moves=int(stats[5]),approx_gamma=g1,certificate=cc,elapsed_seconds=time.monotonic()-start)
if __name__=='__main__':
 jobs=[]
 for n in [43,58,59,60,61,62,68,69,70,71,72,73,74,75,76,77,78,85,86,87,88,89,90,91,92,93,94]:
  for margin in ([.008,.06] if n in [59,61,62,68,71,85,86] else [.025]):
   c=best[n]['certificate']
   jobs.append((n,c,260131000+len(jobs),margin,'structured',30,2,3))
 # compare previous n43 best as independent seed, plus near-equality variants
 c=next(x for x in P['best_exact_gamma_diagnostics'] if x['n']==43)
 jobs.append((43,c,260131000+len(jobs),.03,'smooth',45,2,3))
 for n in [59,61,62,68,71,85,86]:
  jobs.append((n,best[n]['certificate'],260131000+len(jobs),.015,'smooth',45,2,3))
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=5) as ex:
  fs={ex.submit(runjob,j):j for j in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['seed'],x['initial_approx_gamma'],x['approx_gamma'],x['best_uncovered_measure'],x['certificate']['disproves_up_to'],flush=True)
    with open(HERE/'continuous_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f][0],repr(e),flush=True)
