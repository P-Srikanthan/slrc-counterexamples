"""Modular velocity deformation: v'=epsilon*v+kP, s'=epsilon*s+(epsilon*v-v')t0.
For t=t0+j/P, each distance to Z is unchanged, while between lattice points geometry changes.
The lattice is a search invariant only; SLP and exact continuous verification determine result.
"""
from pathlib import Path
import sys,json,math,collections
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;here=root/'run7'
sys.path[:0]=[str(root/'run3'),str(root/'run/solver_src')]
from driver import cert,slp_polish_worker,exact_peaks_fast
from structural import gap_arcs
from exact_verifier import check_cover_exact
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json'));V=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0642IST_06.json'))
targets=V['remaining_target_dimensions'];best={a['n']:a['certificate'] for a in P['best_numerical_diagnostics']}
def raw_mutate(v,s,mod,t0,rng,num,rank):
 vv=v.copy();ss=s.copy();moves=[];ids=list(rng.choice(rank,size=min(num,len(rank)),replace=False))
 for i in ids:
  old=vv[i];opts=[]
  for sign in [-1,1]:
   for k in range(-3,4):
    w=sign*old+k*mod
    if w<=0 or w>max(4*mod, max(v)+mod) or w==old:continue
    opts.append((w,sign))
  if not opts:continue
  # preserve admissibility by either moving to unused speed or exchanging two congruent classes.
  w,sign=opts[int(rng.integers(len(opts)))];z=(sign*ss[i]+(sign*old-w)*t0)%1
  if w in vv:
   j=vv.index(w);sgn=sign # reciprocal residue sign is same
   assert (old-sgn*w)%mod==0
   zz=(sgn*ss[j]+(sgn*w-old)*t0)%1
   vv[j]=old;ss[j]=zz
  vv[i]=w;ss[i]=z;moves.append([int(i),int(old),int(w),int(sign)])
 assert len(vv)==len(set(vv))
 return vv,ss,moves
def lattice_equal(v,s,w,z,P,t0):
 def dst(x):x%=1;return min(x,1-x)
 # Verify sorted multiset, including swapped congruence classes, at each rational grid point.
 for j in range(P):
  t=t0+F(j,P)
  if sorted(dst(a+b*t) for a,b in zip(s,v))!=sorted(dst(a+b*t) for a,b in zip(z,w)):return False
 return True
def job(n,mode,seed):
 rng=np.random.default_rng(seed);c=best[n];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])]
 va=np.array(v,dtype=float);sa=np.array(list(map(float,s)));g0,peaks=exact_peaks_fast(va,sa);deg=collections.Counter(i for h,a,b,t in peaks if h>g0-.00015 for i in (a,b));rank=sorted(range(n),key=lambda i:-deg[i])[:min(n,24)]
 r=1/(n+1+.005);pool=[];seen=set();stats=collections.Counter()
 for k in range(100):
  mod=[n+1,2*(n+1),2*(n+2)][(k+mode)%3];t0=F(0) if mode==0 else F(round(peaks[k%min(20,len(peaks))][3]*10**7),10**7)
  num=[1,2,3,5,8][k%5];w,z,moves=raw_mutate(v,s,mod,t0,rng,num,rank)
  key=tuple(sorted(zip(w,z)))
  if not moves or key in seen:continue
  seen.add(key);stats['distinct_mutations']+=1
  gap=gap_arcs(w,np.array(list(map(float,z))),r)
  measure=float(np.sum(gap[:,1]-gap[:,0])) if len(gap) else 0
  mx=float(np.max(gap[:,1]-gap[:,0])) if len(gap) else 0
  score=measure+5*mx
  pool.append((score,w,z,mod,t0,moves,measure,mx))
 pool.sort(key=lambda x:x[0]);out=[]
 # Pick best 3 differing mutation sets, and one more diverse choice.
 picks=pool[:3]+([pool[8]] if len(pool)>8 else [])
 for score,w,z,mod,t0,moves,measure,mx in picks:
  assert lattice_equal(v,s,w,z,mod,t0)
  gf,zf=slp_polish_worker((w,np.array(list(map(float,z))),45));cc=cert(w,zf,gf,'modular-lattice-invariant-velocity-deformation-SLP');stats['polished']+=1
  out.append(dict(n=n,seed=seed,mode=mode,period=mod,lattice_origin=str(t0),moves=moves,pre_slp_v=w,pre_slp_s=[str(x) for x in z],lattice_invariance_verified=True,pre_slp_gap_measure=measure,pre_slp_max_gap=mx,approx_gamma=gf,certificate=cc))
  if cc['exact_cover'] and F(cc['delta_num'],cc['delta_den'])<F(1,n+1):break
 return dict(n=n,mode=mode,seed=seed,stats=dict(stats),initial_approx_gamma=g0,iterations=out,certificate=min((x['certificate'] for x in out),key=lambda c:F(c['delta_num'],c['delta_den'])) if out else None)
if __name__=='__main__':
 jobs=[(n,m,260145000+i) for i,(n,m) in enumerate([(n,0) for n in targets]+[(n,1) for n in [59,61,62,69,71,85,86,87,88,94]])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=3) as ex:
  fs={ex.submit(job,*j):j for j in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['mode'],x['stats'],[a['approx_gamma'] for a in x['iterations']],flush=True)
    with open(here/'modular_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
