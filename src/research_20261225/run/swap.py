import sys,json,math
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'solver_src'))
from slp_polish import slp_polish_worker, exact_peaks_fast
from smooth_speeds import smooth_vector
from exact_verifier import check_cover_exact
from search import fold,soft
prior=[json.loads(l) for l in open('attempts.jsonl')]
best42=min((x for x in prior if x['n']==42),key=lambda x:x['approx_gamma'])['certificate']
best43=min((x for x in prior if x['n']==43),key=lambda x:x['approx_gamma'])['certificate']
def task(k):
 seed=260125430+k;rng=np.random.default_rng(seed);src=best42 if k%3==0 else best43;n=43
 bank=dict(zip(src['v'],[a/b for a,b in zip(src['s_num'],src['s_den'])]));v=src['v'].copy()
 unused=list(set(smooth_vector(60,13))-set(v));unused.sort()
 if len(v)==43:
  for ix in rng.choice(np.arange(1,len(v)),size=1 if k%2 else 2,replace=False):v[ix]=int(rng.choice(unused));unused.remove(v[ix])
 else:v.append(int(rng.choice(unused)))
 v=sorted(v);s=np.array([bank.get(a,rng.random()) for a in v]);delta=1/44.3
 t=(np.arange(16384)+.5)/16384;old=[i for i in range(n) if v[i] in bank];cnt=(np.abs(np.mod(np.array(v)[old][:,None]*t+s[old,None]+.5,1)-.5)<=delta).sum(0)
 for i in [i for i in range(n) if v[i] not in bank]:
  B=4096;w=int(delta*B); f=np.bincount(np.floor(np.mod(-v[i]*t,1)*B).astype(int)%B,weights=(cnt==0),minlength=B); cs=np.r_[0,np.cumsum(np.tile(f,3))];starts=np.arange(B)+B-w;s[i]=(np.argmax(cs[starts+2*w+1]-cs[starts]+rng.random(B)*1e-6)+.5)/B;cnt+=np.abs(np.mod(v[i]*t+s[i]+.5,1)-.5)<=delta
 g0,s0=slp_polish_worker((v,s,30));s1=soft(v,s0.copy(),delta,rng,G=4096,steps=150);g1,s1=slp_polish_worker((v,s1,30))
 g,z=min([(g0,s0),(g1,s1)],key=lambda x:x[0]);srat=[F(round(float(a)*10**7),10**7)%1 for a in z];r=F(math.ceil((g+2e-7)*10**7),10**7);ok,ivs,_=check_cover_exact(v,srat,r);m=math.ceil(1/r)-2 if ok else 42
 return dict(n=n,seed=seed,source=src['n'],removed=sorted(set(src['v'])-set(v)),added=sorted(set(v)-set(src['v'])),approx_gamma=g,strict_dimension=m,exact_cover=ok,certificate=dict(n=n,disproves_up_to=m,speed_family='smooth-speed-swap',max_v=max(v),v=v,s_num=[q.numerator for q in srat],s_den=[q.denominator for q in srat],delta_num=r.numerator,delta_den=r.denominator,inv_delta=float(1/r),num_intervals=len(ivs)))
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=4) as p:
  fs={p.submit(task,k):k for k in range(16)}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['seed'],a['approx_gamma'],a['strict_dimension'],a['exact_cover'],flush=True)
    with open('swap.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
