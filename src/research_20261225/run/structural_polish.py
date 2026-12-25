import sys,json,math,os
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
sys.path.insert(0,str(Path(__file__).resolve().parent/'solver_src'))
from slp_polish import slp_polish_worker
from exact_verifier import check_cover_exact
def job(x):
 v=x['v'];s=np.array([a/b for a,b in zip(x['s_num'],x['s_den'])]);n=x['n'];g,z=slp_polish_worker((v,s,24))
 srat=[F(round(float(a)*10**9),10**9)%1 for a in z]; r=F(math.ceil((g+2e-9)*10**9),10**9)
 ok,ivs,_=check_cover_exact(v,srat,r);m=math.ceil(1/r)-2 if ok else n-1
 return dict(n=n,source_N=x['N'],rule=x['rule'],approx_gamma=g,strict_dimension=m,exact_cover=ok,certificate=dict(n=n,disproves_up_to=m,speed_family='truncated-Poliakova-'+x['rule'],max_v=max(v),v=v,s_num=[q.numerator for q in srat],s_den=[q.denominator for q in srat],delta_num=r.numerator,delta_den=r.denominator,inv_delta=float(1/r),num_intervals=len(ivs)))
if __name__=='__main__':
 xs=json.load(open('structural_results.json'))['best'];xs=sorted(xs,key=lambda x:(x['n'] not in [43,44,45,46,47,48,49,50,60,70,80,90,94],x['n']))
 with ProcessPoolExecutor(max_workers=4) as p:
  fs={p.submit(job,x):x['n'] for x in xs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['approx_gamma'],a['strict_dimension'],a['exact_cover'],flush=True)
    with open('structural_polish.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e: print('ERROR',fs[f],repr(e),flush=True)
