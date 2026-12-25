from fractions import Fraction as F
import sys,json,math
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).resolve().parent.parent;HERE=root/'run4';sys.path[:0]=[str(root/'run/solver_src'),str(root/'run2')]
from exact_verifier import check_cover_exact,exact_gamma
from verify_positive import check
def job(row):
 n,v,snum,rg,D=row;s=[F(a,D) for a in snum];g=F(rg);assert n==len(v)==len(s)==len(set(v)) and min(v)>0 and g<F(1,n+1)
 ok,iv,_=check_cover_exact(v,s,g);assert ok
 # Find exact attaining point from open arc coverage failure at g (not a float or closed-gap endpoint).
 ok_open,_,t=check_cover_exact(v,s,g,strict=True);assert not ok_open and t is not None
 assert min(min(z,1-z) for z in [(a+b*t)%1 for a,b in zip(s,v)])==g
 c=dict(n=n,v=v,s_num=[a.numerator for a in s],s_den=[a.denominator for a in s],delta_num=g.numerator,delta_den=g.denominator,exact_gamma_witness_t=str(t),disproves_up_to=math.ceil(1/g)-2,max_v=max(v),num_intervals=len(iv),speed_family='external-Cinna-Davis',source_url='https://github.com/1337isnot1337/solved-conjectures/blob/26454023de601b52ae5da756e1ec4b90bdf1e2ab/results/shifted-lonely-runner-counterexamples/certificates.json',attribution='Cinna Davis research collection; @aadrianvv (43–54), @tomdif (55–57), published certificate; not original solver discovery')
 p=check(c);return c,p
if __name__=='__main__':
 rows=json.load(open(HERE/'external_43_57.json'));out=[]
 with ProcessPoolExecutor(max_workers=4) as p:
  for c,z in p.map(job,rows):
   print(c['n'],z['radius'],z['strict_margin'],c['exact_gamma_witness_t'],z['greedy_count'],flush=True);out.append(dict(certificate=c,verification=z))
 json.dump(out,open(HERE/'external_proofs.json','w'),indent=2)
 json.dump([x['certificate'] for x in out],open(HERE/'external_verified.json','w'),indent=2)
