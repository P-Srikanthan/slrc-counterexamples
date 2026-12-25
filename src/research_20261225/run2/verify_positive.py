from pathlib import Path
from fractions import Fraction as F
from math import lcm,ceil,floor
from collections import defaultdict
import sys,json
from exact_verifier import check_cover_exact
def check(c):
 n=c['n'];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(c['delta_num'],c['delta_den'])
 assert len(v)==len(s)==n and len(set(v))==n and min(v)>0 and r<F(1,n+1)
 # Independent integer-coordinate event sweep (solver-side redundant check).
 D=lcm(r.denominator,*(a.denominator for a in s));V=lcm(*v);L=D*V;rad=int(r*D);ev=defaultdict(int)
 ev[0]=ev[L]=0;count=0
 for vi,si in zip(v,s):
    a=int(si*D);f=V//vi
    for k in range(ceil(si-r),floor(si+vi+r)+1):
        l=max(0,(k*D-a-rad)*f);u=min(L,(k*D-a+rad)*f)
        if l<=u:ev[l]+=1;ev[u]-=1;count+=1
 active=0;prev=0
 for point,d in sorted(ev.items()):
    assert point==prev or active>0
    active+=d;prev=point
 assert active==0 and prev==L
 ok,ivs,_=check_cover_exact(v,s,r);assert ok
 if c.get('exact_gamma_witness_t'):
    t=F(c['exact_gamma_witness_t'])
    dist=min(min((a+b*t)%1,1-(a+b*t)%1) for b,a in zip(v,s));assert dist==r
 # Full interval list is reproducible even with just vectors; store greedy cover proof for best.
 return dict(n=n,radius=str(r),strict_margin=str(F(1,n+1)-r),integer_sweep_covered=True,total_intervals=count,repository_covered=ok,greedy_count=len(ivs),endpoint_distances=[str(min(min((a+b*t)%1,1-(a+b*t)%1) for b,a in zip(v,s))) for t in [0,1]],greedy_cover=[dict(a=str(i.a),b=str(i.b),runner_idx=i.runner_idx,k=i.k) for i in ivs])
if __name__=='__main__':
    root=Path(__file__).parent.parent
    cs=json.load(open(root/'run2/lean_build/data/certificates_18_to_41.json'))
    base=json.load(open(root/'run/rebuild/data/certificates_18_to_41.json'))
    chains=[]
    for n,m,vnew in [(22,23,31),(25,26,37)]:
        c=next(c for c in base if c['n']==n).copy();c.update(n=m,v=c['v']+[vnew],s_num=c['s_num']+[0],s_den=c['s_den']+[1]);z=check(c);chains.append({'certificate':c,'added_speed':vnew,'added_shift':'0','verification':z})
    proofs=[]
    for c in cs:
        z=check(c);proofs.append({'certificate':c,'verification':z});print('PASS',c['n'],z['radius'],z['strict_margin'],z['greedy_count'])
    lean=[]
    for c,r in zip(cs,[F(3,193),F(9,589)]):
        d=c.copy();d.update(delta_num=r.numerator,delta_den=r.denominator,exact_gamma_witness_t=None);z=check(d);lean.append({'certificate':d,'verification':z});print('Lean generated radius PASS',d['n'],r)
    json.dump({'strict_best':proofs,'baseline_explicit_chains':chains,'lean_generated_bounds':lean},open(root/'run2/proofs.json','w'),indent=2)
