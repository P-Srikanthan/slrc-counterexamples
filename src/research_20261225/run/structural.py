import sys,math,json,itertools
from fractions import Fraction as F
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'solver_src'))
from exact_verifier import check_cover_exact
# Poliakova A, B, C tables, as reproduced by Fang arXiv:2611.01188v1.
rules={
'A':([8,32,192],[([12,24,48,96],2,2),([16,64],0,-4),([3,9],1,0)]),
'B':([8,32,36,40,72,180,192,240],[([12,24,48,60,96,108,120],2,2),([16,64,80],0,-4),([216],0,-8),([3,9,27],1,1),([15,45,135],3,1)]),
'C':([4,16,20,36,40,64,72,240,384,432],[([12,24,48,96,192],2,2),([60,108,120,216],2,-2),([8,128],0,-4),([80,144],0,4),([32],0,-6),([3,45,81],1,-1),([5,9],1,1),([15,27],1,0)])}
def recipe(N,name,scale,odd_cut,reflection=1):
  D=F(1,N+1); R,P=rules[name]; d={v:F(0) for v in range(2,2*N+1,2)}
  for v in R:d.pop(scale*v,None)
  for vs,a,h in P:
    for v in vs:
      v*=scale
      if (v%2==0 and v<=2*N) or (v%2 and (not odd_cut or v<=2*N)):
        d[v]=(reflection*(F(a,4)+F(h,4)*D))%1
  return d
def gaps(d,r):
  # approximate diagnostic only
  v=np.array(list(d));s=np.array([float(x) for x in d.values()]); k=np.arange(v.max()+2)
  a=(k[None,:]-s[:,None]-r)/v[:,None]; b=(k[None,:]-s[:,None]+r)/v[:,None]
  keep=(a<=1)&(b>=0);a=a[keep]; b=b[keep]; idx=a.argsort();a=a[idx];b=b[idx];end=np.maximum.accumulate(b)
  return np.sum(np.maximum(0,a[1:]-end[:-1]))+max(0,a[0])+max(0,1-end[-1])
results=[]; attempts=0
for n in range(43,95):
  best=None
  for N in range(max(1,n-4),n+5):
   for name,scale,oddcut in itertools.product(rules,[1,3],[False,True]):
    d=recipe(N,name,scale,oddcut); count=len(d); r=F(1000000-1,1000000*(n+1))
    if count>n+1: continue
    # if one excess, remove least uniquely covering speed from approximate grid.
    if count==n+1:
      t=(np.arange(10001)+.5)/10001;v=np.array(list(d));s=np.array([float(x) for x in d.values()]);c=np.abs(np.mod(v[:,None]*t+s[:,None]+.5,1)-.5)<=float(r)
      uniq=np.sum(c&(c.sum(0)==1),axis=1); options=[int(v[i]) for i in np.argsort(uniq)[:3]]
    else: options=[None]
    for drop in options:
      dd=d.copy()
      if drop is not None:del dd[drop]
      while len(dd)<n:dd[max(dd)+1]=F(0)
      attempts+=1; g=gaps(dd,float(r))
      if best is None or g<best['gap']:
        best=dict(n=n,N=N,rule=name,scale=scale,oddcut=oddcut,drop=drop,gap=float(g),v=list(dd),s_num=[s.numerator for s in dd.values()],s_den=[s.denominator for s in dd.values()],delta_num=r.numerator,delta_den=r.denominator)
      if g<1e-10:
        ok,ivs,_=check_cover_exact(list(dd),list(dd.values()),r)
        if ok:
          best.update(exact=True,num_intervals=len(ivs));break
    if best.get('exact'):break
   if best and best.get('exact'):break
  results.append(best); print(n,best['N'],best['rule'],best['gap'],best.get('exact',False),flush=True)
  with open('structural_results.json','w') as f:json.dump(dict(attempts=attempts,best=results),f)
