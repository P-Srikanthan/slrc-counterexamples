import sys,json,math
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from driver import parse,cert,slp_polish_worker,exact_peaks_fast
from collections import defaultdict
HERE=Path(__file__).parent
# Exact source seed shifts are preserved; extrapolation heuristic near phase anchors.
def initial(c,n,style):
 v,z=parse(c);d=dict(zip(v,z));old=c['n']
 if style=='Ma': remove={8,32,96};odd=[3,9];top=2*(n+1)
 else:remove={4,16,20,40,96,120};odd=[3,5,9,15,45];top=2*(n+1)
 vs=[x for x in range(2,top+1,2) if x not in remove]+odd
 # choose one absent top, if family already size n-1, no removal
 if len(vs)>=n:
  # allow all high even exclusions from n-1 core; prioritize near top
  base=sorted(vs);opts=[x for x in base if x%2==0 and x>=top-12]
  return [( [x for x in base if x!=q],q,d) for q in opts if len(base)==n]
 if len(vs)==n-1:return [(sorted(vs),None,d)]
 return []
def phases(v,d,n,old,mode):
 out=[]
 for a in v:
  x=d.get(a)
  if x is None:
   # extrapolate only near-zero even phases; alternatives are zero.
   cand=[(abs(a-b),b) for b,x in d.items() if b%2==0 and abs((x+.5)%1-.5)<.013 and b<2*(old+1)]
   x=d[min(cand)[1]] if cand and mode==1 else 0.
   if mode==2:x=0.
  anchor=round(4*x)/4;res=x-anchor
  out.append((anchor+res*((old+1)/(n+1) if mode!=2 else 1))%1)
 return np.array(out)
def gap_arcs(v,s,r):
 # generate clipped intervals as floats only for ranking; exact verification follows.
 va=np.array(v);start=[];end=[]
 for a,b in zip(v,s):
  k=np.arange(0,a+2);l=np.maximum(0,(k-b-r)/a);u=np.minimum(1,(k-b+r)/a);m=l<=u;start.extend(l[m]);end.extend(u[m])
 ix=np.argsort(start);gaps=[];f=0
 for i in ix:
  l,u=start[i],end[i]
  if l>f+1e-15:gaps.append((f,l))
  f=max(u,f)
 if f<1:gaps.append((f,1.))
 return np.array(gaps)
def rank(v,s,r,n):
 g=gap_arcs(v,s,r)
 if len(g)==0:return [(0, next(i for i in range(1,1000) if i not in v),0.)]
 lo,hi=g.T;w=1+(hi-lo)/max(1e-12,np.mean(hi-lo));out=[]
 opts=sorted(set(range(1,6*n+1)) | {k*(n+1)+j for k in range(3,13) for j in range(-4,5)})
 for vi in opts:
  if vi in v:continue
  width=2*r-vi*(hi-lo);good=width>=0
  if not np.any(good):continue
  a=(-r-vi*lo[good])%1;b=a+width[good];ww=w[good];cross=b>1
  l=np.r_[a,np.zeros(cross.sum())];u=np.r_[np.minimum(b,1),b[cross]-1];weight=np.r_[ww,ww[cross]]
  tt=np.r_[l,u];dd=np.r_[weight,-weight];ix=np.lexsort((-dd,tt));p=tt[ix];score=np.cumsum(dd[ix]);j=int(np.argmax(score));z=(p[j]+p[min(j+1,len(p)-1)])/2%1
  out.append((float(score[j]/w.sum()),vi,float(z)))
 return sorted(out,reverse=True)[:3]
def job(spec):
 n,c,style,mode,seed=spec
 r=1/(n+1+.02);choices=[]
 for v,removed,d in initial(c,n,style):
  z=phases(v,d,n,c['n'],mode)
  for score,a,b in rank(v,z,r,n):choices.append((score,a,b,v,z,removed))
 choices.sort(key=lambda x:x[0],reverse=True);results=[]
 for score,a,b,v,z,removed in choices[:3]:
  vv=v+[a];zz=np.r_[z,b];g,ss=slp_polish_worker((vv,zz,45));cc=cert(vv,ss,g,'structured-extrapolation-gap-SLP')
  results.append(dict(n=n,seed=seed,source_n=c['n'],style=style,mode=mode,removed=removed,top=a,phase_at_insert=b,rank_score=score,approx_gamma=g,certificate=cc))
 return results
if __name__=='__main__':
 mv=json.load(open(HERE/'external_mv2_verified.json'));ext=json.load(open(HERE/'external_verified.json'));own=next(x['certificate'] for x in map(json.loads,open(HERE/'anneal_results.jsonl')) if x['seed']==260127007)
 jobs=[]
 for n in list(range(58,63))+[66]+list(range(68,79))+list(range(85,95)):
  for mode in [0,1]:
   c=(mv[0] if n<66 else mv[1]) if n<79 else ext[1]
   jobs.append((n,c,'Ma' if n<79 else 'extended',mode,260128000+len(jobs)))
 for n in [62,66,68,69,70]:
  jobs.append((n,own,'Ma',1,260128000+len(jobs)))
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(job,j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();n=fs[f][0];print(n,fs[f][4],[(x['top'],x['approx_gamma']) for x in a],flush=True)
    with open(HERE/'structural_results.jsonl','a') as o:
     for x in a:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f][0],repr(e),flush=True)
