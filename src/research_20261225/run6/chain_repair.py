"""Exact negative-cycle-guided cyclic chain topology edits and velocity substitutions.
No numerical proof: all accepted bounds pass exact rational coverage; phase assignments via exact BF.
"""
from pathlib import Path
import sys,json,math,random,collections,hashlib
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;HERE=root/'run6'
sys.path[:0]=[str(root/'run3'),str(root/'run/solver_src'),str(root/'run6')]
from cycle_lp import best,targets,edges,feasible,make,chain
from driver import parse,smooth_vector
rows=[json.loads(x) for x in open(HERE/'cycle_results.jsonl')]
starts={n:sorted([x for x in rows if x['n']==n and x['best_chain']],key=lambda z:F(z['certificate']['delta_num'],z['certificate']['delta_den'])) for n in targets}
def active_transitions(v,ch,cyc):
 # pred cycle records i<-j; chain transitions (i,j). Select binding parallel edges only.
 if not cyc:return list(range(len(ch)-1))
 pairs=set((cyc[i],cyc[(i+1)%len(cyc)]) for i in range(len(cyc)))
 V=math.lcm(*v);low={}
 for k,((i,a),(j,b)) in enumerate(zip(ch,ch[1:])):
  if (i,j) in pairs:
   A=a*(V//v[i])-b*(V//v[j]);key=(i,j)
   if key not in low or A<low[key][0]:low[key]=(A,[k])
   elif A==low[key][0]:low[key][1].append(k)
 return [k for A,ks in low.values() for k in ks] or list(range(len(ch)-1))
def try_edit(v,ch,s,cyc,rng,mode):
 idx=active_transitions(v,ch,cyc);k=rng.choice(idx)
 i,a=ch[k];j,b=ch[k+1]
 # Centers from present rational potentials, not normalized phases; k labels remain compatible.
 t=(a-s[i])/v[i];u=(b-s[j])/v[j];mid=(t+u)/2
 if mode==0:
  choices=[]
  for h,w in enumerate(v):
   z=round(w*mid+s[h])
   if (h,z)!=(i,a) and (h,z)!=(j,b):
    phase=abs(w*mid+s[h]-z);choices.append((phase,h,z))
  choices.sort();_,h,z=rng.choice(choices[:min(9,len(choices))])
  new=ch.copy()
  if k>0 and rng.random()<.40:new[k]=(h,z)
  elif k+1<len(ch)-1 and rng.random()<.40:new[k+1]=(h,z)
  else:new.insert(k+1,(h,z))
  return list(v),new,dict(kind='topology',edge=k,via_speed=v[h])
 else:
  h=rng.choice(list(set(cyc))) if cyc else rng.choice([i,j]);old=v[h];n=len(v)
  choices=sorted((set(range(max(1,old-12),old+13))|{2*old,old//2,3*old,old//3}|{k*(n+1)+a for k in range(1,9) for a in range(-3,4)}|set(smooth_vector(n+25,7)))-set(v)-{0})
  if not choices:return list(v),ch,dict(kind='skip')
  w=rng.choice(choices);newv=list(v);newv[h]=w
  ts=[(a-s[h])/old for i,a in ch[:-1] if i==h]
  if not ts:return list(v),ch,dict(kind='skip')
  angles=[(-w*t)%1 for t in ts];phase=rng.choice(angles+[s[h]%1,0.,.25,.5,.75]);new=[(i,round(w*(a-s[h])/old+phase)) if i==h else (i,a) for i,a in ch]
  if new[0][0]==h:new[-1]=(h,new[0][1]+w)
  return newv,new,dict(kind='velocity',old=old,new=w)
def job(n,seed,mode,attempts):
 rng=random.Random(seed);g=starts[n][0] if starts[n] else None
 if g is None:return None
 source=best[n][g['seed_rank'] if g['seed_rank']<len(best[n]) else 0][1];v,s0=parse(source);ch=[tuple(x) for x in g['best_chain']]
 tau=F(1,n+1);target=tau-F(1,10**12);r0=F(g['certificate']['delta_num'],g['certificate']['delta_den']);r0=max(tau,r0)
 V,E=edges(v,ch);x,_,_=feasible(n,V,E,r0)
 if x is None:return None
 s=[float(a*b) for a,b in zip(v,x)];base=(list(v),ch,s,r0);cur=base;bestc=g['certificate'];bestr=r0;bestch=ch;stats=collections.Counter();moves=[];history=[]
 # Fixed-chain proposals are exact; finite radius ladder allows exploration and pressure toward threshold.
 for step in range(attempts):
  v,ch,s,r=cur;V,E=edges(v,ch);xt,cyc,_=feasible(n,V,E,target);stats['bf_calls']+=1
  if xt is not None:
   d=make(v,xt,target,'exact-negative-cycle-repair');assert d['exact_cover'];bestc=d;bestr=target;bestch=ch;stats['strict_pass']+=1;break
  v2,ch2,move=try_edit(v,ch,s,cyc,rng,mode if mode<2 else rng.randrange(2));stats[move['kind']+'_proposals']+=1
  if move['kind']=='skip':continue
  V2,E2=edges(v2,ch2);xx,c2,_=feasible(n,V2,E2,target);stats['bf_calls']+=1
  if xx is not None:
   d=make(v2,xx,target,'exact-negative-cycle-repair');assert d['exact_cover'];bestc=d;bestr=target;bestch=ch2;stats['strict_pass']+=1;moves.append(move);break
  # Try equality or current upper bound; accept topology changes retaining feasibility.
  hi=r;xx,_,_=feasible(n,V2,E2,hi);stats['bf_calls']+=1
  if xx is None:
   # Occasionally accept a tiny radius increase, not an arbitrary large degradation.
   hi=r+F(1,10**5 if mode==0 else 10**4);xx,_,_=feasible(n,V2,E2,hi);stats['bf_calls']+=1
   if xx is None or rng.random()>.1:continue
  else:
   lo=tau
   if hi>tau:
    for _ in range(12):
     mid=(hi+lo)/2;yy,_,_=feasible(n,V2,E2,mid);stats['bf_calls']+=1
     if yy is None:lo=mid
     else:hi=mid;xx=yy
  s2=[float(a*b) for a,b in zip(v2,xx)]
  cur=(v2,ch2,s2,hi);stats['accepted']+=1;moves.append(dict(step=step,radius=str(hi),**move))
  if hi<bestr or (hi==bestr and v2!=bestc['v']):
   d=make(v2,xx,hi,'exact-negative-cycle-repair-upper');assert d['exact_cover'];bestc=d;bestr=hi;bestch=ch2;history.append(dict(step=step,radius=str(hi),move=move))
  if step%50==49 and r>bestr+F(1,10**4):cur=base;stats['restarts']+=1
 return dict(n=n,seed=seed,mode=mode,attempts=attempts,source_cycle_seed=g['seed'],initial_radius=str(r0),approx_gamma=float(bestr),stats=dict(stats),accepted_moves=moves,improvements=history,best_chain=bestch,certificate=bestc)
if __name__=='__main__':
 jobs=[(n,260140000+i,mode,160) for i,(n,mode) in enumerate((n,m) for n in [94,62,59,61,69,71,85,86,87,88,58,60,68,70,72,73,74,75,76,77,78,89,90,91,92,93] for m in [0,2])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(job,*j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result()
    if a is None:print('SKIP',fs[f],flush=True);continue
    print(a['n'],a['seed'],a['initial_radius'],a['approx_gamma'],a['stats'],flush=True)
    with open(HERE/'repair_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
