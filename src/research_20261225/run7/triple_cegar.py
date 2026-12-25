"""Exact three-free-phase finite point cover using endpoint bitsets and cardinality pruning."""
from pair_cegar import *
def triple_phase(PA,PB,PC,N):
 D,A=PA;E,B=PB;F0,C=PC;assert D==E==F0
 allmask=(1<<N)-1
 # Sort candidate lists by count; any dominated mask can be omitted, duplicates removed.
 def clean(arr):
  out=[];seen=set()
  for x,m in sorted(arr,key=lambda q:-q[1].bit_count()):
   if m in seen:continue
   seen.add(m)
   if any(m&z==m for _,z in out):continue
   out.append((x,m))
  return out
 A=clean(A);B=clean(B);C=clean(C)
 maxB=max(m.bit_count() for x,m in B);maxC=max(m.bit_count() for x,m in C)
 if max(x.bit_count() for _,x in A)+maxB+maxC<N:return None
 masks=[0]*N
 for j,(x,m) in enumerate(C):
  while m:
   l=m&-m;i=l.bit_length()-1;masks[i]|=1<<j;m^=l
 full=(1<<len(C))-1
 for x,a in A:
  need=allmask^a
  if need.bit_count()>maxB+maxC:break
  for y,b in B:
   if need.bit_count()>b.bit_count()+maxC:break
   rem=need&~b
   if rem.bit_count()>maxC:continue
   zmask=full
   while rem and zmask:
    l=rem&-rem;zmask&=masks[l.bit_length()-1];rem^=l
   if zmask:
    z=C[(zmask&-zmask).bit_length()-1][0]
    return F(x,D),F(y,D),F(z,D)
 return None
def job(n,seed):
 rng=random.Random(seed);c=best[n];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(1,n+1)-F(1,10**10)
 g,pk=exact_peaks_fast(np.array(v,dtype=float),np.array(list(map(float,s))));deg=collections.Counter(i for h,a,b,t in pk if h>=g-.0001 for i in (a,b));rank=sorted(range(n),key=lambda i:-deg[i])
 # select three high-conflict runners; distinct, varied n
 ids=rng.sample(rank[:min(15,n)],3);removed=[v[i] for i in ids];vf=[w for i,w in enumerate(v) if i not in ids];sf=[x for i,x in enumerate(s) if i not in ids]
 G=exact_gaps(vf,sf,r);points=witness_points(G,100,rng);D=math.lcm(r.denominator,*(t.denominator for t in points))
 menu=sorted((set(removed)|{x for w in removed for x in range(max(1,w-6),w+7)}|set(range(2*n-5,2*n+8))|{x for w in removed for x in (max(1,w//2),2*w,3*w)}|set(smooth_vector(n+18,13)))-set(vf))
 menu=[w for w in menu if 0<w<=8*n];C={w:phase_arcs(w,points,r,D) for w in menu}
 # all original speeds and nearby triple combinations; rank with sum of best assignment distances.
 import itertools
 combos=list(itertools.combinations(menu,3));rr=sorted(removed)
 combos.sort(key=lambda p:sum(abs(x-y) for x,y in zip(p,rr))+rng.random()*2)
 chosen=combos[:65]+rng.sample(combos[65:],min(35,len(combos[65:])))
 stats=collections.Counter();details=[];survivors=[];bestc=None;bestg=float('inf')
 for W in chosen:
  stats['speed_triples_tested']+=1;q=triple_phase(*(C[w] for w in W),len(points))
  if q is None:stats['exact_finite_point_infeasible']+=1;continue
  stats['initial_feasible']+=1;tt=list(points)
  for step in range(4):
   vv=vf+list(W);ss=sf+list(q);G2=exact_gaps(vv,ss,r);stats['exact_gap_evaluations']+=1
   if not G2:
    ok,iv,_=check_cover_exact(vv,ss,r);assert ok
    cc=dict(n=n,v=vv,s_num=[x.numerator for x in ss],s_den=[x.denominator for x in ss],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=math.ceil(1/r)-2,exact_cover=True,num_intervals=len(iv),max_v=max(vv),speed_family='exact-three-free-phase-CEGAR')
    details.append(dict(speeds=W,status='strict-exact-pass',certificate=cc));bestc=cc;break
   survivors.append((float(sum((b-a for a,b in G2),F(0))),vv,ss,W))
   tt=sorted(set(tt+witness_points(G2,40,rng)));q=triple_phase(*(phase_arcs(w,tt,r) for w in W),len(tt))
   if q is None:stats['refined_finite_point_infeasible']+=1;details.append(dict(speeds=W,status='refined-finite-point-infeasible',points=[str(t) for t in tt]));break
  else:stats['bounded_cegar_unresolved']+=1
  if bestc:break
 if not bestc:
  seen=set()
  for gap,vv,ss,W in sorted(survivors,key=lambda x:x[0]):
   if W in seen:continue
   seen.add(W);g,zz=slp_polish_worker((vv,np.array(list(map(float,ss))),35));cc=cert(vv,zz,g,'exact-three-free-phase-CEGAR-SLP');stats['polished']+=1
   details.append(dict(speeds=W,status='polished-diagnostic',gap_measure=gap,approx_gamma=g,certificate=cc))
   if g<bestg:bestg=g;bestc=cc
   if cc['exact_cover'] and F(cc['delta_num'],cc['delta_den'])<F(1,n+1):bestc=cc;break
   if len(seen)>=3:break
 return dict(n=n,seed=seed,removed_speeds=removed,fixed_v=vf,fixed_s=[str(z) for z in sf],initial_points=[str(t) for t in points],target_radius=str(r),initial_gap_count=len(G),selection_menu=menu,tested_triples=[list(x) for x in chosen],stats=dict(stats),details=details,certificate=bestc,approx_gamma=float(F(bestc['delta_num'],bestc['delta_den'])) if bestc else None)
if __name__=='__main__':
 jobs=[(n,260146000+i) for i,n in enumerate(targets)]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=2) as ex:
  fs={ex.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['stats'],x['approx_gamma'],flush=True)
    with open(here/'triple_cegar_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
