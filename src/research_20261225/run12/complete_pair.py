"""Exhaustive two-runner finite-point phase feasibility over an entire velocity menu.
Each membership arc endpoint realizes all memberships of any adjacent open cell (closed arcs).
All phase endpoint masks indexed at once; complement query via global inverted big-int index.
CEGAR adds exact rational points from uncovered full-interval gaps; only exact cover is a proof."""
from one_free import *
from itertools import combinations
from collections import defaultdict
from smooth_speeds import smooth_vector
def phase_options(w,T,r,D):
 rad=int(r*D);events=defaultdict(lambda:[0,0]);active=0
 for i,t in enumerate(T):
  x=(-w*int(t*D))%D;a=(x-rad)%D;b=(x+rad)%D;bit=1<<i
  events[a][0]|=bit;events[b][1]|=bit
  if a>b:active|=bit
 out={}
 for p,(a,b) in sorted(events.items()):
  active|=a;out.setdefault(active,p);active&=~b
 return [(w,p,mask) for mask,p in out.items() if mask]
def choose_pair(T,menu,r,rng,forbidden=set()):
 D=math.lcm(r.denominator,*(t.denominator for t in T));allopts=[]
 for w in menu:allopts.extend(phase_options(w,T,r,D))
 # group identical masks within speed, sort by coverage. Keep all distinct masks.
 allopts.sort(key=lambda x:(-x[2].bit_count(),x[0],x[1]));N=len(allopts)
 idx=[0]*len(T);speed=defaultdict(int)
 for j,(w,p,b) in enumerate(allopts):
  bit=1<<j;speed[w]|=bit
  while b:
   k=b&-b;idx[k.bit_length()-1]|=bit;b^=k
 full=(1<<N)-1;goal=(1<<len(T))-1;order=sorted(range(len(T)),key=lambda i:idx[i].bit_count());tested=0
 for j,(w,p,mask) in enumerate(allopts):
  missing=goal^mask;possible=full^speed[w];tested+=1
  for i in order:
   if missing>>i&1:
    possible&=idx[i]
    if not possible:break
  if possible:
   k=(possible&-possible).bit_length()-1;u,q,_=allopts[k]
   return [(w,F(p,D)),(u,F(q,D))],dict(options=N,tested_options=tested,feasible=True)
 return None,dict(options=N,tested_options=tested,feasible=False)
def points(G,L,rng,limit=160):
 # Include 3 locations per largest gap; exact points inside gaps; random sample remaining.
 if not G:return []
 K=max(1,limit//3);select=G[:K//2]+rng.sample(G[K//2:],min(K-K//2,len(G[K//2:])))
 return sorted({F((4-i)*a+i*b,4*L) for a,b in select for i in (1,2,3)})
def job(c,seed,mode):
 n=c['n'];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(1,n+1)-F(1,10**10);rng=random.Random(seed)
 L,R,iv=integer_intervals(v,s,r)
 allg=gaps(iv,L,-1);t=[F(a+b,2*L) for a,b in allg[:100]]
 # For each runner count membership in tiny threshold gaps' near contacts; varying removal mode.
 rank=sorted(range(n),key=lambda i:-sum(abs(min((s[i]+v[i]*x)%1,1-(s[i]+v[i]*x)%1)-r)<F(1,10000) for x in t))
 if mode==0:ids=rng.sample(rank[:min(12,n)],2)
 elif mode==1:ids=[rng.choice(rank[:min(8,n)]),rng.choice([i for i in range(n) if i not in rank[:min(8,n)]])]
 else:ids=rng.sample(range(n),2)
 vf=[w for i,w in enumerate(v) if i not in ids];sf=[z for i,z in enumerate(s) if i not in ids]
 removed=[v[i] for i in ids];L,R,iv=integer_intervals(vf,sf,r);G=gaps(iv,L,-1)
 menu=sorted((set(range(1,3*n+1))|set(smooth_vector(n+70,13))|{k*(n+1)+j for k in range(4,9) for j in range(-3,4)}|set(removed))-set(vf))
 T=points(G,L,rng,180);initial=list(T);steps=[];results=[]
 for k in range(5):
  q,stats=choose_pair(T,menu,r,rng);entry=dict(stage=k,points_count=len(T),points=list(map(str,T)),**stats);steps.append(entry)
  if q is None:break
  vv=vf+[w for w,z in q];ss=sf+[z for w,z in q];newL,newR,iv=integer_intervals(vv,ss,r);GG=gaps(iv,newL,-1)
  entry.update(selected=[[w,str(z)] for w,z in q],gap_count=len(GG))
  if not GG:
   cc=raw(vv,ss,r,'complete-two-free-runner-CEGAR');assert cc['exact_cover'];results.append(dict(certificate=cc));break
  gg,zz=slp_polish_worker((vv,np.array(list(map(float,ss))),35));cc=cert(vv,zz,gg,'complete-two-free-runner-CEGAR-SLP');results.append(dict(certificate=cc,approx_gamma=gg,threshold_screen=screen(cc)))
  T=sorted(set(T+points(GG,newL,rng,90)))
  if len(T)==entry['points_count']:break
 return dict(n=n,seed=seed,mode=mode,source_certificate=c,removed_speeds=removed,menu=menu,radius=str(r),steps=steps,results=results)
if __name__=='__main__':
 # Self-test: two speeds can cover two explicitly selected rational times, check returned phases.
 T=[F(0),F(1,3),F(2,3)];r=F(1,10);q,_=choose_pair(T,[1,2,3],r,random.Random(1));assert q and all(any(min((z+w*t)%1,1-(z+w*t)%1)<=r for w,z in q) for t in T)
 C=P['exact_equality_witnesses'];best=[x['certificate'] for x in P['global_best_numerical_diagnostics'] if x['n'] in [58,60,68,70,72,74,75,76,77,78,90,91,92,93,94]]
 jobs=[(c,260172000+i,0) for i,c in enumerate(C+best)]+[(c,260173000+i,1) for i,c in enumerate(C)]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as p:
  fs={p.submit(job,*x):x[1] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],[(s['options'],s['tested_options'],s['feasible']) for s in a['steps']],len(a['results']),flush=True)
    with open(here/'complete_pair_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
