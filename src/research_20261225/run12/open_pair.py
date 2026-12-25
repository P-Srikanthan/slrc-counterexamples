"""Exhaustive finite-menu TWO-runner strict-threshold CEGAR. No arbitrary radius epsilon.
Every fixed residual closed gap, including a singleton, must be covered by one of the
two replacement runners strictly at tau. Open membership arcs at finite rational points:
any endpoint membership subset of adjacent open phase cell; enumerate cell midpoints.
A finite infeasible point set rules out all strict radii for this frozen context/menu."""
from open_exact import *
from complete_pair import points
from collections import defaultdict
def phase_options(w,T,r,D):
 rad=int(r*D);events=defaultdict(lambda:[0,0]);active=0
 for i,t in enumerate(T):
  x=(-w*int(t*D))%D;a=(x-rad)%D;b=(x+rad)%D;bit=1<<i
  events[a][0]|=bit;events[b][1]|=bit
  if a>b:active|=bit
 E=sorted(events);out={}
 for j,x in enumerate(E):
  a,b=events[x];active=(active&~b)|a
  y=E[j+1] if j+1<len(E) else E[0]+D
  if active and y>x:out.setdefault(active,(x+y)%(2*D))
 return [(w,p,mask) for mask,p in out.items()]
def choose(T,menu,r):
 D=math.lcm(r.denominator,*(t.denominator for t in T));opts=[]
 for w in menu:opts.extend(phase_options(w,T,r,D))
 opts.sort(key=lambda x:(-x[2].bit_count(),x[0],x[1]));N=len(opts);idx=[0]*len(T);speed=defaultdict(int)
 for j,(w,p,b) in enumerate(opts):
  bit=1<<j;speed[w]|=bit
  while b:
   k=b&-b;idx[k.bit_length()-1]|=bit;b^=k
 full=(1<<N)-1;goal=(1<<len(T))-1;order=sorted(range(len(T)),key=lambda i:idx[i].bit_count());tested=0
 for w,p,mask in opts:
  possible=full^speed[w];missing=goal^mask;tested+=1
  for i in order:
   if missing>>i&1:
    possible&=idx[i]
    if not possible:break
  if possible:
   k=(possible&-possible).bit_length()-1;u,q,_=opts[k]
   return [(w,F(p,2*D)),(u,F(q,2*D))],dict(options=N,tested_options=tested,feasible=True)
 return None,dict(options=N,tested_options=tested,feasible=False)
def pick_points(G,L,rng,limit):
 single=[F(a,L) for a,b in G if a==b];single=single if len(single)<=limit//2 else rng.sample(single,limit//2)
 intervals=[(a,b) for a,b in G if a<b];K=max(1,(limit-len(single))//3)
 sel=intervals[:K//2]+rng.sample(intervals[K//2:],min(K-K//2,len(intervals[K//2:])))
 return sorted(set(single+[F((2-i)*a+i*b,2*L) for a,b in sel for i in (0,1,2)]))
def job(pr,seed):
 c=pr['source_certificate'];n=c['n'];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(1,n+1);rng=random.Random(seed);removed=pr['removed_speeds'];vf=[w for w in v if w not in removed];sf=[z for w,z in zip(v,s) if w not in removed];menu=pr['menu']
 L,R,iv=open_intervals(vf,sf,r);G=closed_gaps(iv,L,-1);T=pick_points(G,L,rng,180);steps=[];results=[]
 for k in range(7):
  q,stat=choose(T,menu,r);entry=dict(stage=k,points=list(map(str,T)),points_count=len(T),**stat);steps.append(entry)
  if q is None:break
  assert all(any(min((z+w*t)%1,1-(z+w*t)%1)<r for w,z in q) for t in T)
  vv=vf+[w for w,z in q];ss=sf+[z for w,z in q];LL,RR,iv=open_intervals(vv,ss,r);GG=closed_gaps(iv,LL,-1);entry.update(selected=[[w,str(z)] for w,z in q],gap_count=len(GG))
  if not GG:
   cc=recover(vv,ss,r);assert cc['exact_cover'];results.append(dict(certificate=cc));break
  T=sorted(set(T+pick_points(GG,LL,rng,90)))
  if len(T)==entry['points_count']:break
 return dict(n=n,seed=seed,source_certificate=c,old_seed=pr['seed'],removed_speeds=removed,menu=menu,threshold=str(r),steps=steps,results=results)
if __name__=='__main__':
 # Compare phase masks against explicit exact evaluations on generated cell midpoints.
 T=[F(0),F(1,3),F(2,7),F(3,4)];r=F(1,10);D=math.lcm(r.denominator,*(t.denominator for t in T))
 for w in range(1,8):
  for _,p,mask in phase_options(w,T,r,D):
   z=F(p,2*D);assert mask==sum(1<<i for i,t in enumerate(T) if min((z+w*t)%1,1-(z+w*t)%1)<r)
 print('strict phase mask fixture PASS',flush=True)
 rows=[json.loads(l) for l in open(here/'complete_pair_results.jsonl')];jobs=[(a,260177000+i) for i,a in enumerate(rows)];print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as p:
  fs={p.submit(job,*x):x[1] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],[(s['options'],s['tested_options'],s['feasible']) for s in a['steps']],len(a['results']),flush=True)
    with open(here/'open_pair_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
