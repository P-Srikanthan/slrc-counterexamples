"""Large-neighborhood continuous weighted-gap beam repair, followed by simultaneous interval loss and SLP."""
from gap_opt import *
import subprocess
A={x['n']:x for x in P['maximum_bottleneck_cycle_jobs']}
def job(n,seed,mode,K):
 rng=np.random.default_rng(seed);c=A[n]['source_certificate'] if n in A else best[n];v,s=parse(c);n=len(v)
 # Include both bottleneck cycle runners for half the jobs; other removals favor upper speeds
 # and runners with weak unique coverage at a slightly tighter radius.
 r=1/(n+1+.02);p=(np.arange(4096)+.5)/4096;z=np.abs((np.array(v)[:,None]*p+s[:,None]+.5)%1-.5)<=r
 u=np.sum(z&(z.sum(axis=0)==1),axis=1);rank=np.argsort(u)
 ids=set()
 if n in A and mode==1:ids.update([x['left'] for x in A[n]['cycle']])
 pool=list(dict.fromkeys(list(rank[:max(15,n//2)])+sorted(range(n),key=lambda i:-v[i])[:20]))
 while len(ids)<K:ids.add(int(rng.choice(pool)))
 fx=[i for i in range(n) if i not in ids];vf=[v[i] for i in fx];sf=s[fx];removed=[v[i] for i in sorted(ids)]
 menu=sorted((set(v)|set(smooth_vector(n+35,13))|set(range(1,2*n+7))|{k*(n+1)+a for k in range(3,6) for a in range(-2,3)})-set(vf))
 # Limit speed menu to 110 deterministic sampled alternatives, always include removed speeds.
 menu=sorted(set(removed)|set(map(int,rng.choice(menu,min(110,len(menu)),replace=False))))
 inp=f'{n} {K} {len(menu)} 4 {mode} {seed} {r:.17g}\n'+' '.join(map(str,vf))+'\n'+' '.join(map(str,sf))+'\n'+' '.join(map(str,menu))+'\n'
 z=subprocess.run([str(here/'beam')],input=inp,text=True,capture_output=True,check=True);ls=z.stdout.splitlines();stat=list(map(float,ls[0].split()));cost=list(map(float,ls[1].split()));records=[]
 for j in range(min(2,int(stat[-1]))):
  val=float(ls[2+3*j]);vv=list(map(int,ls[3+3*j].split()));ss=np.array(list(map(float,ls[4+3*j].split())));assert len(vv)==n==len(set(vv))
  gg,_=exact_peaks_fast(np.array(vv,dtype=float),ss);pre=cert(vv,ss,gg,'weighted-continuous-gap-beam-raw');ss=normalize(vv,ss);L=Loss(vv,[r*.98,r],[.15,1.]);res=minimize(L,ss[1:],jac=True,method='L-BFGS-B',options={'maxiter':100,'ftol':1e-15,'gtol':1e-10});ss=np.r_[0.,res.x]%1
  g,ss=slp_polish_worker((vv,ss,40));cc=cert(vv,ss,g,'weighted-continuous-gap-beam-SLP')
  records.append(dict(index=j,weighted_gap_loss=val,raw_gamma=gg,approx_gamma=g,raw_certificate=pre,certificate=cc,gradient_calls=L.calls,threshold_screen=screen(cc)))
 return dict(n=n,seed=seed,mode=mode,removed_speeds=removed,k=K,menu=menu,stats=stat,step_costs=cost,iterations=records)
if __name__=='__main__':
 jobs=[(n,260162000+i,mode,6 if n<79 else 8) for i,(n,mode) in enumerate((n,m) for n in [58,59,60,61,62,68,69,71,72,75,78,85,86,87,88,90,94] for m in [0,1])]
 with ProcessPoolExecutor(max_workers=3) as p:
  fs={p.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],a['k'],a['stats'],[x['approx_gamma'] for x in a['iterations']],flush=True)
    with open(here/'beam_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
