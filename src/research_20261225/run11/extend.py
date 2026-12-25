"""Extend new exact equality seeds by one or two distinct velocities, continuous global phase insertion,
then joint gap-loss/SLP. Not automatic chaining: target radius rechecked exactly."""
from gap_opt import *
import subprocess
def job(c,m,seed,mode):
 rng=np.random.default_rng(seed);v,s=parse(c);n=len(v);K=m-n;r=1/(m+1+.005)
 menu=sorted((set(range(1,8*m+1))|set(smooth_vector(m+60,13))|{k*(m+1)+a for k in range(8,13) for a in range(-4,5)})-set(v))
 if mode==1:menu=sorted(set(map(int,rng.choice(menu,min(400,len(menu)),replace=False)))|{w for w in range(1,2*m+1) if w not in v})
 inp=f'{m} {K} {len(menu)} 6 {mode} {seed} {r:.17g}\n'+' '.join(map(str,v))+'\n'+' '.join(map(str,s))+'\n'+' '.join(map(str,menu))+'\n'
 z=subprocess.run([str(here/'beam')],input=inp,text=True,capture_output=True,check=True);ls=z.stdout.splitlines();stat=list(map(float,ls[0].split()));cost=list(map(float,ls[1].split()));records=[]
 for j in range(min(4,int(stat[-1]))):
  vv=list(map(int,ls[3+3*j].split()));ss=np.array(list(map(float,ls[4+3*j].split())));assert len(vv)==m==len(set(vv));gg,_=exact_peaks_fast(np.array(vv,dtype=float),ss);pre=cert(vv,ss,gg,'new-equality-extension-raw')
  ss=normalize(vv,ss);L=Loss(vv,[r*.98,r],[.12,1.]);res=minimize(L,ss[1:],jac=True,method='L-BFGS-B',options={'maxiter':140,'ftol':1e-15,'gtol':1e-10});ss=np.r_[0.,res.x]%1;g,ss=slp_polish_worker((vv,ss,45));cc=cert(vv,ss,g,'new-equality-extension-SLP');records.append(dict(index=j,added_speeds=vv[n:],initial_added_shifts=[float(a) for a in map(float,ls[4+3*j].split()[n:])],approx_gamma=g,raw_certificate=pre,certificate=cc,gradient_calls=L.calls,threshold_screen=screen(cc)))
 return dict(n=m,source_n=n,seed=seed,mode=mode,menu_size=len(menu),stats=stat,step_costs=cost,iterations=records)
if __name__=='__main__':
 jobs=[]
 # Four seeds newly certified only in last validator checkpoint, never used for prior extensions.
 for c in P['exact_equality_witnesses']:
  for m in [c['n']+1,c['n']+2]:
   if m in V['remaining_target_dimensions']:
    for mode in [0,1]:jobs.append((c,m,260164000+len(jobs),mode))
 with ProcessPoolExecutor(max_workers=3) as p:
  fs={p.submit(job,*x):x[1:3] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['source_n'],a['n'],a['seed'],[x['approx_gamma'] for x in a['iterations']],flush=True)
    with open(here/'extend_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
