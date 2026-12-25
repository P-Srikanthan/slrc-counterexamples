from driver import *
from structural import gap_arcs
def rank(v,z,r,n,mode):
 g=gap_arcs(v,z,r);lo,hi=g.T;mid=(lo+hi)/2
 w=np.ones(len(lo)) if mode==0 else 1+np.sqrt((hi-lo)/max(1e-14,np.mean(hi-lo)))
 out=[]
 for a in range(1,1001):
  if a in v:continue
  if mode==0: start=(-r-a*mid)%1;width=np.full(len(lo),2*r)
  else:start=(-r-a*lo)%1;width=2*r-a*(hi-lo)
  good=width>=0;l=start[good];u=l+width[good];ww=w[good];cross=u>1
  if not len(l):continue
  p=np.r_[l,np.zeros(cross.sum()),np.minimum(u,1),u[cross]-1];d=np.r_[ww,ww[cross],-ww,-ww[cross]];ix=np.lexsort((-d,p));sort=p[ix];cur=np.cumsum(d[ix]);j=np.argmax(cur)
  out.append((float(cur[j]),a,float((sort[j]+sort[min(j+1,len(sort)-1)])/2%1)))
 return sorted(out,reverse=True)[:14]
def job(j):
 n,c,mode,a,b,score,seed=j
 v,z=parse(c);v.append(a);z=np.r_[z,b];g,s=slp_polish_worker((v,z,45));cc=cert(v,s,g,'external-seed-guided-insert')
 return dict(n=n,source_n=c['n'],seed=seed,inserted_speed=a,inserted_shift=b,score=score,mode=mode,approx_gamma=g,certificate=cc)
if __name__=='__main__':
 cs=json.load(open(HERE/'external_mv2_verified.json'))+json.load(open(HERE/'external_verified.json'))
 jobs=[]
 for c in cs:
  n=c['n']+1
  if n not in [68,85,82]:continue
  v,z=parse(c)
  for mode in [0,1]:
   for score,a,b in rank(v,z,1/(n+1+.01),n,mode):
    jobs.append((n,c,mode,a,b,score,260130000+len(jobs)))
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=3) as ex:
  fs={ex.submit(job,j):j for j in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['seed'],x['inserted_speed'],x['approx_gamma'],x['certificate']['disproves_up_to'],flush=True)
    with open(HERE/'insert_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',repr(e),flush=True)
