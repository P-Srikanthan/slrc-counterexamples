import sys,os,json,math,time
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'solver_src'))
from smooth_speeds import smooth_vector, boxcar_1opt_worker
from slp_polish import slp_polish_worker, exact_peaks_fast
from exact_verifier import check_cover_exact
base=json.load(open('/workspace/shared/slrc-baseline/data/certificates_18_to_41.json'))
def fold(v,s,delta,rng,G=8192,B=2048,sweeps=32):
    t=(np.arange(G)+.5)/G
    phase=np.mod(np.array(v)[:,None]*t,1)
    bins=np.floor(np.mod(-phase,1)*B).astype(int)%B
    win=int(delta*B); starts=np.arange(B)+B-win
    rows=np.abs(np.mod(phase+s[:,None]+.5,1)-.5)<=delta
    cnt=rows.sum(axis=0); dw=np.ones(G); best=(int(sum(cnt==0)),s.copy())
    for j in range(sweeps):
      for i in rng.permutation(len(v)):
        cnt-=rows[i]; w=dw*(cnt==0)
        if not w.any(): cnt+=rows[i]; continue
        f=np.bincount(bins[i],w,minlength=B); cs=np.r_[0,np.cumsum(np.tile(f,3))]
        vals=cs[starts+2*win+1]-cs[starts]
        q=int(np.argmax(vals+rng.random(B)*1e-5))
        p=(q+.5)/B; row=np.abs(np.mod(phase[i]+p+.5,1)-.5)<=delta
        if np.sum(w*row)>=np.sum(w*rows[i]): s[i]=p; rows[i]=row
        cnt+=rows[i]
      u=int(sum(cnt==0))
      if u<best[0]: best=(u,s.copy())
      if not u: break
      dw[cnt==0]+=1
      if (j+1)%12==0: dw=np.maximum(1,.6*dw)
    return best[1],best[0]/G
def soft(v,s,delta,rng,G=4096,steps=180):
    t=np.arange(G)/G; v=np.array(v); phase=np.mod(v[:,None]*t,1); w=np.ones(G); m=np.zeros(len(v)); z=m.copy()
    best=(1.,s.copy())
    for step in range(steps):
      frac=step/max(1,steps-1); tau=delta*.20*(.015/.20)**frac; lr=delta*(.001+.5*.099*(1+np.cos(np.pi*frac)))
      ph=np.mod(phase+s[:,None]+v[:,None]*rng.random()/G,1); d=np.minimum(ph,1-ph); dm=d.min(0)
      if step%10==0:
        g=exact_peaks_fast(v.astype(float),s)[0]
        if g<best[0]:best=(g,s.copy())
      if step>=120 and step%30==0:w+=.8*(dm>delta)
      exc=np.maximum(0,dm-delta); grad=w*(exc+exc**3/delta**2)
      weights=np.exp(-(d-dm)/tau); weights/=weights.sum(0)
      gs=np.mean(weights*grad*np.where(ph<.5,1,-1),axis=1)
      m=.9*m+.1*gs;z=.999*z+.001*gs*gs
      s=np.mod(s-lr*(m/(1-.9**(step+1)))/(np.sqrt(z/(1-.999**(step+1)))+1e-8),1)
    return best[1]
def job(task):
    n,p,source,seed,mode=task; rng=np.random.default_rng(seed); rec=next(x for x in base if x['n']==source); v=smooth_vector(n,p) if n!=41 else rec['v']; bank=dict(zip(rec['v'],[a/b for a,b in zip(rec['s_num'],rec['s_den'])])); s=np.array([bank.get(x,rng.random()) for x in v]); delta=1/(n+1.3)
    if mode=='cold_repo':g,u,s=boxcar_1opt_worker((v,delta,8192,2048,45,seed))
    else:
      if mode=='jitter':s=np.mod(s+rng.normal(0,.012,len(s)),1)
      # place new members by grid folded 1-opt with all existing shifts fixed
      if n>source:
        t=(np.arange(16384)+.5)/16384
        old=[i for i,x in enumerate(v) if x in bank]; cnt=np.sum(np.abs(np.mod(np.array(v)[old][:,None]*t+s[old,None]+.5,1)-.5)<=delta,axis=0)
        for i in rng.permutation([i for i,x in enumerate(v) if x not in bank]):
          f=np.bincount(np.floor(np.mod(-v[i]*t,1)*4096).astype(int)%4096,weights=(cnt==0),minlength=4096); w=int(delta*4096); cs=np.r_[0,np.cumsum(np.tile(f,3))]; st=np.arange(4096)+4096-w; s[i]=(np.argmax(cs[st+2*w+1]-cs[st]+rng.random(4096)*1e-5)+.5)/4096; cnt+=np.abs(np.mod(v[i]*t+s[i]+.5,1)-.5)<=delta
      g0,s0=slp_polish_worker((v,s,30)); s1,u=fold(v,s.copy(),delta,rng,sweeps=25); g1,s1=slp_polish_worker((v,s1,40))
      g,s=min([(g0,s0),(g1,s1)],key=lambda x:x[0])
      if mode=='hybrid':
        s2=soft(v,s.copy(),delta,rng); g2,s2=slp_polish_worker((v,s2,35))
        if g2<g:g,s=g2,s2
    # round to 1e7 denominator and choose rational upper bound with 2e-7 slack; always exact check
    srat=[F(round(float(x)*10**7),10**7)%1 for x in s]
    r=F(math.ceil((g+2e-7)*10**7),10**7); ok,ivs,_=check_cover_exact(v,srat,r)
    m=math.ceil(1/r)-2 if ok else n-1
    result=dict(n=n,p=p,source=source,seed=seed,mode=mode,approx_gamma=g,grid_uncovered=u,exact_cover=ok,strict_dimension=m,certificate=dict(n=n,disproves_up_to=m,speed_family=f'{p}-smooth',max_v=max(v),v=v,s_num=[q.numerator for q in srat],s_den=[q.denominator for q in srat],delta_num=r.numerator,delta_den=r.denominator,inv_delta=float(1/r),num_intervals=len(ivs)))
    return result
if __name__=='__main__':
 tasks=[]
 for n,p,src,mode in [(43,11,41,'hybrid'),(43,11,40,'warm'),(43,11,39,'jitter'),(43,13,41,'hybrid'),(43,7,38,'hybrid'),(43,11,41,'cold_repo'),(41,11,41,'warm'),(42,11,41,'hybrid'),(44,11,41,'hybrid'),(44,13,41,'warm'),(45,11,41,'warm'),(46,13,41,'warm'),(60,13,41,'warm'),(80,13,41,'warm'),(94,13,41,'warm')]:
    tasks.append((n,p,src,260122500+len(tasks),mode))
 with ProcessPoolExecutor(max_workers=4) as pool:
    from concurrent.futures import as_completed
    fs={pool.submit(job,t):t for t in tasks}
    for f in as_completed(fs):
      try:
        a=f.result(); print(a['n'],a['p'],a['source'],a['mode'],a['approx_gamma'],a['strict_dimension'],a['exact_cover'],flush=True)
        with open('attempts.jsonl','a') as o:o.write(json.dumps(a)+'\n')
      except Exception as e: print('ERROR',fs[f],repr(e),flush=True)
