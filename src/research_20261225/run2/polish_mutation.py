"""Gap-sweep guided speed replacements and phase perturbation; numerical SLP followed by rational cover."""
import sys,math,json,time
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from replace_exact import root,prior,structure,polish,smooth,parse,float_intervals,float_gaps
from slp_polish import slp_polish_worker,exact_peaks_fast
from exact_verifier import check_cover_exact
def best_candidates(n,c,top=5):
    v,s=parse(c);r=1/(n+1);a,b=float_intervals(v,s,r);best=[]
    for drop in range(n):
        lo,hi=float_gaps(a,b,drop);cand=np.array([x for x in range(1,max(256,4*n)+1) if x not in v])
        if not len(lo):continue
        ix=np.argmax(hi-lo);center=-(hi[ix]+lo[ix])*cand/2
        mid=-(lo[:,None]+hi[:,None])*cand[None,:]/2;shift=np.rint(center[None,:]-mid)
        L=np.max(-r-lo[:,None]*cand[None,:]+shift,axis=0);R=np.min(r-hi[:,None]*cand[None,:]+shift,axis=0)
        slack=R-L
        for ix in np.argsort(-slack)[:min(top,len(cand))]:
            best.append((float(slack[ix]),drop,int(cand[ix]),float((L[ix]+R[ix])/2)%1))
    return sorted(best,reverse=True)[:top]
def exact_result(n,seed,mode,v,z,g,meta):
    s=[F(round(float(a)*10**9),10**9)%1 for a in z]
    r=F(math.ceil((g+2e-9)*10**9),10**9)
    # Check target directly when float diagnostic is within 1e-7 of it.
    target=F(1,n+1)-F(1,10**10)
    if g<float(target)+1e-7:
        ok,ivs,_=check_cover_exact(v,s,target)
        if ok:r=target
    ok,ivs,_=check_cover_exact(v,s,r)
    m=math.ceil(1/r)-2 if ok else n-1
    return dict(n=n,seed=seed,mode=mode,approx_gamma=g,exact_cover=ok,strict_dimension=m,meta=meta,certificate=dict(n=n,disproves_up_to=m,speed_family='gap-guided-'+mode,max_v=max(v),v=v,s_num=[q.numerator for q in s],s_den=[q.denominator for q in s],delta_num=r.numerator,delta_den=r.denominator,num_intervals=len(ivs)))
def work(t):
    n,c,mode,seed,details=t;rng=np.random.default_rng(seed);v,s=parse(c);z=np.array([float(x) for x in s]);meta={}
    if mode=='replacement':
        slack,drop,add,phase=details
        meta=dict(removed=v[drop],added=add,approx_phase_arc_slack=slack,initial_phase=phase);v=v.copy();v[drop]=add;z[drop]=phase
    elif mode=='jitter':
        scale=details;z=np.mod(z+rng.normal(0,scale,len(z)),1);meta={'jitter_std':scale}
    elif mode=='active-jitter':
        g,p=exact_peaks_fast(np.array(v,dtype=float),z)
        ids=sorted({i for h,i,j,t in p if h>g-0.0002}|{j for h,i,j,t in p if h>g-0.0002})
        z[ids]=np.mod(z[ids]+rng.normal(0,details,len(ids)),1);meta={'jitter_std':details,'active_count':len(ids)}
    g,z=slp_polish_worker((v,z,28))
    return exact_result(n,seed,mode,v,z,g,meta)
if __name__=='__main__':
    tasks=[];seed=260125900
    best43=min((x for x in smooth if x['n']==43),key=lambda x:F(x['delta_num'],x['delta_den']))
    for n,c in [(43,best43)]+[(n,structure[n]) for n in [43,47,49,51,53,60,70,80,90,93,94]]:
        for q in best_candidates(n,c,top=2):
            tasks.append((n,c,'replacement',seed,q));seed+=1
        # At structural boundary, randomly break ties and train on full local peaks.
        for mode,scale in [('jitter',.0006),('active-jitter',.0025)]:
            tasks.append((n,c,mode,seed,scale));seed+=1
    for k in range(12):
        tasks.append((43,best43,'active-jitter',seed,[.001,.003,.008,.015][k%4]));seed+=1
    print('tasks',len(tasks),flush=True)
    with ProcessPoolExecutor(max_workers=4) as p:
        fs={p.submit(work,t):t[0:1]+t[2:4] for t in tasks}
        for f in as_completed(fs):
            try:
                x=f.result();print(x['n'],x['mode'],x['seed'],x['approx_gamma'],x['strict_dimension'],x['exact_cover'],flush=True)
                with open(root/'run2/polish_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e: print('ERROR',fs[f],repr(e),flush=True)
