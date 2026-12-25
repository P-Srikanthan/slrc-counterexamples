import sys,json,math,time,subprocess,os
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
root=Path(__file__).resolve().parent.parent;HERE=root/'run3'
sys.path.insert(0,str(root/'run/solver_src'))
from exact_verifier import check_cover_exact,exact_gamma
from slp_polish import slp_polish_worker,exact_peaks_fast
from smooth_speeds import smooth_vector
S=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02.json'))
P=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0110IST_01.json'))
def parse(c):return list(c['v']),np.array([float(F(a,b)) for a,b in zip(c['s_num'],c['s_den'])])
def cert(v,s,g,label):
    n=len(v);sr=[F(round(float(a)*10**9),10**9)%1 for a in s];r=F(math.ceil((g+2e-9)*10**9),10**9)
    ok,ivs,_=check_cover_exact(v,sr,r)
    # test strict target if approx near; choose tighter bound if possible
    target=F(1,n+1)-F(1,10**10)
    if g<float(target)+1e-7 and target<r:
        b,j,_=check_cover_exact(v,sr,target)
        if b:r=target;ok=b;ivs=j
    m=math.ceil(1/r)-2 if ok else n-1
    return dict(n=n,disproves_up_to=m,v=v,s_num=[a.numerator for a in sr],s_den=[a.denominator for a in sr],delta_num=r.numerator,delta_den=r.denominator,speed_family=label,max_v=max(v),num_intervals=len(ivs),exact_cover=ok)
def read_external():
    out=[]
    for x in json.load(open(HERE/'external_81_84.json')):
        n=x['n'];v=x['speeds'];ss=[F(a,x['shift_den']) for a in x['shift_num']];r=F(x['gamma']);t=F(x['time'])
        assert len(set(v))==len(v)==len(ss)==n and min(v)>0 and r<F(1,n+1)
        ok,ivs,_=check_cover_exact(v,ss,r);val=min(min(z,1-z) for z in [(a+b*t)%1 for a,b in zip(ss,v)]);assert ok and val==r
        out.append(dict(n=n,disproves_up_to=math.ceil(1/r)-2,v=v,s_num=[a.numerator for a in ss],s_den=[a.denominator for a in ss],delta_num=r.numerator,delta_den=r.denominator,exact_gamma_witness_t=str(t),num_intervals=len(ivs),speed_family='external-Cinna-Davis',max_v=max(v),source_url='https://github.com/1337isnot1337/solved-conjectures/blob/main/results/shifted-lonely-runner-counterexamples/new-covers.json',attribution='Cinna Davis research collection; previously reported external certificate, not new search result'))
    return out
ext=read_external()
base=json.load(open(root/'run/rebuild/data/certificates_18_to_41.json'))
n63,n64=S['new_certificates'];near65=S['n65_near_miss']
structure={x['n']:x for x in P['methods']['truncated_pol_public_rules_search']['best']}
best43=next(x for x in S['best_exact_gamma_diagnostics'] if x['n']==43)
base41=P['n41_seed_improvement']['certificate']
def resized(c,n,rng,mode):
    v,z=parse(c);old=len(v);d=dict(zip(v,z))
    # use structured family and rank removals by unique coverage at target on grid
    if n<old:
        t=(np.arange(8192)+.5)/8192;dd=np.abs((np.array(v)[:,None]*t+z[:,None]+.5)%1-.5)<=1/(n+1)
        counts=dd.sum(axis=0)
        while len(v)>n:
            w=(dd&(counts==1)).sum(axis=1)
            if mode=='randomdrop':w=w+rng.random(len(v))*max(1,np.median(w))
            idx=int(np.argmin(w));counts-=dd[idx];dd=np.delete(dd,idx,axis=0);v.pop(idx)
        z=np.array([d[x] for x in v])
    elif n>old:
        for _ in range(n-old):
            if mode=='evenappend':options=[x for x in range(2,2*n+5,2) if x not in v and x>=2*old-4]
            else:options=[x for x in smooth_vector(n+22,13) if x not in v]
            if not options:options=[x for x in range(1,4*n+1) if x not in v]
            vi=int(options[0] if mode=='evenappend' else rng.choice(options));v.append(vi);z=np.append(z,0. if mode=='evenappend' else rng.random())
    return v,z
def critical(v,z,r,limit=180):
    g,p=exact_peaks_fast(np.array(v,dtype=float),z)
    # Only use real computed peaks; near-active points carry high weight.
    t=[t%1 for h,i,j,t in p if h>r-3e-4][:limit]
    return g,t
def run_stage(v,z,n,seed,stage,r,ts_extra,steps,T0,T1,swapP,menu_mode):
    G=8192 if stage==0 else 16384;Q=262144;W=int(math.floor(r*Q));off=((seed+stage*13)%997+.5)/997
    grid=(np.arange(G)+off)/G;extra=np.array(ts_extra,dtype=float)
    if len(extra)>0:
        ts=np.r_[grid,extra];w=np.r_[np.ones(G,dtype=int),np.full(len(extra),3,dtype=int)]
    else:ts=grid;w=np.ones(G,dtype=int)
    if menu_mode=='smooth':menu=sorted(set(smooth_vector(n+44,13)+v+[a for a in range(1,3*n+1)]))
    elif menu_mode=='structured':menu=sorted(set(v+list(range(1,2*n+7))+[k*a for a in range(max(1,n-3),n+5) for k in (2,3,4,5,6,7,8)]))
    else:menu=sorted(set(v+list(range(1,4*n+1))))
    qp=[int(round(float(a)*Q))%Q for a in z]
    hdr=f'{n} {len(ts)} {len(menu)} {Q} {W} {steps} {seed+stage*1000003} {T0} {T1} {swapP}\n'
    inp=hdr+' '.join(map(str,v))+'\n'+' '.join(map(str,qp))+'\n'+' '.join(map(str,menu))+'\n'+'\n'.join(f'{a:.17g} {b}' for a,b in zip(ts,w))+'\n'
    p=subprocess.run([str(HERE/'anneal')],input=inp,text=True,capture_output=True,check=True)
    lines=p.stdout.strip().splitlines();stats=list(map(int,lines[0].split()));vv=list(map(int,lines[1].split()));zz=np.array(list(map(int,lines[2].split())))/Q
    return vv,zz,stats,len(ts),len(menu)
def task(t):
    n,c,mode,seed,margin,swapP,menu_mode,steps,stages=t;rng=np.random.default_rng(seed);v,z=resized(c,n,rng,mode)
    r=1/(n+1+margin);pool=[];logs=[];bestg=1.;best=None
    g0,t0=critical(v,z,r);pool+=t0
    for stage in range(stages):
        start=time.monotonic()
        # Preserve incumbent; numerical annealing can worsen exact maxima.
        vv,zz,stats,N,K=run_stage(v,z,n,seed,stage,r,pool[-600:],steps,5 if stage==0 else 2.5,.18,swapP,menu_mode)
        g1,z1=slp_polish_worker((vv,zz,30));_,crit=critical(vv,z1,r,180);pool+=crit
        certificate=cert(vv,z1,g1,'adaptive-heat-bath-SLP')
        logs.append(dict(stage=stage,sampled_points=N,menu_size=K,initial_weighted_uncovered=stats[0],best_weighted_uncovered=stats[1],best_step=stats[2],phase_option_sweeps=stats[3],accepted_speed_swaps=stats[4],approx_gamma=g1,elapsed_seconds=round(time.monotonic()-start,3),certificate=certificate))
        if g1<bestg:bestg=g1;best=(vv,z1.copy(),certificate)
        # restart from best numerical gamma at each refinement; critical points retained.
        v,z=best[0],best[1].copy()
        if certificate['exact_cover'] and certificate['disproves_up_to']>=n:break
    return dict(n=n,source_n=c['n'],source_family=c.get('speed_family'),seed=seed,mode=mode,margin=margin,swap_probability=swapP,menu=menu_mode,initial_approx_gamma=g0,stages=logs,approx_gamma=bestg,certificate=best[2],exact_cover=best[2]['exact_cover'],strict_dimension=best[2]['disproves_up_to'])
if __name__=='__main__':
    json.dump(ext,open(HERE/'external_verified.json','w'),indent=2)
    specs=[];seed=260127000
    def add(n,c,mode,margin,swapP,menu,steps=4500,stages=2):
        global seed;specs.append((n,c,mode,seed,margin,swapP,menu,steps,stages));seed+=1
    for i in range(6):add(43,best43 if i<4 else base41,'same' if i<4 else 'smoothappend',[.02,.1,.25][i%3],[.015,.04,.08][i%3],'smooth',6000,3)
    for i in range(6):add(65,near65 if i<4 else n64,'same' if i<4 else 'evenappend',[.008,.035,.15][i%3],[.005,.02,.05][i%3],'structured',5500,3)
    for n in range(58,63):add(n,n63,'randomdrop',.035,.025,'structured',5000,2)
    for n in range(68,79):
        c=n64 if n<72 else ext[0]
        add(n,c,'evenappend' if n<72 else 'randomdrop',.025,.02,'structured',5000,2)
    for n in range(85,95):add(n,ext[1],'evenappend',.025,.018,'structured',5000,2)
    for n in [58,60,62,68,72,76,85,90,94]:add(n,structure[n],'same',.03,.02,'structured',4000,2)
    print('tasks',len(specs),flush=True)
    with ProcessPoolExecutor(max_workers=4) as p:
        fs={p.submit(task,x):x[0:4:3] for x in specs}
        for f in as_completed(fs):
            try:
                x=f.result();print(x['n'],x['seed'],x['source_n'],x['approx_gamma'],x['strict_dimension'],x['exact_cover'],flush=True)
                with open(HERE/'anneal_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
