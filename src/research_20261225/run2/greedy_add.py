"""Minimax continuous phase insertion via gap arc intersection, binary search radius, then repo SLP."""
from replace_exact import *
from slp_polish import slp_polish_worker
from polish_mutation import exact_result
from concurrent.futures import ProcessPoolExecutor,as_completed
base=json.load(open(root/'run/rebuild/data/certificates_18_to_41.json'))
def best_add(v,s,maxv=512,top=5):
    candidates=np.array([i for i in range(1,maxv+1) if i not in v],dtype=int)
    L=np.zeros(len(candidates)); R=np.full(len(candidates),.5)
    phase=np.zeros(len(candidates))
    # Per-speed simultaneous minimax radius bisection. Evaluate varying r by group after each common branch.
    # First global minimum, then rank near-best candidates by narrow common relaxed radius.
    def score(r):
        a,b=float_intervals(v,s,r);lo,hi=float_gaps(a,b,-1)
        if not len(lo):return np.full(len(candidates),2*r),np.zeros(len(candidates))
        ix=np.argmax(hi-lo);center=-(hi[ix]+lo[ix])*candidates/2
        mid=-(lo[:,None]+hi[:,None])*candidates[None,:]/2
        sh=np.rint(center[None,:]-mid)
        left=np.max(-r-lo[:,None]*candidates[None,:]+sh,axis=0)
        right=np.min(r-hi[:,None]*candidates[None,:]+sh,axis=0)
        return right-left,np.mod((right+left)/2,1)
    lo,hi=0.,.06
    for _ in range(27):
        mid=(lo+hi)/2
        sl,_=score(mid)
        if sl.max()>=0:hi=mid
        else:lo=mid
    # At slightly relaxed radii, retain different speeds if available.
    choices={}
    for relax in (1e-8, .00002,.0001,.0003,.001):
        r=hi+relax;sl,ph=score(r)
        for i in np.argsort(-sl):
            if sl[i]<0:break
            if int(candidates[i]) not in choices:
                choices[int(candidates[i])]=(int(candidates[i]),float(ph[i]),r)
            if len(choices)>=top:break
        if len(choices)>=top:break
    return hi,list(choices.values())
def first_job(seed,c):
    v,s=parse(c);n=len(v)+1;g,choices=best_add(v,s,512,8)
    out=[]
    for k,(vi,si,r) in enumerate(choices):
        vv=v+[vi];ss=np.array([float(x) for x in s]+[si])
        g1,z=slp_polish_worker((vv,ss,30))
        out.append(exact_result(n,seed+k,'continuous-minimax-add',vv,z,g1,{'parent_n':n-1,'added':vi,'best_insertion_radius':g,'chosen_radius':r}))
    return out
if __name__=='__main__':
    seed41=prior['n41_seed_improvement']['certificate']
    seed42=min((c for c in smooth if c['n']==42),key=lambda c:F(c['delta_num'],c['delta_den']))
    tasks=[(260126000,seed41),(260126020,base[-1]),(260126040,seed42)]
    # First 42, 43, then extend promising n42 seeds to target.
    out=[]
    with ProcessPoolExecutor(max_workers=3) as p:
        fs={p.submit(first_job,*t):t[0] for t in tasks}
        for f in as_completed(fs):
            try:
                for x in f.result():
                    out.append(x);print(x['n'],x['seed'],x['meta']['added'],x['approx_gamma'],x['exact_cover'],flush=True)
                    with open(root/'run2/add_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
    best42=sorted((x for x in out if x['n']==42),key=lambda x:x['approx_gamma'])[:3]
    with ProcessPoolExecutor(max_workers=3) as p:
        fs={p.submit(first_job,260126100+20*i,x['certificate']):i for i,x in enumerate(best42)}
        for f in as_completed(fs):
            try:
                for x in f.result():
                    print(x['n'],x['seed'],x['meta']['added'],x['approx_gamma'],x['exact_cover'],flush=True)
                    with open(root/'run2/add_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
