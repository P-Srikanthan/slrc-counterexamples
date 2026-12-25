from greedy_add import *
from slp_polish import slp_polish_worker
from exact_verifier import exact_gamma
from polish_mutation import work
from replace_exact import exact_phase,exact_gaps
from concurrent.futures import ProcessPoolExecutor,as_completed
b64=min(json.load(open(root/'run2/chain_strict.json')),key=lambda c:F(c['delta_num'],c['delta_den']))
def phase_coordinate(c,seed):
    n,v,s=c['n'],*parse(c)
    v=list(v);s=list(s);rng=np.random.default_rng(seed)
    r=F(c['delta_num'],c['delta_den'])
    best=r
    for sweep in range(2):
        for ix in rng.permutation(len(v)):
            i=int(ix);vv=v[:i]+v[i+1:];ss=s[:i]+s[i+1:]
            # Fixed-others exact optimized shift, approximate binary search via float gap geometry but exact final.
            lo=F(1,n+2);hi=r;ph=s[i]
            for _ in range(12):
                mid=(lo+hi)/2
                p=exact_phase(exact_gaps(vv,ss,mid),v[i],mid)
                if p is None:lo=mid
                else:hi=mid;ph=p
            if hi<r:
                p=F(round(ph*10**10),10**10);sr=s[:];sr[i]=p;rr=hi+F(1,10**10)
                ok,_,_=check_cover_exact(v,sr,rr)
                if ok:s=sr;r=rr
        print('coordinate sweep',n,seed,sweep,str(r),flush=True)
    g,z=slp_polish_worker((v,np.array([float(a) for a in s]),45))
    return exact_result(n,seed,'exact-coordinate-then-SLP',v,z,g,{})
if __name__=='__main__':
    tasks=[(65,b64)] # actual add search on fixed b64
    with ProcessPoolExecutor(max_workers=4) as p:
        fs={p.submit(first_job,260126300,b64):'add',p.submit(phase_coordinate,b64,260126320):'coordinate'}
        for i,scale in enumerate([.00005,.00015,.0004,.0008,.0015,.003]):
            fs[p.submit(work,(64,b64,'active-jitter',260126330+i,scale))]='jitter'
        for f in as_completed(fs):
            try:
                result=f.result();result=result if isinstance(result,list) else [result]
                for x in result:
                    print('result',x['n'],x['seed'],x['approx_gamma'],x['strict_dimension'],flush=True)
                    with open(root/'run2/chain64_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
