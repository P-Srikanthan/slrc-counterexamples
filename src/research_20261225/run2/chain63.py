from greedy_add import *
from replace_exact import exact_gaps,exact_phase
from slp_polish import slp_polish_worker
from exact_verifier import exact_gamma
import itertools
cs=json.load(open(root/'run2/tight63.json'))
best=min(cs,key=lambda c:F(c['delta_num'],c['delta_den']))
def targeted(c,n,maxv=2048):
    v,s=parse(c);r=F(1,n+1)-F(1,10**9);g=exact_gaps(v,s,r)
    out=[]
    for vi in range(1,maxv+1):
        if vi in v:continue
        p=exact_phase(g,vi,r)
        if p is None:continue
        vv=v+[vi];ss=s+[p];ok,ivs,_=check_cover_exact(vv,ss,r)
        if ok:
            out.append(dict(n=n,disproves_up_to=math.ceil(1/r)-2,v=vv,s_num=[a.numerator for a in ss],s_den=[a.denominator for a in ss],delta_num=r.numerator,delta_den=r.denominator,speed_family='strict-phase-insertion-from-63',max_v=max(vv),num_intervals=len(ivs),added_speed=vi,added_shift=str(p)))
    print('targeted exact insertion',n,'gap_count',len(g),'certs',len(out),flush=True)
    return out
if __name__=='__main__':
    direct=targeted(best,64)
    allout=direct.copy()
    json.dump(allout,open(root/'run2/chain_strict.json','w'),indent=2)
    seeds=[best,cs[0]]
    out=[]
    with ProcessPoolExecutor(max_workers=2) as p:
        fs={p.submit(first_job,260126200+20*i,c):i for i,c in enumerate(seeds)}
        for f in as_completed(fs):
            try:
                for x in f.result():
                    out.append(x);print('SLP',x['n'],x['seed'],x['meta']['added'],x['approx_gamma'],x['strict_dimension'],flush=True)
                    with open(root/'run2/chain_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
                    if x['exact_cover'] and x['strict_dimension']>=x['n']:allout.append(x['certificate'])
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
    b64=min([x['certificate'] for x in out]+direct,key=lambda c:F(c['delta_num'],c['delta_den']))
    allout+=targeted(b64,65)
    json.dump(allout,open(root/'run2/chain_strict.json','w'),indent=2)
