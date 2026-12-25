from replace_exact import *
from slp_polish import slp_polish_worker
from polish_mutation import exact_result
from concurrent.futures import ProcessPoolExecutor,as_completed
def insertion_menu(c,target_n,limit=1024,top=30):
    v,s=parse(c);r=F(1,target_n+1)-F(1,10**8);g=exact_gaps(v,s,r)
    # Weight uncovered gap midpoint equally and by length. Exact intervals used to locate, float sweep ranks shifts.
    lo=np.array([float(a) for a,b in g]);hi=np.array([float(b) for a,b in g]);mid=(lo+hi)/2
    out=[]
    for vi in range(1,limit+1):
        if vi in v:continue
        # continuous phase where new runner covers entire gap. If too broad, use midpoint only with penalty.
        width=2*float(r)-vi*(hi-lo);good=width>=0
        if not np.any(good):continue
        w=np.ones(len(mid))+.5*(hi-lo)/np.mean(hi-lo)
        l=np.mod(-float(r)-vi*lo[good],1);u=l+width[good];w=w[good]
        # duplicate arcs crossing phase 0 as two intervals then sweep.
        starts=np.r_[l,np.zeros(np.sum(u>1))]
        ends=np.r_[np.minimum(u,1),u[u>1]-1];weights=np.r_[w,w[u>1]]
        pos=np.r_[starts,ends];delta=np.r_[weights,-weights];idx=np.lexsort((-delta,pos));p=pos[idx];val=np.cumsum(delta[idx]);j=int(np.argmax(val));phase=float(p[j]+(p[j+1]-p[j])/2) if j+1<len(p) else float(p[j])
        out.append((float(val[j]),vi,phase%1))
    out.sort(reverse=True)
    return out[:top],len(g)
def worker(spec):
    c,n,seed,score,vi,si=spec;v,s=parse(c);v=v+[vi];s=np.array([float(a) for a in s]+[si]);g,z=slp_polish_worker((v,s,45))
    return exact_result(n,seed,'max-partial-gap-insert',v,z,g,{'added_speed':vi,'initial_phase':si,'gap_cover_score':score})
if __name__=='__main__':
    b64=min(json.load(open(root/'run2/chain_strict.json')),key=lambda c:F(c['delta_num'],c['delta_den']))
    tasks=[];i=0
    for c,n in [(b64,65),(min(json.load(open(root/'run2/tight63.json')),key=lambda c:F(c['delta_num'],c['delta_den'])),64)]:
        menu,count=insertion_menu(c,n,1024,24);print('menu',n,count,menu[:3],flush=True)
        for score,vi,phase in menu:
            tasks.append((c,n,260126400+i,score,vi,phase));i+=1
    with ProcessPoolExecutor(max_workers=4) as p:
        fs={p.submit(worker,t):t[2] for t in tasks}
        for f in as_completed(fs):
            try:
                x=f.result();print(x['n'],x['seed'],x['approx_gamma'],x['strict_dimension'],flush=True)
                with open(root/'run2/partial_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
