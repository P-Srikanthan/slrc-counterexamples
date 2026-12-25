from replace_exact import *
from polish_mutation import best_candidates,work
from concurrent.futures import ProcessPoolExecutor,as_completed
if __name__=='__main__':
    rows=[json.loads(l) for l in open(root/'run2/partial_results.jsonl')]
    eq=[x for x in rows if x['n']==65 and x['approx_gamma']<1/66+1e-8]
    eq=sorted(eq,key=lambda x:x['seed'])[:8]
    tasks=[(65,'partial_'+str(x['seed']),x['certificate']) for x in eq]
    with ProcessPoolExecutor(max_workers=4) as p:
        fs={p.submit(job,t):t[1] for t in tasks}
        for f in as_completed(fs):
            try:
                x=f.result();print(x['n'],x['seed_family'],x['tested_speed_phase_families'],len(x['certificates']),x['closest'],flush=True)
                with open(root/'run2/swap65_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
    polish=[]
    seed=260126500
    for x in eq:
        c=x['certificate']
        for q in best_candidates(65,c,top=2):
            polish.append((65,c,'replacement',seed,q));seed+=1
    with ProcessPoolExecutor(max_workers=4) as p:
        fs={p.submit(work,t):t[3] for t in polish}
        for f in as_completed(fs):
            try:
                x=f.result(); print('polish',x['n'],x['seed'],x['approx_gamma'],x['strict_dimension'],flush=True)
                with open(root/'run2/swap65_polish.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
