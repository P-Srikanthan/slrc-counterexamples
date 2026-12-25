"""Exact one-added-runner completion for every newly obtained equality seed and
all distinct previously validated strict donors adjacent to unresolved dimensions.
Every possible speed up to the longest-gap necessary bound (or explicit 10k cap)."""
from one_free import *
from hashlib import sha256
def phase_id(c):
 return sha256(json.dumps([c['n'],sorted((w,str(F(a,b)%1)) for w,a,b in zip(c['v'],c['s_num'],c['s_den']))],separators=(',',':')).encode()).hexdigest()
def job(c,seed):
 n=c['n']+1;v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];tau=F(1,n+1);rng=random.Random(seed)
 cap=10000;rows=[];results=[];seen=set()
 # Strict then two relaxations around target. First radius has exact all-speed coverage test.
 for r in [tau-F(1,10**10),tau+F(1,10000),tau+F(4,10000)]:
  L,R,iv=integer_intervals(v,s,r);G=gaps(iv,L,-1);bound=2*R//(G[0][1]-G[0][0]) if G else cap+1;tested=0;hits=[]
  for w in range(1,min(bound,cap)+1):
   if w in v:continue
   tested+=1;A=arc_intersect(G,L,R,w)
   if A:
    a,b=max(A,key=lambda x:x[1]-x[0]);z=F(a+b,2*L)%1;hits.append((F(b-a,L),w,z))
  rows.append(dict(radius=str(r),gap_count=len(G),max_necessary_speed_bound=bound,cap_truncated=bound>cap,speed_tests=tested,feasible_speed_options=len(hits),feasible_speeds=[w for _,w,z in hits]))
  for width,w,z in sorted(hits,reverse=True)[:8]:
   if (w,z) in seen:continue
   seen.add((w,z));vv=v+[w];ss=s+[z];cc=raw(vv,ss,r,'frozen-exact-added-runner');assert cc['exact_cover']
   row=dict(added_speed=w,added_shift=str(z),certificate=cc)
   if r>=tau:
    g,zz=slp_polish_worker((vv,np.array(list(map(float,ss))),50));p=cert(vv,zz,g,'frozen-exact-added-runner-SLP');row.update(polished_certificate=p,approx_gamma=g,threshold_screen=screen(p))
   results.append(row)
 return dict(n=n,source_n=n-1,seed=seed,source_certificate=c,stats=rows,results=results)
if __name__=='__main__':
 remaining=set(V['remaining_target_dimensions']);C=P['exact_equality_witnesses']+[x['raw'] for x in V['audit_records'] if x['status']=='PASS-exact']
 d={phase_id(c):c for c in C if c['n']+1 in remaining};jobs=[(c,260174000+i) for i,c in enumerate(d.values())];print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=3) as p:
  fs={p.submit(job,*x):x[1] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],[(x['speed_tests'],x['feasible_speed_options']) for x in a['stats']],len(a['results']),flush=True)
    with open(here/'frozen_extend_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
