"""Focused local set-cover search over exact exhaustive atom signatures (not a sampled grid).
A zero uncovered row result is sufficient for full rational cover, still checked by repo."""
from atom_cover import *
from gap_opt import Loss,normalize
from driver import cert,slp_polish_worker,exact_peaks_fast
import subprocess
def job(n,seed,mode):
 r=F(1,n+1)-F(1,10**9);opts=menu(n,mode,seed);rows,info=masks(opts,r);out=dict(n=n,seed=seed,mode=mode,radius=str(r),option_count=len(opts),atom_summary=info)
 if rows is None:return out
 rows2,cmp=reduce_rows(rows);base=norm(eq.get(n,best[n]),min(eq.get(n,best[n])['v']));ids={x:i for i,x in enumerate(opts)};start=[ids[w,z] for w,z in base.items()];assert len(start)==n
 inp=f'{n} {len(opts)} {len(rows2)} 3500 {seed}\n'+' '.join(str(w) for w,z in opts)+'\n'+' '.join(map(str,start))+'\n'+'\n'.join(str(m.bit_count())+' '+' '.join(map(str,indices(m))) for m in rows2)+'\n'
 ans=subprocess.run([str(here/'atom_walk')],input=inp,text=True,capture_output=True,check=True);a,b=ans.stdout.splitlines();stats=list(map(int,a.split()));ix=list(map(int,b.split()));assert len(ix)==n
 selected=sum(1<<i for i in ix);actual=sum(not (m&selected) for m in rows2);assert actual==stats[1]
 v=[opts[i][0] for i in ix];s=[opts[i][1] for i in ix];assert len(v)==len(set(v))==n
 ok,iv,_=check_cover_exact(v,s,r);assert ok==(actual==0)
 pre=dict(n=n,v=v,s_num=[x.numerator for x in s],s_den=[x.denominator for x in s],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=math.ceil(1/r)-2 if ok else n-1,max_v=max(v),num_intervals=len(iv),speed_family='exact-atom-tabuwalk-raw',exact_cover=ok)
 out.update(reduced_rows=len(rows2),stats=stats,raw_certificate=pre,menu=[[w,str(z)] for w,z in opts],selected_indices=ix,uncovered_reduced_rows=actual,uncovered_full_signature_rows=sum(not (m&selected) for m in rows))
 if ok:out['certificate']=pre;out['approx_gamma']=float(r)
 else:
  z=np.array(list(map(float,s)));g,ss=slp_polish_worker((v,z,50));out['certificate']=cert(v,ss,g,'exact-atom-tabuwalk-SLP');out['approx_gamma']=g
 return out
if __name__=='__main__':
 jobs=[(n,260166000+i,0) for i,n in enumerate([58,60,62,68,70,72,75,78,85,88,90,94])]
 with ProcessPoolExecutor(max_workers=3) as p:
  fs={p.submit(job,*x):x for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],a.get('stats'),a.get('approx_gamma'),flush=True)
    with open(here/'atomwalk_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
