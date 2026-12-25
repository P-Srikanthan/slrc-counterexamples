from continuous_driver import *
def runseed(j):
 n,c,seed,margin,mode=j;v,z=parse(c);r=1/(n+1+margin);B=5
 menu=sorted(set(v)|set(range(1,4*n+1))|set(smooth_vector(n+65,13))|{k*(n+1)+a for k in range(2,12) for a in range(-3,4)})
 if mode==1:menu=sorted(set(v)|set(smooth_vector(n+125,13))|{k*(n+1)+a for k in range(2,10) for a in range(-4,5)})
 inp=f'{n} {len(v)} {len(menu)} {B} {2} {seed} {r:.18g}\n'+' '.join(map(str,v))+'\n'+' '.join(map(str,z))+'\n'+' '.join(map(str,menu))+'\n'
 p=subprocess.run([str(HERE/'seed_insert')],input=inp,text=True,capture_output=True,check=True)
 L=p.stdout.splitlines();count,trials,sweeps=map(int,L[0].split());a=[]
 for i in range(count):
  f=float(L[1+i*3]);vv=list(map(int,L[2+i*3].split()));zz=np.array(list(map(float,L[3+i*3].split())))
  g,s=slp_polish_worker((vv,zz,60));cc=cert(vv,s,g,'external-seeded-continuous-gap-beam-SLP')
  a.append(dict(n=n,source_n=c['n'],seed=seed,margin=margin,mode=mode,beam_index=i,phase_options=trials,coordinate_sweeps=sweeps,uncovered_measure=f,approx_gamma=g,certificate=cc))
 return a
if __name__=='__main__':
 ext={c['n']:c for c in json.load(open(HERE/'external_verified.json'))}
 jobs=[]
 for n in range(58,63):
  for m in [56,57]:
   for mode in [0,1]:
    jobs.append((n,ext[m],260132000+len(jobs),.015,mode))
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(runseed,j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a[0]['n'],a[0]['source_n'],a[0]['seed'],[x['approx_gamma'] for x in a],flush=True)
    with open(HERE/'seed_results.jsonl','a') as o:
     for x in a:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f][0],repr(e),flush=True)
