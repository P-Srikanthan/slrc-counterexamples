from exact_polish import *
import os
C=[]
for l in open(here/'extend_results.jsonl'):
 a=json.loads(l)
 if a['seed'] < 260164004:continue
 for x in a['iterations']:
  c=x['certificate'];g=x['approx_gamma']
  if g<1/(c['n']+1)+3e-7:C.append((c,g,a['seed']))
print('extension seeds',len(C),flush=True)
with ProcessPoolExecutor(max_workers=3) as ex:
 fs={ex.submit(job,*a,260168000+i):a[2] for i,a in enumerate(C)}
 for f in as_completed(fs):
  try:
   a=f.result();print(a['n'],a['source_seed'],a['unique_chains'],a['threshold_screen'],flush=True)
   with open(here/'extend_exact_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
  except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
