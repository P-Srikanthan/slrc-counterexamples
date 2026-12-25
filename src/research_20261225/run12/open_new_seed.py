from open_exact import *
if __name__=='__main__':
 C=[json.loads(l)['certificate'] for l in open(here/'exact_improvements.jsonl')]
 jobs=[(c,260179000+i,m) for i,(c,m) in enumerate((c,m) for c in C for m in [0,1])]
 with ProcessPoolExecutor(max_workers=2) as p:
  fs={p.submit(job,*x):x[1] for x in jobs}
  for f in as_completed(fs):
   a=f.result();print(a['n'],a['seed'],a['mode'],sum(x['speed_tests'] for x in a['stats']),sum(x['cap_truncated'] for x in a['stats']),len(a['results']),flush=True)
   with open(here/'open_new_seed_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
