from seed_driver import *
if __name__=='__main__':
 ext={c['n']:c for c in json.load(open(HERE/'mv2_verified.json'))}
 jobs=[(n,ext[m],260134000+i,.008,0) for i,(n,m) in enumerate((n,m) for n in range(85,89) for m in [82,83])]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as ex:
  fs={ex.submit(runseed,j):j for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a[0]['n'],a[0]['source_n'],a[0]['seed'],[x['approx_gamma'] for x in a],flush=True)
    with open(HERE/'mv2_seed_results.jsonl','a') as o:
     for x in a:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',repr(e),flush=True)
