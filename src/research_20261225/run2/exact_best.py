from replace_exact import *
from exact_verifier import exact_gamma
from slp_polish import exact_peaks_fast
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor,as_completed
def exact(c):
 v,s=parse(c);g,t=exact_gamma(v,s);ok,ivs,_=check_cover_exact(v,s,g)
 dist=min(min((a+b*t)%1,1-(a+b*t)%1) for b,a in zip(v,s))
 assert ok and dist==g
 c=c.copy();c.update(delta_num=g.numerator,delta_den=g.denominator,disproves_up_to=math.ceil(1/g)-2,num_intervals=len(ivs),exact_gamma_witness_t=str(t),exact_gamma_diagnostic=str(g))
 return c
if __name__=='__main__':
    allr=[]
    for f in ['polish_results.jsonl','add_results.jsonl','chain_results.jsonl','chain64_results.jsonl']:
      p=root/'run2'/f
      if p.exists(): allr += [json.loads(l) for l in p.read_text().splitlines()]
    best=[]
    for n in [43,64,65]:
      r=[x for x in allr if x['n']==n]
      if r:best.append(min(r,key=lambda x:x['approx_gamma'])['certificate'])
    with ProcessPoolExecutor(max_workers=3) as p:
      fs={p.submit(exact,c):c['n'] for c in best}
      out=[]
      for f in as_completed(fs):
       try:
        c=f.result();out.append(c);print(c['n'],c['exact_gamma_diagnostic'],c['disproves_up_to'],c['exact_gamma_witness_t'],flush=True)
       except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
    (root/'run2/exact_best.json').write_text(json.dumps(out,indent=2))
