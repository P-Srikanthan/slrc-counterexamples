from checker import *
from pathlib import Path
import json
from collections import Counter
root=Path(__file__).parent.parent
p=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0140IST_01.json'));out=[]
for z in p['audit_records']:
 n,v,s,r=parse(z['raw'])
 if not 43<=n<=94 or z['status']!='REJECT' or not z.get('at_conjecture_threshold',{}).get('covered'):continue
 threshold=F(1,n+1);covered=union(v,s,threshold);assert covered['covered'] and sweep(v,s,threshold)
 ok,t=strictly_open_cover(v,s,threshold)
 if not ok:
    d=distance(v,s,t);assert d==threshold and 0<=t<=1
    out.append(dict(id=z['id'],n=n,status='exact threshold equality',threshold=str(threshold),witness_t=str(t),distance=str(d)))
 else:
    for k in range(1,121):
        rr=threshold*(1-F(1,2**k));cv=union(v,s,rr)
        if cv['covered']:
            result=examine(raw(n,v,s,rr));assert result['status']=='PASS-exact'
            out.append(dict(id=z['id'],n=n,status='strict fixed-vector counterexample independently derived',certificate=result));break
    else:out.append(dict(id=z['id'],n=n,status='PENDING'))
print(len(out),Counter(x['status'] for x in out),flush=True)
(Path(__file__).parent/'prior_threshold_review.json').write_text(json.dumps(out,indent=2))
