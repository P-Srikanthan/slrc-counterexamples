import json,sys,shutil,re
from pathlib import Path
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent;HERE=root/'run4';dest=HERE/'lean_build'
for d in ['src','data','lean']:(dest/d).mkdir(parents=True,exist_ok=True)
for fn in ['exact_verifier.py','gen_lean.py','build_lean.py']:shutil.copy2(root/'validator/src'/fn,dest/'src'/fn)
proof=json.load(open(HERE/'proofs.json'))
cs={}
for x in proof:
 c=x['certificate'];n=c['n']
 if n not in cs or F(c['delta_num'],c['delta_den'])<F(cs[n]['delta_num'],cs[n]['delta_den']):cs[n]=c
json.dump(list(cs.values()),open(dest/'data/certificates_18_to_41.json','w'),indent=2)
