import json,sys
from pathlib import Path
from fractions import Fraction as F
from checker import *
root=Path(__file__).parent.parent
sys.path.insert(0,str(root/'validator/src'))
from exact_verifier import check_cover_exact
x=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02.json'))
for c in x['new_certificates']+[x['n65_near_miss']]+x['best_exact_gamma_diagnostics']:
 n,v,s,r=parse(c);a=examine(c,proof=True);t=F(c['exact_gamma_witness_t']);d=distance(v,s,t)
 assert 0<=t<=1 and d==r and a['coverage']['covered']
 assert check_cover_exact(v,s,r)[0]
 print('n',n,'gamma',r,'margin',a['strict_margin'],'point',t,'point distance',d,'intervals',a['coverage']['interval_count'],'chain',len(a['coverage']['independent_cover_chain']),'endpoint',a['coverage']['endpoint_distances'],'status',a['status'],flush=True)
 if not a['strict_bound']:
    print('threshold',union(v,s,F(1,n+1)),flush=True)
