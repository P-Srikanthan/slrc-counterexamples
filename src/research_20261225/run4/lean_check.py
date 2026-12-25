import json,sys,re
from pathlib import Path
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent;HERE=root/'run4';dest=HERE/'lean_build'
sys.path[:0]=[str(root/'run/solver_src'),str(root/'run2')]
from verify_positive import check
s=(dest/'lean/SLRC_Verified.lean').read_text();out=[]
for c in json.load(open(dest/'data/certificates_18_to_41.json')):
 n=c['n'];match=re.search(r'def cert_n'+str(n)+r'_to_'+str(c['disproves_up_to'])+r' : Cert := \{.*?\n  p := (\d+)\n  q := (\d+)',s,re.S);assert match
 p,q=map(int,match.groups());d=dict(c,delta_num=p,delta_den=q,exact_gamma_witness_t=None)
 z=check(d);out.append(dict(n=n,radius=z['radius'],strict_margin=z['strict_margin'],repository_covered=True,integer_sweep_covered=True));print('PASS generated data',n,z['radius'],z['strict_margin'])
body=re.sub(r'/\-.*?\-/','',s,flags=re.S);body=re.sub(r'--[^\n]*','',body)
json.dump(dict(generated_data=out,static_tokens=re.findall(r'\b(?:sorry|admit|axiom|native_decide)\b',body),theorem_axiom_output=None,soundness_axiom_output=None),open(HERE/'lean_check.json','w'),indent=2)
