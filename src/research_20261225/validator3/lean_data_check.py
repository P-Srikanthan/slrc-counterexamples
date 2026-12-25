"""Check generated Lean certificate literals without asserting kernel verification."""
import re,json,hashlib
from fractions import Fraction as F
from pathlib import Path
from checker import *
p=Path(__file__).parent/'lean_build/lean/SLRC_Verified.lean';text=p.read_text()
src=json.load(open(Path(__file__).parent.parent/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03.json'))
blocks=re.findall(r'def (cert_n\d+_to_\d+) : Cert := \{(.*?)\n\}',text,re.S)
out=[]
for name,b in blocks:
    i=lambda k:int(re.search(r'^  '+k+r' := (\d+)$',b,re.M).group(1))
    a=lambda k:json.loads(re.search(r'^  '+k+r' := (\[.*\])$',b,re.M).group(1))
    n,m,D,P,Q,L=map(i,('n','m','D','p','q','L'));v=a('v');sn=a('sNum');s=[F(q,D) for q in sn];r=F(P,Q)
    assert n==m==len(v)==len(s) and min(v)>0 and len(set(v))==n and D>0 and Q>0 and L>0 and r<F(1,n+1)
    c=next(c for c in json.load(open(p.parent.parent/'data/certificates_18_to_41.json')) if c['n']==n);_,vv,ss,rr=parse(c);assert v==vv and s==ss and rr<=r
    iv=[tuple(map(int,x)) for x in re.findall(r'⟨(-?\d+), (-?\d+), (\d+), (-?\d+)⟩',b)]
    front=0
    for A,B,j,k in iv:
        assert 0<=j<n and A<=front and A<=B and B>=0
        assert abs(s[j]+v[j]*F(A,L)-k)<=r and abs(s[j]+v[j]*F(B,L)-k)<=r
        front=max(front,B)
    assert front>=L
    z=examine(raw(n,v,s,r));assert z['status']=='PASS-exact'
    out.append(dict(theorem=name+'_valid',n=n,generated_radius=str(r),original_radius=str(rr),literal_intervals=len(iv),all_interval_literals_checked=True,coverage=z['coverage'],strict_margin=z['strict_margin']))
body=re.sub(r'/\-.*?\-/', '',text,flags=re.S);body=re.sub(r'--[^\n]*','',body)
result=dict(sha256=hashlib.sha256(text.encode()).hexdigest(),same_hash_as_solver=hashlib.sha256(text.encode()).hexdigest()==src['lean']['source_sha256'],certificate_data_checks=out,static_admission_tokens=re.findall(r'\b(?:sorry|admit|axiom|native_decide)\b',body),print_axioms_commands=re.findall(r'^#print axioms (.+)$',body,re.M),theorem_axiom_output=None,soundness_axiom_output=None,kernel_verified=False,source_text=text,note='Generated source literal data verified exactly; no Lean runtime. Soundness theorem is rational-time; real-time conclusion uses continuity/periodicity separately.')
print({k:v for k,v in result.items() if k!='source_text'},flush=True)
(Path(__file__).parent/'lean_data.json').write_text(json.dumps(result,indent=2))
