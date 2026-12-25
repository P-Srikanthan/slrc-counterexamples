from fractions import Fraction as F
from math import ceil,floor,lcm
from collections import defaultdict,Counter
from pathlib import Path
import json,hashlib,sys,re,subprocess
ROOT=Path(__file__).parent
SRC=ROOT.parent/'SLRC_SOLVER_CHECKPOINT_20261225T0110IST_01.json'
S=json.loads(SRC.read_text())
sys.path.insert(0,str(ROOT/'src'))
from exact_verifier import check_cover_exact
def sha(b): return hashlib.sha256(b).hexdigest()
def parse(c):
    n=c['n']; v=c['v']; a=c['s_num']; b=c['s_den']; p=c['delta_num']; q=c['delta_den']
    assert type(n)==int and n>0 and len(v)==len(a)==len(b)==n
    assert all(type(x)==int for x in [*v,*a,*b,p,q])
    assert min(v)>0 and len(set(v))==n and min(b)>0 and q>0
    s=[F(x,y)%1 for x,y in zip(a,b)]; r=F(p,q)
    assert 0<=r<=F(1,2)
    return n,v,s,r
def dist(v,s,t):
    return min(min(z,1-z) for z in ((si+vi*t)%1 for vi,si in zip(v,s)))
def union(v,s,r):
    # Derive feasible integers from endpoint inequalities; clip closed intervals.
    iv=[]
    for vi,si in zip(v,s):
        for k in range(ceil(si-r),floor(si+vi+r)+1):
            a=max(F(0),(k-si-r)/vi); b=min(F(1),(k-si+r)/vi)
            assert a<=b
            iv.append((a,b))
    iv.sort()
    end=F(0)
    for a,b in iv:
        if a>end: return False,len(iv),(end,a),(end+a)/2
        end=max(end,b)
        if end==1: return True,len(iv),None,None
    if end<1: return False,len(iv),(end,F(1)),(end+1)/2
    return True,len(iv),None,None
def sweep(v,s,r):
    # Separately enumerate integer-scaled closed intervals using conservative k range.
    D=lcm(r.denominator,*(z.denominator for z in s)); V=lcm(*v); L=D*V
    rad=int(r*D); ev=defaultdict(int); ev[0]=ev[L]=0
    for vi,si in zip(v,s):
        a=int(si*D); f=V//vi
        for k in range(-1,vi+2):
            left=max(0,(k*D-a-rad)*f); right=min(L,(k*D-a+rad)*f)
            if left<=right:
                ev[left]+=1;ev[right]-=1
    ct=0; last=0
    for x,d in sorted(ev.items()):
        if x>last and ct==0: return False
        ct+=d;last=x
    assert ct==0
    return dist(v,s,F(0))<=r and dist(v,s,F(1))<=r
def check(v,s,r,repo=True):
    covered,count,gap,t=union(v,s,r)
    assert covered==sweep(v,s,r)
    z={'covered':covered,'interval_count':count,'integer_sweep_agrees':True,'endpoint_distances':[str(dist(v,s,F(i))) for i in [0,1]]}
    if not covered:
        val=dist(v,s,t); assert val>r
        z.update(first_open_gap=list(map(str,gap)),witness_t=str(t),distance_at_witness=str(val))
    else: assert all(dist(v,s,F(i))<=r for i in [0,1])
    if repo:
        other,_,wt=check_cover_exact(v,s,r)
        assert other==covered
        z['repository_verifier_agrees']=True
        if wt is not None: z['repository_failure_witness_is_strict']=dist(v,s,wt)>r
    return z
def raw(n,v,s,r):
    return dict(n=n,v=v,s_num=[z.numerator for z in s],s_den=[z.denominator for z in s],delta_num=r.numerator,delta_den=r.denominator)
records={}
def audit(c,source):
    n,v,s,r=parse(c)
    pairs=sorted(zip(v,s)); ident=sha(json.dumps([n,[(a,str(b)) for a,b in pairs],str(r)],separators=(',',':')).encode())
    if ident in records:
        records[ident]['sources'].append(source);return records[ident]
    threshold=F(1,n+1); cover=check(v,s,r); strict=r<threshold
    z=dict(id=ident,sources=[source],raw=raw(n,v,s,r),strict_margin=str(threshold-r),strict_bound=strict,coverage=cover,status='PASS-exact' if strict and cover['covered'] else 'REJECT')
    if 'disproves_up_to' in c and c['disproves_up_to']<n:z['metadata_warning']='disproves_up_to below vector length: invalid as chain claim, no lower dimension inferred'
    if z['status']=='REJECT':
        z['at_conjecture_threshold']=check(v,s,threshold)
        z['rejection_reason']='no closed cover at supplied radius' if not cover['covered'] else 'radius not strictly below conjecture threshold'
    records[ident]=z;return z
base=json.loads((ROOT/'data/certificates_18_to_41.json').read_text())
base_out=[]
for c in base:
    n,v,s,r=parse(c)
    for m in range(n,c['disproves_up_to']+1):
        w=v[:]; u=s[:]
        for _ in range(m-n): w.append(max(w)+1);u.append(F(0))
        z=audit(raw(m,w,u,r),f'baseline n={n} expanded to {m}')
        assert z['status']=='PASS-exact'
        base_out.append(dict(n=m,parent=n,added_speeds=w[n:],added_shifts=list(map(str,u[n:])),id=z['id'],margin=z['strict_margin']))
for c in S['baseline_explicit_chained_witnesses']:
    z=audit(c,'solver explicit chain n='+str(c['n']))
    assert z['status']=='PASS-exact'
    assert z['id']==next(b['id'] for b in base_out if b['n']==c['n'])
print('baseline',len(base),len(base_out),flush=True)
groups=defaultdict(list)
for name in ['smooth_search','speed_swap_search','structural_polish']:
    for i,e in enumerate(S['methods'][name]):
        z=audit(e['certificate'],f'{name}[{i}]'); groups[name].append(z['id'])
best={}
for i,c in enumerate(S['methods']['truncated_pol_public_rules_search']['best']):
    z=audit(c,f'truncated_pol_public_rules_search.best[{i}]');best[c['n']]=c;groups['structural_strict'].append(z['id'])
equal=[]
for e in S['methods']['structural_exact_equality']:
    n,v,s,_=parse(best[e['n']]);r=F(e['delta']);t=F(e['equality_witness'])
    assert r==F(1,n+1) and 0<=t<=1
    cov=check(v,s,r);val=dist(v,s,t)
    assert cov['covered'] and val==r
    equal.append(dict(n=n,strict_status='REJECT',gamma=str(r),witness_t=str(t),distance_at_witness=str(val),coverage=cov,raw=raw(n,v,s,r)))
print('equality',len(equal),flush=True)
diag=[]
for key,rs,ts in [('best_target_n43','438331/18750000','12491141/18750000'),('n41_seed_improvement','14717349/620000000','136338519/620000000')]:
    c=S[key]['certificate']; z=audit(c,key);n,v,s,_=parse(c);r=F(rs);t=F(ts);cov=check(v,s,r);val=dist(v,s,t)
    assert cov['covered'] and val==r
    diag.append(dict(name=key,id=z['id'],n=n,exact_gamma=rs,witness_t=ts,point_distance=str(val),coverage=cov,margin=str(F(1,n+1)-r)))
# Baseline gamma is also independently bounded from above and below.
n,v,s,_=parse(base[-1]);r=F('3801/160000');t=F('237889/1440000');cov=check(v,s,r);val=dist(v,s,t)
assert cov['covered'] and val==r
diag.append(dict(name='baseline_n41',n=n,exact_gamma=str(r),witness_t=str(t),point_distance=str(val),coverage=cov))
fixtures=[]
for v,s,r,expected in [([1],[F(0)],F(1,2),True),([1],[F(0)],F(1,4),False),([1,2],[F(0),F(0)],F(1,3),True),([1],[F(1,2)],F(1,4),False),([1],[F(3,2)%1],F(1,2),True),([1],[F(0)],F(0),False)]:
    z=check(v,s,r);assert z['covered']==expected;fixtures.append(dict(raw=raw(len(v),v,s,r),expected=expected,result=z))
for label,c in [('duplicate',raw(2,[1,1],[F(0)]*2,F(1,4))),('negative speed',raw(1,[-1],[F(0)],F(1,4))),('bad denominator',dict(raw(1,[1],[F(0)],F(1,4)),s_den=[0]))]:
    try: parse(c)
    except AssertionError: fixtures.append(dict(label=label,outcome='invalid input rejected'))
    else: raise AssertionError(label)
target=[z for z in records.values() if 43<=z['raw']['n']<=94]
confirmed=sorted({z['raw']['n'] for z in target if z['status']=='PASS-exact'})
counts={g:dict(entries=len(ids),distinct=len(set(ids)),statuses=dict(Counter(records[i]['status'] for i in ids))) for g,ids in groups.items()}
print('counts',counts,'distinct target',len(target),'confirmed',confirmed,'diag',diag,flush=True)
out=dict(schema='SLRC independent validator audit v1',run_id='20261225T0140IST_01',source=S['source'],source_checkpoint={'name':SRC.name,'library_id':'libfile_ecf28622957c8191b30c606e520bada7','sha256':sha(SRC.read_bytes()),'solver_automation_run_id':'60cae23c-faf0-8320-a302-073f8e422fd0'},prior_validator_checkpoints=[],target_dimensions=list(range(43,95)),confirmed_target_dimensions=confirmed,remaining_target_dimensions=[n for n in range(43,95) if n not in confirmed],baseline=base_out,baseline_repo_verification_log=(ROOT/'baseline_log.txt').read_text(),counts=counts,deduplicated_target_candidates=len(target),target_status_counts=dict(Counter(z['status'] for z in target)),audit_records=list(records.values()),exact_equalities=equal,exact_gamma_diagnostics=diag,fixtures=fixtures,pending_noncertificate_attempts={'dense_phase_menu_milp':S['methods']['dense_phase_menu_milp'],'restricted_local_affine_milp':S['methods']['restricted_local_affine_milp']},checker_source=Path(__file__).read_text(),notes=['A closed cover at radius r plus strict r<1/(n+1) refutes the conjecture by periodicity, since integer speeds imply period 1.','Repository verifier failure witness can lie on a covered right endpoint; independently computed midpoint used instead.','No inference of lower dimension from a higher-dimensional vector.','No solver search performed.'])
(ROOT/'audit.json').write_text(json.dumps(out,indent=2))
