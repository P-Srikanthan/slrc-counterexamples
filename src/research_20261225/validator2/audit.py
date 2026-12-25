from pathlib import Path
from checker import *
from collections import Counter,defaultdict
import sys,hashlib,json,re
root=Path(__file__).parent.parent;out=root/'validator2'
src=root/'SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02.json'
rawfile=root/'SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02_CERTIFICATES.json'
previous=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0140IST_01.json'
s=json.loads(src.read_text());prev=json.loads(previous.read_text())
sys.path.insert(0,str(root/'validator/src'))
from exact_verifier import check_cover_exact

def redundant(n,v,sh,r,z):
    ok,_,t=check_cover_exact(v,sh,r)
    z['repository_verifier_agrees']=(ok==z['covered'])
    assert ok==z['covered']
    if t is not None:z['repository_failure_witness_is_strict']=distance(v,sh,t)>r

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
prior={x['id']:x for x in prev['audit_records']}
pending={};aliases=[];source_id_issues=[];point_reports=[];invalid=[];claimed_strict_error=[]
def add(c,source,claim_id=None,claimed_cover=None):
    try:n,v,sh,r=parse(c)
    except Exception as e:
        invalid.append(dict(source=source,reason=str(e),raw=c));return
    ident=id_of(n,v,sh,r)
    if claim_id is not None and ident!=claim_id:source_id_issues.append(dict(source=source,solver_id=claim_id,validator_id=ident))
    if ident not in pending:
        pending[ident]={'c':c,'sources':[],'source_claims':[],'point_times':[]}
    e=pending[ident];e['sources'].append(source)
    e['source_claims'].append(dict(source=source,claimed_coverage=claimed_cover,declared_chain=c.get('disproves_up_to'),max_v_metadata=c.get('max_v')))
    if c.get('exact_gamma_witness_t') is not None:e['point_times'].append((source,c['exact_gamma_witness_t']))
for i,c in enumerate(s['new_certificates']):add(c,f'new_certificates[{i}]',claimed_cover=True)
for i,x in enumerate(s['candidate_certificates']):add(x['certificate'],f'candidate_certificates[{i}]',x['certificate_id'],True)
for name,rows in s['methods'].items():
    for i,x in enumerate(rows):
        if 'certificate' in x:add(x['certificate'],f'methods.{name}[{i}]',claimed_cover=x.get('exact_cover'))
        for j,c in enumerate(x.get('certificates',[])):add(c,f'methods.{name}[{i}].certificates[{j}]',claimed_cover=True)
for name in ['best_exact_gamma_diagnostics','compact_rational_certificates','clean_parameter_archive']:
    for i,c in enumerate(s[name]):add(c,f'{name}[{i}]',claimed_cover=True)
add(s['n65_near_miss'],'n65_near_miss',claimed_cover=True)
for i,c in enumerate(json.loads(rawfile.read_text())):add(c,f'compatible_certificate_file[{i}]',claimed_cover=True)
for name,rows in s['preliminary_solver_exact_proofs'].items():
    for i,x in enumerate(rows):add(x['certificate'],f'preliminary_solver_exact_proofs.{name}[{i}]',claimed_cover=True)
for i,x in enumerate(s['explicit_chains']):add(x['certificate'],f'explicit_chains[{i}]',claimed_cover=True)
print('deduplicated submitted records',len(pending),'aliases',sum(len(e['sources']) for e in pending.values()),flush=True)
# Baseline (read-only source); extend both chains explicitly.
base=json.loads((root/'validator/data/certificates_18_to_41.json').read_text());baseline=[]
for c in base:
    n,v,sh,r=parse(c)
    for m in range(n,c['disproves_up_to']+1):
        vv=v.copy();ss=sh.copy()
        for j in range(m-n):vv.append(max(vv)+1);ss.append(F(0))
        z=examine(raw(m,vv,ss,r));redundant(m,vv,ss,r,z['coverage']);assert z['status']=='PASS-exact'
        baseline.append(dict(n=m,parent=n,added_speeds=vv[n:],added_shifts=list(map(str,ss[n:])),id=z['id'],margin=z['strict_margin'],coverage=z['coverage']))
assert [x['n'] for x in baseline]==list(range(18,42))
print('baseline pass',len(base),len(baseline),flush=True)
new=[];current=[];derived=[];coverage_claim_disagreements=[]
primary_ids={id_of(*parse(c)) for c in s['new_certificates']}
for i,(ident,e) in enumerate(pending.items()):
    c=e['c'];n,v,sh,r=parse(c)
    z=examine(c,proof=ident in primary_ids);redundant(n,v,sh,r,z['coverage'])
    z['sources']=e['sources'];z['source_claims']=e['source_claims'];z['already_audited_in_prior']=ident in prior
    z['max_v']=max(v);z['distinct_positive_integer_speeds']=len(set(v))==n and min(v)>0
    if any(x['max_v_metadata'] is not None and x['max_v_metadata']!=max(v) for x in e['source_claims']):z['metadata_warning']='max_v mismatch'
    if any(x['declared_chain'] is not None and x['declared_chain']<n for x in e['source_claims']):z['metadata_warning']='disproves_up_to below supplied dimension; no lower dimension inferred'
    if any(x['declared_chain'] is not None and x['declared_chain']>n for x in e['source_claims']):z['chain_pending']='no explicit higher-dimensional vector supplied'
    for a in e['source_claims']:
        if a['claimed_coverage'] is not None and a['claimed_coverage']!=z['coverage']['covered']:
            coverage_claim_disagreements.append(dict(id=ident,n=n,source=a['source'],claimed=a['claimed_coverage'],observed=z['coverage']['covered']))
    if any(a['source'].startswith('candidate_certificates[') for a in e['source_claims']) and z['status']!='PASS-exact':claimed_strict_error.append(dict(id=ident,n=n,reason=z['status']))
    # Test the actual configuration at threshold; even non-strict input bound may hide equality or a stronger strict certification.
    if z['status']=='REJECT':
        threshold=F(1,n+1);th=union(v,sh,threshold);assert th['covered']==sweep(v,sh,threshold);th['integer_sweep_agrees']=True;redundant(n,v,sh,threshold,th)
        z['at_conjecture_threshold']=th
        if not z['coverage']['covered']:z['rejection_reason']='gap at supplied radius'
        else:z['rejection_reason']='supplied radius not strictly below threshold'
        if not th['covered']:z['configuration_status']='strict counterexample falsified at conjecture threshold'
        else:
            opened,t=strictly_open_cover(v,sh,threshold)
            if not opened:
                d=distance(v,sh,t);assert d==threshold and 0<=t<=1
                z['configuration_status']='exact threshold equality'
                z['threshold_equality_witness']=str(t)
            else:
                # Fixed raw vector only: verify strict radius by approaching threshold from below.
                for k in range(1,121):
                    rr=threshold*(1-F(1,2**k));cv=union(v,sh,rr)
                    if cv['covered']:
                        dd=examine(raw(n,v,sh,rr));assert dd['status']=='PASS-exact';redundant(n,v,sh,rr,dd['coverage'])
                        dd.update(sources=[f'derived strict bound validating raw vector {ident}'],parent_id=ident)
                        derived.append(dd);z['configuration_status']='strict fixed-vector counterexample independently derived';z['derived_id']=dd['id'];break
                else:z['configuration_status']='PENDING exact strict-radius extraction'
    for source,tstr in e['point_times']:
        t=F(tstr);d=distance(v,sh,t)
        point_reports.append(dict(n=n,id=ident,source=source,t=str(t),distance=str(d),reported_gamma=str(r),exact_gamma_verified=0<=t<=1 and d==r and z['coverage']['covered']))
    if ident in prior:
        assert prior[ident]['status']==z['status']
        aliases.append({'id':ident,'new_sources':z['sources']})
    else:new.append(z)
    current.append(z)
    if (i+1)%25==0:print('processed',i+1,'/',len(pending),Counter(x['status'] for x in current),flush=True)
# Fixtures for seam, contact endpoint, radius=0, and malformed vectors.
fixtures=[]
for vv,ss,rr,result in [([1],[F(0)],F(1,2),True),([1],[F(0)],F(1,4),False),([1,2],[F(0),F(0)],F(1,3),True),([1],[F(1,2)],F(1,4),False),([1],[F(0)],F(0),False)]:
    z=examine(raw(len(vv),vv,ss,rr));assert z['coverage']['covered']==result;fixtures.append({'raw':z['raw'],'coverage':z['coverage'],'expected':result})
for label,c in [('duplicate',raw(2,[1,1],[F(0)]*2,F(1,4))),('negative',raw(1,[-1],[F(0)],F(1,4))),('denominator_zero',dict(raw(1,[1],[F(0)],F(1,4)),s_den=[0])),('wrong_length',dict(raw(1,[1],[F(0)],F(1,4)),n=2))]:
    try:parse(c)
    except ValueError as e:fixtures.append({'fixture':label,'rejected':True,'reason':str(e)})
    else:raise AssertionError(label)
# Current cumulative ledger: retain prior records exactly; append new distinct identities.
records=list(prev['audit_records'])+new
ids={x['id'] for x in records}
for z in derived:
    if z['id'] not in ids:records.append(z);ids.add(z['id'])
target=[x for x in records if 43<=x['raw']['n']<=94]
confirmed=sorted({x['raw']['n'] for x in target if x['status']=='PASS-exact'})
current_target=[x for x in current if 43<=x['raw']['n']<=94]
new_target=[x for x in new if 43<=x['raw']['n']<=94]
claimed_ids={x['certificate_id'] for x in s['candidate_certificates']}
claimed_records=[x for x in current if x['id'] in claimed_ids]
summary=dict(submitted_distinct=len(pending),submitted_aliases=sum(len(e['sources']) for e in pending.values()),already_audited=len(aliases),new_distinct=len(new),current_target_count=len(current_target),current_target_status_counts=dict(Counter(x['status'] for x in current_target)),new_target_count=len(new_target),new_target_status_counts=dict(Counter(x['status'] for x in new_target)),claimed_strict_count=len(claimed_records),claimed_strict_status_counts=dict(Counter(x['status'] for x in claimed_records)),target_configuration_rejections=dict(Counter(x.get('configuration_status') for x in current_target if x['status']=='REJECT')),derived_strict_count=len(derived),confirmed_target_dimensions=confirmed,cumulative_target_records=len(target),cumulative_target_status_counts=dict(Counter(x['status'] for x in target)),invalid_input_count=len(invalid),source_id_issues=len(source_id_issues),coverage_claim_disagreements=len(coverage_claim_disagreements),bad_gamma_point_claims=sum(not x['exact_gamma_verified'] for x in point_reports))
print('SUMMARY',summary,flush=True)
result=dict(schema='SLRC independent validator audit v2',run_id='20261225T0243IST_02',target_dimensions=list(range(43,95)),confirmed_target_dimensions=confirmed,remaining_target_dimensions=[n for n in range(43,95) if n not in confirmed],source_checkpoints=[{'filename':src.name,'library_id':'libfile_27dbd53aefd48191b44f11e957117a11','sha256':sha(src)},{'filename':rawfile.name,'library_id':'libfile_c0a4dc4c579481918da0912d6dd8e040','sha256':sha(rawfile)}],prior_validator_checkpoints=[{'filename':previous.name,'library_id':'libfile_d3684e265a448191a90dbef78027e19f','sha256':sha(previous),'confirmed_target_dimensions':prev['confirmed_target_dimensions']}],summary=summary,baseline=baseline,audit_records=records,new_record_ids=[x['id'] for x in new],current_submission_audit=current,prior_record_aliases=aliases,derived_certificates=derived,invalid_inputs=invalid,solver_certificate_id_disagreements=source_id_issues,coverage_claim_disagreements=coverage_claim_disagreements,claimed_strict_errors=claimed_strict_error,exact_gamma_diagnostics=point_reports,fixtures=fixtures,source=s['source'],checker_source=(out/'checker.py').read_text(),audit_orchestration_source=Path(__file__).read_text(),notes=['No speed/phase search was performed. Fixed-vector strict threshold checks are validation only.','Raw integer velocities imply period 1 of the nearest integer distance function. Closed covers and strict rational margins refute the conjecture for all real t.','Rejection of a non-strict radius does not automatically refute the vector, so threshold gap/equality separately checked.','Prior ledger preserved unchanged, alias references appended separately.'])
(out/'audit.json').write_text(json.dumps(result,indent=2))
