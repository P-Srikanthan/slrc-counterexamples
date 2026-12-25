"""Adversarial audit of submitted fixed configurations; no search over velocities/phases."""
from pathlib import Path
from checker import *
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
import sys,hashlib,json,os
root=Path(__file__).resolve().parent.parent;out=root/'validator5'
src=root/'SLRC_SOLVER_CHECKPOINT_20261225T0518IST_05.json'
rawfile=root/'SLRC_SOLVER_CHECKPOINT_20261225T0518IST_05_CERTIFICATES.json'
previous=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0440IST_04.json'
s=json.loads(src.read_text());prev=json.loads(previous.read_text())
sys.path.insert(0,str(root/'validator/src'))
from exact_verifier import check_cover_exact
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
prior={x['id']:x for x in prev['audit_records']}
pending={};invalid=[];id_errors=[]
def add(c,source,claim_id=None,claimed_cover=None,strict_claim=False,origin=None):
    try:n,v,sh,r=parse(c)
    except Exception as e:
        invalid.append(dict(source=source,reason=str(e),raw=c));return
    ident=id_of(n,v,sh,r)
    if claim_id is not None and ident!=claim_id:id_errors.append(dict(source=source,solver_id=claim_id,validator_id=ident))
    e=pending.setdefault(ident,dict(c=c,sources=[],claims=[],point_times=[],origins=[]))
    e['sources'].append(source);e['claims'].append(dict(source=source,claimed_coverage=claimed_cover,declared_chain=c.get('disproves_up_to'),max_v=c.get('max_v'),strict_claim=strict_claim))
    if origin and origin not in e['origins']:e['origins'].append(origin)
    if c.get('exact_gamma_witness_t') is not None:e['point_times'].append((source,c['exact_gamma_witness_t']))
    for k in ('source_url','attribution'):
        if k in c:e[k]=c[k]
def ingest():
    for i,c in enumerate(s['new_certificates']):add(c,f'new_certificates[{i}]',claimed_cover=True,strict_claim=True,origin='own_search')
    for i,c in enumerate(s['external_certificates']):add(c,f'external_certificates[{i}]',claimed_cover=True,strict_claim=True,origin='external')
    for i,x in enumerate(s['candidate_certificates']):add(x['certificate'],f'candidate_certificates[{i}]',x['certificate_id'],True,True,x['origin'])
    for name,rows in s['methods'].items():
        for i,x in enumerate(rows):
            if 'certificate' in x:add(x['certificate'],f'methods.{name}[{i}]',claimed_cover=x['certificate'].get('exact_cover'))
            for j,st in enumerate(x.get('stages',[])):
                c=st.get('certificate')
                if c:add(c,f'methods.{name}[{i}].stages[{j}]',claimed_cover=c.get('exact_cover'))
    for i,x in enumerate(s.get('rule_job_logs',[])):
        for j,t in enumerate(x['iterations']):
            for field in ('certificate','exact_rule_certificate'):
                if t.get(field):add(t[field],f'rule_job_logs[{i}].iterations[{j}].{field}',claimed_cover=t[field].get('exact_cover'),strict_claim=field=='exact_rule_certificate')
    for name in ['best_exact_gamma_diagnostics','compact_rational_certificates','clean_parameter_archive']:
        for i,c in enumerate(s[name]):add(c,f'{name}[{i}]',claimed_cover=True)
    for i,x in enumerate(s['best_numerical_diagnostics']):add(x['certificate'],f'best_numerical_diagnostics[{i}]',claimed_cover=x['certificate'].get('exact_cover'))
    for i,x in enumerate(s['exact_threshold_falsification_diagnostics']):add(x['certificate'],f'exact_threshold_falsification_diagnostics[{i}]')
    for i,c in enumerate(json.loads(rawfile.read_text())):add(c,f'compatible_certificate_file[{i}]',claimed_cover=True,strict_claim=True)
    for name,rows in s['preliminary_solver_exact_proofs'].items():
        if isinstance(rows,dict):rows=[rows]
        for i,x in enumerate(rows):add(x['certificate'],f'preliminary_solver_exact_proofs.{name}[{i}]',claimed_cover=True,strict_claim=True)
    for i,x in enumerate(s['explicit_chains']):add(x['certificate'],f'explicit_chains[{i}]',claimed_cover=True,strict_claim=True)
def redundant(v,sh,r,z):
    ok,_,t=check_cover_exact(v,sh,r)
    z['repository_verifier_agrees']=(ok==z['covered'])
    assert ok==z['covered']
    if t is not None:z['repository_failure_witness_is_strict']=distance(v,sh,t)>r
def audit_one(item):
    ident,e=item;c=e['c'];n,v,sh,r=parse(c)
    # Keep rational overlap chain for all genuinely asserted strict witnesses.
    strict=any(a['strict_claim'] for a in e['claims'])
    z=examine(c,proof=strict);redundant(v,sh,r,z['coverage'])
    z.update(sources=e['sources'],source_claims=e['claims'],origins=e['origins'],already_audited_in_prior=ident in prior,max_v=max(v),distinct_positive_integer_speeds=True,shifts_normalized_mod_one=True)
    for k in ('source_url','attribution'):
        if k in e:z[k]=e[k]
    if any(a['max_v'] is not None and a['max_v']!=max(v) for a in e['claims']):z['metadata_warning']='max_v mismatch'
    z['claimed_coverage_disagreements']=[a for a in e['claims'] if a['claimed_coverage'] is not None and a['claimed_coverage']!=z['coverage']['covered']]
    z['claimed_strict_error']=strict and z['status']!='PASS-exact'
    derived=None
    if z['status']=='REJECT':
        threshold=F(1,n+1)
        th=union(v,sh,threshold);assert th['covered']==sweep(v,sh,threshold);th['integer_sweep_agrees']=True;redundant(v,sh,threshold,th)
        z['at_conjecture_threshold']=th
        z['rejection_reason']='gap at supplied radius' if not z['coverage']['covered'] else 'supplied radius not strictly below threshold'
        if not th['covered']:z['configuration_status']='strict counterexample falsified at conjecture threshold'
        else:
            opened,t=strictly_open_cover(v,sh,threshold)
            if not opened:
                assert 0<=t<=1 and distance(v,sh,t)==threshold
                z.update(configuration_status='exact threshold equality',threshold_equality_witness=str(t))
            else:
                # Recover a strictly covering radius only for this already-supplied fixed vector.
                for k in range(1,121):
                    rr=threshold*(1-F(1,2**k));cv=union(v,sh,rr)
                    if cv['covered']:
                        derived=examine(raw(n,v,sh,rr),proof=True);assert derived['status']=='PASS-exact';redundant(v,sh,rr,derived['coverage'])
                        derived.update(sources=[f'derived strict bound validating raw vector {ident}'],parent_id=ident,origins=e['origins'])
                        z.update(configuration_status='strict fixed-vector counterexample independently derived',derived_id=derived['id']);break
                else:z['configuration_status']='PENDING exact strict-radius extraction'
    reports=[]
    for source,tstr in e['point_times']:
        t=F(tstr);d=distance(v,sh,t)
        reports.append(dict(n=n,id=ident,source=source,t=str(t),distance=str(d),reported_gamma=str(r),exact_gamma_verified=0<=t<=1 and d==r and z['coverage']['covered']))
    if ident in prior:assert prior[ident]['status']==z['status']
    return z,derived,reports
def screen_checks(current):
    # Reconstruct the solver's phase-vector identifier from normalized *actual raw vectors*.
    phase={}
    for z in current:
        n,v,sh,r=parse(z['raw'])
        ident=hashlib.sha256(json.dumps([n,sorted((a,str(b)) for a,b in zip(v,sh))],separators=(',',':')).encode()).hexdigest()
        phase[ident]=z
    results=[]
    for i,w in enumerate(s['all_trial_exact_threshold_screen']):
        ident=w['phase_vector_sha256']; z=phase.get(ident)
        if not z:
            results.append(dict(index=i,phase_vector_sha256=ident,verified=False,error='identifier absent'));continue
        n,v,sh,r=parse(z['raw']);th=F(1,n+1)
        t=F(w['falsification_time']);d=distance(v,sh,t)
        verified=n==w['n'] and 0<=t<=1 and d==F(w['distance_at_time']) and th==F(w['threshold']) and d>=th and not w['open_target_cover']
        results.append(dict(index=i,n=n,id=z['id'],phase_vector_sha256=ident,verified=verified,t=str(t),distance=str(d),threshold=str(th),strict_violation=d>th,equality=d==th))
    # Independent check for additional best-vector reported times, using the original certificate.
    best=[]
    for i,w in enumerate(s['exact_threshold_falsification_diagnostics']):
        n,v,sh,r=parse(w['certificate']);th=F(1,n+1)
        t=F(w['attaining_or_falsifying_time']);d=distance(v,sh,t)
        best.append(dict(index=i,n=n,id=id_of(n,v,sh,r),t=str(t),distance=str(d),threshold=str(th),verified=0<=t<=1 and d>=th and d==F(w['distance_at_time'])))
    return results,best
def baseline():
    base=json.loads((root/'validator/data/certificates_18_to_41.json').read_text());b=[]
    for c in base:
        n,v,sh,r=parse(c)
        for m in range(n,c['disproves_up_to']+1):
            vv=v+[max(v)+j+1 for j in range(m-n)];ss=sh+[F(0)]*(m-n)
            z=examine(raw(m,vv,ss,r),proof=False);redundant(vv,ss,r,z['coverage']);assert z['status']=='PASS-exact'
            b.append(dict(n=m,parent=n,added_speeds=vv[n:],added_shifts=list(map(str,ss[n:])),id=z['id'],margin=z['strict_margin'],coverage=z['coverage']))
    assert [x['n'] for x in b]==list(range(18,42))
    return b
def fixtures():
    tests=[]
    for v,sh,r,expected in [([1],[F(0)],F(1,2),True),([1],[F(0)],F(1,4),False),([1,2],[F(0),F(0)],F(1,3),True),([1],[F(1,2)],F(1,4),False),([1],[F(0)],F(0),False),([1,2],[F(3),F(-2)],F(1,3),True)]:
        z=examine(raw(len(v),v,sh,r));assert z['coverage']['covered']==expected;tests.append({'raw':z['raw'],'coverage':z['coverage'],'expected':expected})
    for name,c in [('duplicate',raw(2,[1,1],[F(0)]*2,F(1,4))),('zero_speed',raw(1,[0],[F(0)],F(1,4))),('negative_speed',raw(1,[-1],[F(0)],F(1,4))),('zero_den',dict(raw(1,[1],[F(0)],F(1,4)),s_den=[0])),('wrong_length',dict(raw(1,[1],[F(0)],F(1,4)),n=2)),('float_speed',raw(1,[1.0],[F(0)],F(1,4))),('radius_negative',raw(1,[1],[F(0)],F(-1,4)))]:
        try:parse(c)
        except ValueError as e:tests.append({'fixture':name,'rejected':True,'reason':str(e)})
        else:raise AssertionError(name)
    return tests
def main():
    assert sha(rawfile)==s['raw_compatible_certificate_sha256'];ingest();b=baseline();print('baseline PASS 22 records 24 dimensions',flush=True)
    print('pending distinct',len(pending),'aliases',sum(len(e['sources']) for e in pending.values()),flush=True)
    current=[];new=[];aliases=[];derived=[];points=[]
    with ProcessPoolExecutor(max_workers=5) as ex:
        for i,(z,d,p) in enumerate(ex.map(audit_one,pending.items(),chunksize=3),1):
            current.append(z);points+=p
            if z['id'] in prior:aliases.append({'id':z['id'],'new_sources':z['sources']})
            else:new.append(z)
            if d:derived.append(d)
            if i%25==0:print(i,'/',len(pending),dict(Counter(x['status'] for x in current)),flush=True)
    records=list(prev['audit_records'])+new;ids={x['id'] for x in records}
    for d in derived:
        if d['id'] not in ids:records.append(d);ids.add(d['id'])
    assert records[:len(prev['audit_records'])]==prev['audit_records']
    target=[x for x in records if 43<=x['raw']['n']<=94]
    ct=[x for x in current if 43<=x['raw']['n']<=94];nt=[x for x in new if 43<=x['raw']['n']<=94]
    confirmed=sorted({x['raw']['n'] for x in target if x['status']=='PASS-exact'})
    cid={x['certificate_id'] for x in s['candidate_certificates']};claimed=[x for x in current if x['id'] in cid]
    errs=[(x['id'],x['claimed_coverage_disagreements']) for x in current if x['claimed_coverage_disagreements']]
    strict_errors=[x['id'] for x in current if x['claimed_strict_error']]
    summary=dict(submitted_distinct=len(pending),submitted_aliases=sum(len(e['sources']) for e in pending.values()),already_audited=len(aliases),new_distinct=len(new),current_target_count=len(ct),current_target_status_counts=dict(Counter(x['status'] for x in ct)),new_target_count=len(nt),new_target_status_counts=dict(Counter(x['status'] for x in nt)),claimed_strict_count=len(claimed),claimed_strict_status_counts=dict(Counter(x['status'] for x in claimed)),target_configuration_rejections=dict(Counter(x.get('configuration_status') for x in ct if x['status']=='REJECT')),derived_strict_count=len(derived),confirmed_target_dimensions=confirmed,cumulative_target_records=len(target),cumulative_target_status_counts=dict(Counter(x['status'] for x in target)),invalid_input_count=len(invalid),source_id_issues=len(id_errors),coverage_claim_disagreements=len(errs),claimed_strict_errors=len(strict_errors),bad_gamma_point_claims=sum(not x['exact_gamma_verified'] for x in points))
    screens,bests=screen_checks(current);summary['solver_screen_time_rechecks']=len(screens);summary['solver_screen_time_errors']=sum(not x['verified'] for x in screens);summary['solver_best_time_rechecks']=len(bests);summary['solver_best_time_errors']=sum(not x['verified'] for x in bests);print('SUMMARY',summary,flush=True)
    result=dict(schema='SLRC independent validator audit v5',run_id='20261225T0539IST_05',target_dimensions=list(range(43,95)),confirmed_target_dimensions=confirmed,remaining_target_dimensions=[n for n in range(43,95) if n not in confirmed],source_checkpoints=[{'filename':src.name,'library_id':'libfile_ebc72b95e5bc8191bed560c965c416a5','sha256':sha(src)},{'filename':rawfile.name,'library_id':'libfile_dbf3db31acc881919acce16c2a66eb60','sha256':sha(rawfile)}],prior_validator_checkpoints=[{'filename':previous.name,'library_id':'libfile_f2a45414d21c81919a72b5659c180467','sha256':sha(previous),'confirmed_target_dimensions':prev['confirmed_target_dimensions']}],summary=summary,baseline=b,audit_records=records,new_record_ids=[x['id'] for x in new],current_submission_audit=current,prior_record_aliases=aliases,derived_certificates=derived,invalid_inputs=invalid,solver_certificate_id_disagreements=id_errors,coverage_claim_disagreements=errs,claimed_strict_errors=strict_errors,exact_gamma_diagnostics=points,fixtures=fixtures(),solver_screen_point_checks=screens,solver_best_point_checks=bests,source=s['source'],checker_source=(out/'checker.py').read_text(),audit_orchestration_source=Path(__file__).read_text(),notes=['No speed/phase search; only independently checking supplied fixed data.','Interval construction from normalized rational phases, exact union then integer event sweep, plus repository Boolean check. Integer speeds imply period one.','Prior audit records remain immutable; new distinct normalized vector/radius keys appended.'])
    (out/'audit.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
