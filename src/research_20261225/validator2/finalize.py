from pathlib import Path
import json,hashlib,collections,re
from fractions import Fraction as F
from checker import parse,distance,id_of
root=Path(__file__).parent.parent;d=root/'validator2'
a=json.load(open(d/'audit.json'));s=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02.json'));p=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0140IST_01.json'))
a['automation_review']={'task_name':'SLRC Counterexample Solver','completed_run_id':'e996f8fb-c998-8330-85a6-40982daef02d','prior_completed_run_id':'60cae23c-faf0-8320-a302-073f8e422fd0','latest_output_checked':True,'result':'n=63,64 solver-certified; both independently passed; latest compatible file and full checkpoint both read locally, Library inventory matched.'}
a['source_integrity_local']={}
for f,z in s['source']['source_integrity_local'].items():
 if isinstance(z,dict):
    path=root/'validator'/f;h=hashlib.sha256(path.read_bytes()).hexdigest()
    a['source_integrity_local'][f]={'sha256':h,'matches_pinned_browser_recovery_hash':h==z['sha256']}
a['source_integrity_local']['limitations']='Fresh git ls-remote command exit 128: SSL certificate problem: self-signed certificate in certificate chain. No bypass. Verified recovered pinned-browser baseline code/data used. Full original Lean source, README, requirements and paper not locally available; earlier browser recovery inspected these documents but full checkout/commit-object verification is unavailable.'
a['baseline_repo_verification_log']=(d/'baseline.log').read_text()
a['prior_threshold_review']=json.load(open(d/'prior_threshold_review.json'))
a['prior_exact_equalities']=p['exact_equalities']
a['prior_exact_gamma_diagnostics']=p['exact_gamma_diagnostics']
a['prior_threshold_review_note']='Rechecked 73 prior target vectors with closed coverage at threshold using independent open-arc union. All have exact threshold equality; no additional strict witnesses. The 73 include the previously documented structural equality cases; not additional dimensions.'
a['source']['fresh_validator_git_command']='git ls-remote https://github.com/P-Srikanthan/slrc-counterexamples refs/heads/main'
a['source']['fresh_validator_git_exit']=128
a['source']['fresh_validator_git_output']='SSL certificate problem: self-signed certificate in certificate chain'
a['lean']=json.load(open(d/'lean_data.json'));a['lean']['generation_log']=(d/'lean.log').read_text();a['lean']['generation_exit']=0;a['lean']['Lean_exit']=127;a['lean']['baseline_Lean_exit']=127
a['lean']['checker_source']=(d/'lean_data_check.py').read_text()
a['lean']['original_lean_source_complete']=False
# Explicitly test no chaining implication from both exact optimal values and compare overlapping phases.
x,y=s['new_certificates'];n,v,sh,r=parse(x);m,w,ss,t=parse(y);vv=dict(zip(v,sh));ww=dict(zip(w,ss))
a['new_chaining']={'claimed_chained_dimensions':[],'validated_chained_dimensions':[],'n63_gamma_minus_next_threshold':str(r-F(1,65)),'n64_gamma_minus_next_threshold':str(t-F(1,66)),'explicit_added_speed_for_direct_n64':130,'n64_added_shift':str(ww[130]),'common_phase_changes':sum(vv[k]!=ww[k] for k in vv),'note':'n64 independently checked direct witness, not padding alone; 62 shared speed phases changed. Neither exact gamma supports automatic chaining to next n.'}
a['literature']={'conjecture_statement':'https://arxiv.org/abs/2603.24784 (Blanco, Criado, Santos, Conjecture 1.1(ii); distinct absolute nonzero real speeds, arbitrary phases; distinct positive integer subclass suffices to refute)','Poliakova':'https://arxiv.org/abs/2609.23952 (positive integer speeds, n>=95 known)','Callens_n63':'https://aixiv.online/abs/2611.00795','Callens_reported_gamma':'66/4225','Ma_source_record':'https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/source-check/','Ma_profile':'https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/ma_profile/','Ma_reported_original_gamma':'10213/670000','Ma_phase_profile_reported_improved_gamma':'161/10618','n64_new_minus_reported_profile':str(t-F(161,10618)),'n63_new_minus_Callens_original':str(r-F(66,4225)),'n64_same_speed_set_as_reported_Ma_profile':set(w)==((set(range(2,2*(m+1)+1,2))-{8,32,96})|{3,9}),'novelty':'New to project baseline but not first-ever dimensions. n64 is slightly worse than separately reported phase-optimized value 161/10618; do not claim global record. External profile not independently audited here. n63 improves specific Callens original bound; no global priority claim.','external_unresolved_reported_ranges':['58-62','68-78','85-94'],'external_cases_not_counted_without_own_raw_audit':True}
a['target_status_counts']=a['summary']['cumulative_target_status_counts'];a['deduplicated_target_candidates']=a['summary']['cumulative_target_records']
a['independently_verified_target_dimensions']=a['confirmed_target_dimensions'];a['reported_independently_verified_count']=len(a['confirmed_target_dimensions'])
a['current_source_by_dimension']={str(n):dict(c) for n,c in sorted((n,collections.Counter(x['status'] for x in a['current_submission_audit'] if x['raw']['n']==n)) for n in {x['raw']['n'] for x in a['current_submission_audit']})}
a['primary_certificate_details']=[]
for c in s['new_certificates']+[s['n65_near_miss']]:
 n,v,sh,r=parse(c);t=F(c['exact_gamma_witness_t']);ds=[min(z,1-z) for z in [(a+b*t)%1 for a,b in zip(sh,v)]];ident=id_of(n,v,sh,r);z=next(x for x in a['current_submission_audit'] if x['id']==ident)
 a['primary_certificate_details'].append({'n':n,'id':ident,'gamma':str(r),'threshold':str(F(1,n+1)),'strict_margin':str(F(1,n+1)-r),'maximizing_time':str(t),'distance':str(min(ds)),'active_speeds':[vi for vi,di in zip(v,ds) if di==r],'status':z['status'],'coverage':z['coverage'],'at_conjecture_threshold':z.get('at_conjecture_threshold')})
a['repository_failure_witness_note']={'current_supplied_radius_failures_non_strict':sum(x['coverage'].get('repository_failure_witness_is_strict')==False for x in a['current_submission_audit']),'current_at_threshold_failures_non_strict':sum(x.get('at_conjecture_threshold',{}).get('repository_failure_witness_is_strict')==False for x in a['current_submission_audit']),'note':'Repository returned covered boundary witnesses on failing closed-cover checks; independent open-gap midpoints used. Repository coverage Boolean decisions agreed in every case.'}
a['logs']={f.name:f.read_text() for f in d.glob('*.log')}
a['additional_reproduction_scripts']={f.name:f.read_text() for f in [d/'primary.py',d/'prior_threshold_review.py',d/'lean_data_check.py']}
a['next_action']='Carry forward confirmed target dimensions [63,64] and 50 remaining; audit only new candidates and raw external records if authorized, prioritize strict n65 and gaps reported in literature. Obtain Lean 4.19.0/full pinned repo before PASS-Lean or formal axiom claims.'
f=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0243IST_02.json';f.write_text(json.dumps(a,indent=2));print(f.name,f.stat().st_size,a['summary'])
