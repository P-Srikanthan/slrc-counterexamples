import json,hashlib
from fractions import Fraction as F
from pathlib import Path
h=Path(__file__).resolve().parent;root=h.parent
a=json.load(open(h/'vector_audit.json'));b=json.load(open(h/'cycle_audit.json'));e=json.load(open(h/'extras_audit.json'));p=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0742IST_07.json'));s=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1019IST_10.json'))
a['independent_tangent_checks']=b['tangent'];a['independent_maximum_bottleneck_checks']=b['strong'];a['summary'].update(b['summary'])
a['independent_equality_checks']=e['equality'];a['summary']['new_equality_vectors_after_time_translation_reflection_scaling_dedup']=sum(not x['prior_equivalent_ids'] for x in e['equality']);a['fixtures']=e['fixtures'];a['cycle_fixtures']=b['fixtures'];a['baseline_n41']=e['baseline_n41']
a['summary']['numerical_cell_MILP_status_counts']=dict(e['numerical_cells_status']);a['summary']['sampled_zero_gap_stages']=e['sampled_zero_gap_stages']
a['target_status_counts']=a['summary']['cumulative_target_status_counts'];a['deduplicated_target_candidates']=a['summary']['cumulative_target_records'];a['baseline_repo_exit']=0;a['baseline_repo_verification_log']=(h/'baseline.log').read_text()
a['lean'].update(Lean_exit=127,baseline_Lean_exit=127,Lean_log=(h/'lean.log').read_text(),kernel_verified=False,theorem_axiom_output=None,soundness_axiom_output=None,generation_exit=None,generation_reason='No new strict certificate; earlier generated proof copies retained.')
a['source']['fresh_git_attempt']='git ls-remote exit 128: SSL certificate problem: self-signed certificate in certificate chain; no bypass'
a['source']['current_source_note']='Prior pinned README, requirements, manuscript, source files and original Lean read via authorized browser; README reconfirmed in validator07. Five critical locally recovered files hash-match prior pinned browser recovery. No authenticated full Git checkout, README/requirements/manuscript not locally present; local Lean is generated copy, not pinned source. No remote edits or security bypass.'
a['source']['current_baseline_run']=a['baseline_repo_verification_log'];a['source']['fresh_baseline_command']='cd validator && python src/verify_all.py (exit 0; 24/24)'
for fn in ['data/certificates_18_to_41.json','src/exact_verifier.py','src/gen_lean.py','src/build_lean.py','src/verify_all.py']:
 x=hashlib.sha256((root/'validator'/fn).read_bytes()).hexdigest();assert x==a['source']['file_sha256'][fn];a['source_integrity_local'][fn]=dict(sha256=x,matches_pinned_browser_recovery_hash=True)
a['literature']['fresh_source_check']='https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/source-check/'
a['literature']['fresh_source_summary']='December 12 source-check describes partial earlier cases and arbitrary positive integer speeds, shifts, stationary observer excluded. No novelty claim; Poliakova arXiv:2609.23952 confirms E_n>=1 for n>=95.'
a['logs']={f.name:f.read_text() for f in h.glob('*.log')};a['bound_checker_source']=(h/'audit_cycles.py').read_text();a['extra_checker_source']=(h/'audit_extras.py').read_text()
a['new_trial_analysis']=dict(new_strict_candidates=0,rejected_positive_gap=281,rejected_exact_equality=4,smallest_gap=a['summary']['smallest_gap'],target_chaining_scan={'prior_and_current_pass_records':a['target_status_counts']['PASS-exact'],'eligible_higher_dimension_records':a['summary']['eligible_chains']},scope='No solver search undertaken; exact local cycle and bottleneck conditions apply only to fixed seed, fixed speeds, and bounded shift displacements. Equality is not strict.')
a['completion_note']='Latest completed solver run 10 independently audited; no new strict counterexample. 26 of 52 target dimensions retain independent exact confirmation, not Lean kernel verification. Prior records preserved. Solver run history 08 and 09 marked no_update, no new checkpoints located.'
a['next_action']=['Audit future raw strict certificates and all explicit chains separately.','Treat four new exact equality vectors as seeds only; never count them as strict cases.','Use seed-specific fixed-velocity local obstruction bounds to inform search but not global impossibility or unrestricted velocity substitution.','Lean 4.19.0 runtime and complete pinned checkout remain missing.']
a['automation_review']['intervening_runs']=[dict(run_id='b45bf54a-dc34-8330-b747-abd9537a9fe3',status='no_update'),dict(run_id='b288ec80-939c-8330-b102-5fa1ee8b184f',status='no_update')]
assert a['audit_records'][:len(p['audit_records'])]==p['audit_records']
assert a['confirmed_target_dimensions']==p['confirmed_target_dimensions']
assert a['reported_independently_verified_count']==26
assert a['summary']['new_records']==285 and a['summary']['phase_status_counts']=={'REJECT-positive-gap':281,'REJECT-exact-equality':4}
assert a['summary']['tangent_count']==34 and a['summary']['strong_count']==9
assert a['summary']['new_equality_vectors_after_time_translation_reflection_scaling_dedup']==4
f=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T1041IST_10.json';assert not f.exists();f.write_text(json.dumps(a,separators=(',',':')))
q=json.load(open(f));assert q['audit_records'][:len(p['audit_records'])]==p['audit_records'];assert len({x['id'] for x in q['audit_records']})==len(q['audit_records'])
g=q['summary']['smallest_gap'];print('excess',F(g['point_distance'])-F(g['threshold']))
print(f.name,f.stat().st_size,json.dumps(q['summary'],indent=2));print('all records',len(q['audit_records']))
