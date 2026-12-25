import json
from pathlib import Path
from fractions import Fraction as F
h=Path(__file__).resolve().parent; root=h.parent
a=json.load(open(h/'vector_audit.json')); b=json.load(open(h/'bounds_audit.json')); e=json.load(open(h/'extras_audit.json')); p=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0642IST_06.json'))
a['independent_attainment_dual_checks']=b['dual_checks'];a['independent_finite_neighborhood_checks']=b['neighborhood_checks'];a['summary'].update(b['summary']);a['independent_modular_grid_checks']=e['modular_grid_checks'];a['recombination_record_checks']=e['recombination_record_checks']
cur={z['id']:z for z in a['current_submission_audit']}
for x in a['recombination_record_checks']:
 z=cur[x['raw_id']];x['independent_gap_count']=z['coverage']['gap_count'];x['agrees']=x['reported_gap_count']==x['independent_gap_count']
a['fixtures']=e['fixtures'];a['bound_fixtures']=b['fixtures'];a['summary']['modular_mutations_verified']=len(e['modular_grid_checks']);a['summary']['modular_grid_points_checked']=sum(x['points'] for x in e['modular_grid_checks']);a['summary']['recombination_raw_verified']=len(e['recombination_record_checks']);a['summary']['recombination_gap_count_discrepancies']=sum(not x['agrees'] for x in a['recombination_record_checks']);a['baseline_n41']=e['baseline_n41'];a['dual_milp_status']=e['dual_milp_status']
a['target_status_counts']=a['summary']['cumulative_target_status_counts'];a['deduplicated_target_candidates']=a['summary']['cumulative_target_records'];a['baseline_repo_exit']=0;a['baseline_repo_verification_log']=(h/'baseline.log').read_text()
a['lean'].update(Lean_exit=127,baseline_Lean_exit=127,Lean_log=(h/'lean.log').read_text(),kernel_verified=False,theorem_axiom_output=None,soundness_axiom_output=None,generation_exit=None,generation_reason='No new strict certificates; earlier generated proof copies retained.')
a['source']['fresh_git_attempt']='git ls-remote exit 128: SSL certificate problem: self-signed certificate in certificate chain; no bypass'
a['source']['current_source_note']='Pinned README reread in browser this run, commit and conventions confirmed. Earlier pinned browser read of requirements, manuscript, src, and original Lean literal audit preserved. Five critical local files hash-match pinned browser recovery. No cryptographic Git checkout; README, paper, requirements not locally present; local Lean regenerated, not pinned original. No remote edits.'
a['source']['current_baseline_run']=a['baseline_repo_verification_log']
a['source']['fresh_baseline_command']='cd validator && python src/verify_all.py (exit 0; 24/24)'
a['literature']['fresh_source_check']='https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/source-check/'
a['logs']={f.name:f.read_text() for f in h.glob('*.log')};a['bound_checker_source']=(h/'audit_bounds.py').read_text();a['extra_checker_source']=(h/'audit_extras.py').read_text()
a['new_trial_analysis']=dict(new_strict_candidates=0,rejected_unique_trial_vectors=a['summary']['unique_trial_phase_vectors'],smallest_gap=a['summary']['smallest_gap'],target_chaining_scan={'prior_and_current_pass_records':a['target_status_counts']['PASS-exact'],'eligible_higher_dimension_records':a['summary']['eligible_chains']},scope='No independent solver search undertaken; diagnostic checks only. Dual lower bounds fix seed and cap changed speeds. Neighborhood results exclude submitted pair/triple combos at submitted radius, not all strict radii.')
a['completion_note']='Validated latest completed solver 07. No new strict certificate. 26 of 52 target dimensions remain independently exact confirmed, not Lean kernel verified. Prior records preserved.'
a['next_action']=['Audit next solver checkpoint and raw certificates; validate exact cover at strict rational radius and separately test all chains.', 'Flag timeout results as unresolved; exact fixed-seed dual obstructions may inform solver prioritization but do not exclude other speed families or uncapped speeds.', 'Run Lean 4.19.0 when authorized compatible runtime and original pinned files available; retain current exact arithmetic proofs.']
assert a['audit_records'][:len(p['audit_records'])]==p['audit_records']
assert a['confirmed_target_dimensions']==p['confirmed_target_dimensions']
assert a['reported_independently_verified_count']==26
assert a['new_trial_analysis']['rejected_unique_trial_vectors']==756
f=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0742IST_07.json'
assert not f.exists();f.write_text(json.dumps(a,separators=(',',':')))
q=json.load(open(f));assert q['audit_records'][:len(p['audit_records'])]==p['audit_records'];assert len({x['id'] for x in q['audit_records']})==len(q['audit_records'])
print(f.name,f.stat().st_size,json.dumps(q['summary'],indent=2));print('all records',len(q['audit_records']))
