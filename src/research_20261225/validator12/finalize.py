from pathlib import Path
from fractions import Fraction as F
import json,hashlib,collections
h=Path(__file__).resolve().parent;root=h.parent
a=json.load(open(h/'vector_audit.json'));e=json.load(open(h/'extras_audit.json'));im=json.load(open(h/'improvements.json'));p=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T1137IST_11.json'));s=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T1222IST_12.json'))
a['independent_equality_checks']=e['equality'];a['independent_exact_maxima_improvements']=im;a['fixtures']=e['fixtures'];a['baseline_n41']=e['baseline_n41']
eq=e['equality'];uniq=set(x['symmetry_hash'] for x in eq);new=set(x['symmetry_hash'] for x in eq if not x['prior_equivalent_ids'])
a['summary']['equality_phase_count']=len(eq);a['summary']['equality_symmetry_classes']=len(uniq);a['summary']['new_equality_symmetry_classes']=len(new)
a['target_status_counts']=a['summary']['cumulative_target_status_counts'];a['deduplicated_target_candidates']=a['summary']['cumulative_target_records'];a['baseline_repo_exit']=0;a['baseline_repo_verification_log']=(h/'baseline.log').read_text()
a['lean'].update(Lean_exit=127,baseline_Lean_exit=127,Lean_log=(h/'lean.log').read_text(),kernel_verified=False,theorem_axiom_output=None,soundness_axiom_output=None,generation_exit=None,generation_reason='No new strict certificate; above-threshold/equality configurations cannot generate a valid strict Lean certificate. Prior generated proof copies retained.')
a['source']['fresh_git_attempt']='git ls-remote exit 128: SSL certificate problem: self-signed certificate in certificate chain; no bypass'
a['source']['current_source_note']='Previously independently inspected pinned README, requirements, manuscript, source and original Lean via authorized browser; fresh solver pinned browser read available, and hash-checked local baseline and verifier files reused. No authenticated full Git checkout; README/manuscript not locally present, original Lean readable in prior browser but local Lean is regenerated, not original pinned bytes. Read-only original source; no remote edits or security bypass.'
a['source']['current_baseline_run']=a['baseline_repo_verification_log'];a['source']['fresh_baseline_command']='cd validator && python src/verify_all.py (exit 0; 24/24)'
for fn in ['data/certificates_18_to_41.json','src/exact_verifier.py','src/gen_lean.py','src/build_lean.py','src/verify_all.py']:
 x=hashlib.sha256((root/'validator'/fn).read_bytes()).hexdigest();assert x==a['source']['file_sha256'][fn];a['source_integrity_local'][fn]=dict(sha256=x,matches_pinned_browser_recovery_hash=True)
req=root/'run12/pinned_browser/requirements.txt'
if req.exists():
 x=hashlib.sha256(req.read_bytes()).hexdigest();assert x==a['source']['file_sha256']['requirements.txt'];a['source_integrity_local']['requirements.txt']=dict(sha256=x,matches_pinned_browser_recovery_hash=True)
a['literature']['fresh_source_check']='https://arxiv.org/abs/2609.23952';a['literature']['fresh_source_summary']='Poliakova uses n distinct positive integer speeds and arbitrary initial shifts; E_n>=1 for n>=95. Blanco–Criado–Santos arXiv:2603.24784 gives prior counterexamples; no novelty claim.'
a['logs']={f.name:f.read_text() for f in h.glob('*.log')};a['extra_checker_source']=(h/'audit_extras.py').read_text();a['independent_exact_maxima_source']=(h/'improvements.py').read_text()
a['new_trial_analysis']=dict(new_strict_candidates=0,phase_status_counts=a['summary']['phase_status_counts'],smallest_gap=a['summary']['smallest_gap'],target_chaining_scan={'prior_and_current_pass_records':a['target_status_counts']['PASS-exact'],'eligible_higher_dimension_records':a['summary']['eligible_chains']},scope='Independent fixed-vector validation, no unconstrained shift/velocity optimization. All exact threshold equality cases are rejections as counterexamples.')
a['completion_note']='Latest completed solver run 12 independently audited; no new strict counterexample. 26 of 52 target dimensions retain independent exact confirmation, not Lean kernel verification. Prior records preserved.'
a['next_action']=['Audit future raw strict certificates and all explicit chains separately.','Use independently verified above-threshold maxima at n=75,76 only as warm-start seeds.','Do not interpret frozen exclusions, finite-menu infeasibility or time limits as global impossibility.','Lean 4.19.0 runtime and complete pinned checkout remain missing.']
a['automation_review'].update(latest_completed_run_id='26317bac-147c-8330-8242-201b6aa60dc4',latest_result_read=True)
# Independently checked scoped proof-of-exclusion claims; retain raw-source references.
for kind,file in [('single','frozen_audit.json'),('pair','pair_audit.json')]:
 f=h/file
 if f.exists():
  data=json.load(open(f));a['independent_'+kind+'_exclusion_audit']=data
  if kind=='single':
   a['summary']['frozen_single_jobs']=len(data);a['summary']['frozen_single_contexts']=sum(len(x['contexts']) for x in data);a['summary']['frozen_single_speed_tests']=sum(y['speed_tests'] for x in data for y in x['contexts']);a['summary']['frozen_single_report_differences']=sum(bool(y['solver_differences']) for x in data for y in x['contexts'])
  else:
   a['summary']['frozen_pair_jobs']=len(data);a['summary']['frozen_pair_stage_masks']=sum(y['exact_masks_with_empty'] for x in data for y in x['stages']);a['summary']['frozen_pair_mask_count_note']='Independent count includes empty membership masks; solver counts nonempty masks. All 95 decisions independently agree. Points normalized modulo 1 and already strictly covered points discarded.'
 else:a['summary']['frozen_'+kind+'_audit_status']='PENDING full replay (not used to count strict counterexamples)'
a['independent_exclusion_fixtures']=json.load(open(h/'exclusion_fixtures.json'));a['independent_exclusion_fixtures_source']=(h/'exclusion_fixtures.py').read_text();a['independent_frozen_source']=(h/'audit_frozen.py').read_text();a['independent_pair_source']=(h/'audit_pair.py').read_text()
assert a['audit_records'][:len(p['audit_records'])]==p['audit_records']
assert a['confirmed_target_dimensions']==p['confirmed_target_dimensions'] and a['reported_independently_verified_count']==26
assert len(eq)==63
assert len(im)==2 and all(x['classification'].startswith('REJECT') for x in im)
f=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T1240IST_12.json';assert not f.exists();f.write_text(json.dumps(a,separators=(',',':')))
q=json.load(open(f));assert q['audit_records'][:len(p['audit_records'])]==p['audit_records'];assert len({x['id'] for x in q['audit_records']})==len(q['audit_records'])
g=q['summary']['smallest_gap'];print('excess',F(g['point_distance'])-F(g['threshold']))
print(f.name,f.stat().st_size,json.dumps(q['summary'],indent=2));print('all records',len(q['audit_records']))
