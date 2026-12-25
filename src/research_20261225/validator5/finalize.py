import json,collections,hashlib,os,sys
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from checker import parse,raw,examine
root=Path(__file__).resolve().parent.parent; here=root/'validator5'
sys.path.insert(0,str(root/'validator/src'))
from exact_verifier import check_cover_exact
a=json.load(open(here/'audit.json'));p=json.load(open(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0440IST_04.json'))
s=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0518IST_05.json'))
# Values directly observed in complete original pinned source code in browser.
original_rows=[(7,7,'11539/100000',18),(18,18,'9/172',84),(19,19,'5/101',94),(20,20,'47/1000',129),(21,21,'29/639',114),(22,23,'26/625',155),(24,24,'6/151',169),(25,26,'37/1000',182),(27,27,'9/253',206),(28,28,'5/146',234),(29,29,'7/211',242),(30,30,'4/125',288),(31,31,'39/1250',279),(32,32,'6/199',302),(33,33,'8/273',352),(34,34,'57/2000',370),(35,35,'6/217',388),(36,36,'27/1000',402),(37,37,'9/343',430),(38,38,'16/625',468),(39,39,'3/121',431),(40,40,'6/247',448),(41,41,'119/5000',486)]
baseline=json.load(open(root/'validator/data/certificates_18_to_41.json')); byn={c['n']:c for c in baseline}
lit=[];original_radii_rechecks=[]
for n,m,r,count in original_rows:
 name='cert_n7_record' if n==7 else f'cert_n{n}_to_{m}'
 item=dict(name=name,n=n,m=m,delta=r,intervals=count,valid=True,endpointChecks=True,gaps=0,frontReachesOne=True,dimensions=list(range(n,m+1)),source='Exact BigInt check of source literals in pinned GitHub blob (not Lean execution)')
 if n!=7:
  _,v,sh,rr=parse(byn[n]);rad=F(r)
  item.update(sameV=True,sameShifts=True,matchingChain=True,sameRadius=rr==rad,jsonRadius=str(rr),originalLeanRadius=r)
  for k in range(n,m+1):
   speeds=v+[max(v)+j+1 for j in range(k-n)];shifts=sh+[F(0)]*(k-n)
   z=examine(raw(k,speeds,shifts,rad));cover,_,_=check_cover_exact(speeds,shifts,rad)
   assert z['status']=='PASS-exact' and cover
   original_radii_rechecks.append(dict(n=k,source_n=n,radius=r,margin=z['strict_margin'],added_speeds=speeds[n:],added_shifts=[str(x) for x in shifts[n:]],status=z['status'],coverage=z['coverage'],repository_verifier_agrees=cover))
 lit.append(item)
print('original Lean browser literal records',len(lit),'original Lean local data checks',len(original_radii_rechecks),'radii differ',sum(x.get('sameRadius') is False for x in lit),flush=True)
alltarget=[z for z in a['audit_records'] if 43<=z['raw']['n']<=94]
passes=[z for z in alltarget if z['status']=='PASS-exact'];ch=[]
for z in passes:
 n=z['raw']['n'];r=F(z['raw']['delta_num'],z['raw']['delta_den']);m=ceil(1/r)-2
 if m>n:ch.append(dict(n=n,m=m,id=z['id']))
assert not ch
rejected=[z for z in a['current_submission_audit'] if z['status']=='REJECT' and 43<=z['raw']['n']<=94]
z=min(rejected,key=lambda z:F(z['at_conjecture_threshold']['smallest_gap']['width']))
g=z['at_conjecture_threshold']['smallest_gap'];r=F(1,z['raw']['n']+1)
diag=dict(n=z['raw']['n'],id=z['id'],threshold=str(r),**g,excess=str(F(g['point_distance'])-r))
assert F(diag['excess'])>0
mis=[x for x in lit if x.get('sameRadius') is False]
a.update(target_status_counts=a['summary']['cumulative_target_status_counts'],deduplicated_target_candidates=len(alltarget),independently_verified_target_dimensions=a['confirmed_target_dimensions'],reported_independently_verified_count=len(a['confirmed_target_dimensions']),new_chaining=[],primary_certificate_details=p['primary_certificate_details'],prior_audit_preservation={'prior_records':len(p['audit_records']),'preserved_exactly':a['audit_records'][:len(p['audit_records'])]==p['audit_records'],'new_distinct_records':len(a['new_record_ids'])},automation_review={'task_name':'SLRC Counterexample Solver','latest_completed_run_id':'20a8b1f0-187c-8330-a25d-cb8a4ac18dfd','latest_result_read':True,'latest_result_matches_current_checkpoints':True},new_trial_analysis={'new_strict_candidates':0,'rejected_unique_trial_vectors':len(rejected),'all_supplied_larger_radii_cover':all(x['coverage']['covered'] for x in rejected),'all_closed_conjecture_thresholds_fail':all(not x['at_conjecture_threshold']['covered'] for x in rejected),'solver_screen_boundary_equality_count':sum(x['equality'] for x in a['solver_screen_point_checks']),'smallest_gap_across_new_trials':diag,'rejected_by_n':dict(sorted(collections.Counter(x['raw']['n'] for x in rejected).items())),'no_completed_trial_dimension':[94],'target_chaining_scan':{'prior_and_current_pass_records':len(passes),'eligible_higher_dimension_records':ch}})
a['source_integrity_local']={}
for rel in ['data/certificates_18_to_41.json','src/exact_verifier.py','src/gen_lean.py','src/build_lean.py','src/verify_all.py']:
 h=hashlib.sha256((root/'validator'/rel).read_bytes()).hexdigest();assert h==s['source']['file_sha256'][rel]
 a['source_integrity_local'][rel]={'sha256':h,'matches_pinned_browser_recovery_hash':True}
a['source_integrity_local']['limitations']='git ls-remote failed exit 128 self-signed certificate; no security bypass. Prior recovered local source matches five expected hashes. Original Lean source now fully readable in GitHub pinned code textarea, 6946 lines matching UI metadata, 281060 Unicode characters, no truncation marker; no complete source byte copy in local checkout, no commit-object cryptographic verification.'
a['source']['original_lean_browser_complete_readable']=True
a['source']['lean_source_complete']=False # refers to local file only
a['source']['original_lean_source_access_note']='Pinned original source complete readable browser code textarea; local Lean is generated copy, not same original file.'
a['source']['fresh_git_attempt']='git ls-remote https://github.com/P-Srikanthan/slrc-counterexamples.git HEAD failed exit128: SSL certificate problem: self-signed certificate in certificate chain; no bypass.'
a['lean']={'original_source_url':'https://github.com/P-Srikanthan/slrc-counterexamples/blob/d7c741cc468fefcb709464b2ff012b6a2d88daf9/lean/SLRC_Verified.lean','original_lean_source_complete_browser':True,'original_lean_source_complete_local':False,'original_source_characters':281060,'original_source_lines':6946,'browser_metadata':'299 KB, 6946 lines, 6859 LOC','original_source_no_truncation_marker':True,'original_literal_data_checks':lit,'original_lean_radii_independent_local_rechecks':original_radii_rechecks,'original_json_comparison':{'records':22,'all_v_and_shifts_match':True,'all_chain_metadata_match':True,'radiuses_differ_n':[x['n'] for x in mis],'json_all_integers_safe_for_browser_integer_parsing':True,'json_chars':27910,'json_lines':2331},'static_admission_tokens':{'sorry_admit_native_decide_only_occurrence':'header comment Zero Mathlib dependencies. Zero `sorry`. Zero `native_decide`.','explicit_axiom_declarations':0},'print_axioms_commands':[f"#print axioms SLRC.{x['name']}_valid" for x in lit]+['#print axioms SLRC.cert_sound_all_rat'],'browser_literal_check_source':(here/'original_lean_literal_check.js').read_text(),'generation_exit':None,'generation_reason':'No new strict certificate; prior generated Lean proof copies preserved.','Lean_exit':127,'baseline_Lean_exit':127,'Lean_command':'cd validator && lean lean/SLRC_Verified.lean','Lean_log':(here/'lean.log').read_text(),'theorem_axiom_output':None,'soundness_axiom_output':None,'kernel_verified':False,'note':'Original Lean literal interval check is exact arithmetic, not a Lean kernel run. Baseline JSON uses different strict radii in 12 records; all both sets independently passed. Extra n7 record outside baseline and target, not counted.'}
a['baseline_repo_verification_log']=(here/'baseline.log').read_text();a['baseline_repo_exit']=0
a['literature']=dict(p['literature'],fresh_source_check='https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/source-check/',fresh_source_summary='External source reports remaining 58–62,68–78,85–94 and credits earlier published n43–57,63–67,79–84. Pinned manuscript and README agree on formulation; Poliakova n≥95 as stated in literature. Primary arXiv open failed in this run but source check corroborates.')
a['logs']={'audit':(here/'audit.log').read_text(),'baseline':(here/'baseline.log').read_text(),'lean':(here/'lean.log').read_text()}
a['next_action']=['Validate n94 when a complete raw trial is available.','Prioritize 58–62,68–78,85–94; equality returned at the first boundary of an open-interval test is not proof of exact equality. In all 127 trial configurations the closed threshold coverage failed and there is a positive gap.','Do not count previously known cases as novel; no Lean kernel or theorem axiom output until executable available.']
a['completion_note']='Audit completed independently; latest solver run reviewed, all 127 distinct new trials rejected, positive control alias passes, no new strict targets. Pinned original Lean file browser complete and its literal intervals independently checked using BigInt, not a Lean kernel proof. No remote changes.'
f=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0539IST_05.json'
f.write_text(json.dumps(a,separators=(',',':'),ensure_ascii=False));print('checkpoint',f.name,f.stat().st_size,flush=True)
assert a['prior_audit_preservation']['preserved_exactly']
