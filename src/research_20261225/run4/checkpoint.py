from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,collections,datetime
root=Path(__file__).resolve().parent.parent;here=root/'run4'
def load(path):return json.loads(Path(path).read_text())
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def lines(path):return [json.loads(l) for l in Path(path).read_text().splitlines() if l.strip()]
def dump(path,obj):Path(path).write_text(json.dumps(obj,separators=(',',':'),ensure_ascii=False))
prior_solver=root/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03.json'
prior_val=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0337IST_03.json'
old=load(prior_solver);val=load(prior_val);confirmed=val['confirmed_target_dimensions']
methods={k:lines(here/(k+'_results.jsonl')) for k in ['continuous','seed','milp','mv2_seed']}
proof=load(here/'proofs.json')
own=[x['certificate'] for x in proof if x['origin']=='own_search']
external=[x['certificate'] for x in proof if x['origin']=='external']
chained=[x for x in proof if x['origin'].endswith('_chain')]
archive={}
def add(c,source,origin):
 assert F(c['delta_num'],c['delta_den'])<F(1,c['n']+1)
 assert len(c['v'])==len(set(c['v']))==len(c['s_num'])==len(c['s_den'])==c['n'] and min(c['v'])>0
 key=json.dumps([c['n'],sorted((a,str(F(b,d)%1)) for a,b,d in zip(c['v'],c['s_num'],c['s_den'])),str(F(c['delta_num'],c['delta_den']))],separators=(',',':'))
 ident=hashlib.sha256(key.encode()).hexdigest()
 if ident not in archive:archive[ident]=dict(certificate_id=ident,sources=[],origin=origin,certificate=c,status='SOLVER-PASS-exact; independent validator pending')
 archive[ident]['sources'].append(source)
for k,rows in methods.items():
 for x in rows:
  c=x['certificate']
  if c.get('exact_cover') and F(c['delta_num'],c['delta_den'])<F(1,c['n']+1):add(c,f'{k} seed {x["seed"]}','own_search')
for x in proof:add(x['certificate'],x['origin']+' exact proof',x['origin'])
rawfile=root/'SLRC_SOLVER_CHECKPOINT_20261225T0416IST_04_CERTIFICATES.json'
dump(rawfile,own+external+[x['certificate'] for x in chained])
records=list(archive.values());ns=sorted({c['n'] for c in own});extns=sorted({c['n'] for c in external});pending=sorted(set(ns+extns+[x['certificate']['n'] for x in chained])-set(confirmed))
counts={'continuous_seeded_runs':len(methods['continuous']),'continuous_phase_event_sweeps':sum(x['phase_event_sweeps'] for x in methods['continuous']),'continuous_coordinate_updates':sum(x['coordinate_updates'] for x in methods['continuous']),'continuous_pair_moves':sum(x['pair_moves'] for x in methods['continuous']),'continuous_accepted_pair_moves':sum(x['accepted_pair_moves'] for x in methods['continuous']),'milp_seeded_jobs':len(methods['milp']),'milp_iterations':sum(len(x['iterations']) for x in methods['milp']),'milp_status_counts':dict(collections.Counter(str(i['status']) for x in methods['milp'] for i in x['iterations'])),'unique_strict_records':len(records),'own_distinct_strict_dimensions':len(ns),'imported_distinct_strict_dimensions':len(extns),'total_submitted_new_target_dimensions_pending':len(pending)}
for k in ['seed','mv2_seed']:
 u={x['seed']:x for x in methods[k]};counts.update({k+'_jobs':len(u),k+'_SLP_trials':len(methods[k]),k+'_phase_options':sum(x['phase_options'] for x in u.values()),k+'_coordinate_sweeps':sum(x['coordinate_sweeps'] for x in u.values())})
best={}
for method,rows in methods.items():
 for x in rows:
  n=x['n'];g=x['approx_gamma']
  if n not in best or g<best[n]['approx_gamma']:best[n]=dict(n=n,approx_gamma=g,threshold=str(F(1,n+1)),method=method,seed=x['seed'],certificate=x['certificate'])
source=old['source'].copy();source.update(fresh_git_attempt=(here/'git.log').read_text(),source_integrity_local=val['source_integrity_local'],current_baseline_run=(here/'baseline.log').read_text(),fresh_baseline_command='cd validator && python src/verify_all.py (exit 0; 24/24)',runtime_current='CPU only; C++17, NumPy/SciPy (HiGHS MILP); torch and GPU unavailable, Lean executable absent. Prior corrected local SLP copy reused; original repository untouched.')
leanfile=here/'lean_build/lean/SLRC_Verified.lean';leancheck=load(here/'lean_check.json');leanrows=load(here/'lean_build/data/certificates_18_to_41.json')
lb=[]
for c,z in zip(leanrows,leancheck['generated_data']):
 r=F(z['radius']);d=dict(c,delta_num=r.numerator,delta_den=r.denominator,exact_gamma_witness_t=None);lb.append(dict(certificate=d,verification=z))
allproof={'strict_best':[x for x in proof if x['origin']=='own_search'],'external_attributed':[x for x in proof if x['origin']=='external'],'explicit_new_chains':chained,'baseline_explicit_chains':old['explicit_chains'],'lean_generated_bounds':lb}
prior=old['prior_inventory'];prior['solver_checkpoints'].append({'name':prior_solver.name,'library_id':'libfile_63662dba31608191bb123414b4f9ecac','sha256':sha(prior_solver),'counts':old['counts']})
prior['validator_checkpoints'].append({'name':prior_val.name,'library_id':'libfile_2a2289bd82fc81918dafa85a2903526a','sha256':sha(prior_val),'target_confirmed':confirmed,'target_status_counts':val['target_status_counts']})
prior['prior_raw_certificate_files']=[prior['prior_raw_certificate_file'],{'name':'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03_CERTIFICATES.json','library_id':'libfile_1a0724b186888191b2e5bade3abbc31d','sha256':sha(root/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03_CERTIFICATES.json')}]
out=dict(schema='SLRC solver checkpoint v4',run_id='20261225T0416IST_04',project='SLRC paper: Shreyas Narayanan, Prahalad Srikanthan, Abhishek Sekar',target_dimensions=list(range(43,95)),source=source,prior_inventory=prior,validator_status={'independently_verified_target_dimensions':confirmed,'reported_independently_verified_count':len(confirmed),'new_candidates_awaiting_validator':pending},solver_verified_strict_new_dimensions=ns,external_attributed_strict_dimensions=extns,target_remaining_without_validator_confirmation=[n for n in range(43,95) if n not in confirmed],target_remaining_without_solver_or_imported_candidate=[n for n in range(43,95) if n not in set(confirmed+pending)],counts=counts,new_certificates=own,external_certificates=external,candidate_certificates=records,raw_compatible_certificate_file=rawfile.name,raw_compatible_certificate_sha256=sha(rawfile),new_chained_dimensions=[x['certificate']['n'] for x in chained],explicit_chains=old['explicit_chains']+chained,preliminary_solver_exact_proofs=allproof,methods=methods,best_numerical_diagnostics=[best[n] for n in sorted(best)],exact_threshold_falsification_diagnostics=load(here/'diagnostics.json'),best_exact_gamma_diagnostics=own+external,compact_rational_certificates=[],clean_parameter_archive=[],literature=old['literature'],lean={'generation_command':'python src/build_lean.py on copy','generation_exit':0,'Lean_command':'lean lean/SLRC_Verified.lean','Lean_exit':127,'Lean_output':'lean: command not found','source_sha256':sha(leanfile),'source_text':leanfile.read_text(),'data_recheck':leancheck['generated_data'],'static_tokens':leancheck['static_tokens'],'theorem_axiom_output':None,'soundness_axiom_output':None,'note':'Generated only; no kernel check. All radii in generated Lean data rechecked by two exact solver-side methods.'},logs={f.name:f.read_text() for f in sorted(here.glob('*.log'))},reproduction_scripts={f.name:f.read_text() for f in sorted(here.glob('*.py')) if f.name!='checkpoint.py'},cpp_source={f.name:f.read_text() for f in here.glob('*.cpp')},external_source_raw={'Cinna_Davis_43_57':load(here/'external_43_57.json'),'MV2_source_transcription':(here/'check_mv2.py').read_text()},next_work=['Independent validator: test 19 attributed imports against raw rational values and verify strict margin; count only after independent audit.','Prioritize unresolved literature-reported 58–62, 68–78, 85–94, including near-threshold 59/61/62/71/85/86. Avoid repeating run04 continuous two-runner beam, simple multi-insertion or MILP trust-box searches without material structural change.','Explore base six-for-five gadget substitutions with additional gains, exact CEGAR over discrete phase-rule menus, and new non-nested speed families.','Recover complete pinned repository and Lean 4.19.0 without bypass.'])
out['literature'].update({'Cinna_Davis_43_57_pinned_file':'https://github.com/1337isnot1337/solved-conjectures/blob/26454023de601b52ae5da756e1ec4b90bdf1e2ab/results/shifted-lonely-runner-counterexamples/certificates.json','Cinna_Davis_43_57_attribution':'@aadrianvv 43–54; @tomdif 55–57; Cinna Davis research collection.','MV2_79_80_82_83_attribution':'MV2, Munim, Inc.; CC BY 4.0; previously published six-for-five gadget.','qualification':'All 19 imported records are already reported publicly, not discoveries by this solver. Current own searches yielded no strict new dimension unless listed explicitly in new_certificates. Poliakova arXiv:2609.23952 establishes n>=95. No claim of novelty or global optimality. Literature unresolved list is bounded search, not proof of absence.'})
out['execution_evidence']={'exact_interval_cover':'Repository greedy rational cover + separate scaled integer event sweep for every preferred strict proof; open cover fails at exact radius and direct rational attaining point evaluation verifies equality. All shifts and distinct positive speeds admissible; period 1.','continuous_note':'Continuous uncovered measure, folded phase-event sweep and two-runner reinsert beam using floating arithmetic for heuristic search only. Rounded vectors tested exactly. Accepted pair moves not necessarily distinct speed changes.','seed_note':'Five retained beam candidates per job subject to actual output count; SLP with external n56/57 and n82/83 warm starts explicitly credited; not original discovery.','MILP_note':'Adaptive point constraints, finite trust boxes, HiGHS floating solver; statuses and infeasibility only apply to particular trust box/finite problem, not entire dimension.','threshold_diagnostics':'Exact failing point at target radius is a rejection of this particular rational vector, not of the dimension.','chaining':'Baseline n22→23 with added speed31 shift0; n25→26 added37 shift0; previously separately verified. No unwarranted extension applied; exact bound tested at each higher dimension.'}
fn=root/'SLRC_SOLVER_CHECKPOINT_20261225T0416IST_04.json';dump(fn,out)
print(fn.name,fn.stat().st_size,rawfile.name,rawfile.stat().st_size);print('counts',counts,'own',ns,'external',extns,'pending',pending,'confirmed',confirmed)
