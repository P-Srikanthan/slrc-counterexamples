from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,collections,re
root=Path(__file__).resolve().parent.parent;here=root/'run3'
def load(path):return json.loads(Path(path).read_text())
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def lines(path):return [json.loads(l) for l in Path(path).read_text().splitlines() if l.strip()]
def dump(path,obj):Path(path).write_text(json.dumps(obj,indent=2))
prior_solver=root/'SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02.json'
prior_val=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0243IST_02.json'
old=load(prior_solver);val=load(prior_val);confirmed=val['confirmed_target_dimensions']
methods={k:lines(here/(k+'_results.jsonl')) for k in ['anneal','structural','micro','insert']}
proof=load(here/'proofs.json')
own=[x['certificate'] for x in proof if x['origin']=='own_search']
external=[x['certificate'] for x in proof if x['origin']=='external']
chained=[x for x in proof if x['origin'].endswith('_chain')]
compact=[load(here/'n65_compact.json')] if (here/'n65_compact.json').exists() else []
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
  if c['exact_cover'] and F(c['delta_num'],c['delta_den'])<F(1,c['n']+1):add(c,f'{k} seed {x["seed"]}','own_search')
  for j,st in enumerate(x.get('stages',[])):
   c=st['certificate']
   if c['exact_cover'] and F(c['delta_num'],c['delta_den'])<F(1,c['n']+1):add(c,f'{k} seed {x["seed"]} stage {j}','own_search')
for x in proof:add(x['certificate'],x['origin']+' exact proof',x['origin'])
for c in compact:add(c,'n65 rational snap','own_search')
rawfile=root/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03_CERTIFICATES.json'
dump(rawfile,own+external+compact+[x['certificate'] for x in chained])
records=list(archive.values());ns=sorted({c['n'] for c in own});extns=sorted({c['n'] for c in external});pending=sorted(set(ns+extns+[x['certificate']['n'] for x in chained])-set(confirmed))
counts={'anneal_seeded_runs':len(methods['anneal']),'anneal_stages':sum(len(x['stages']) for x in methods['anneal']),'anneal_phase_option_sweeps':sum(a['phase_option_sweeps'] for x in methods['anneal'] for a in x['stages']),'anneal_accepted_speed_swaps':sum(a['accepted_speed_swaps'] for x in methods['anneal'] for a in x['stages']),'structural_SLP_trials':len(methods['structural']),'structural_distinct_job_seeds':len({x['seed'] for x in methods['structural']}),'micro_seeded_runs':len(methods['micro']),'micro_stages':sum(len(x['stages']) for x in methods['micro']),'micro_phase_option_sweeps':sum(a['stats'][3] for x in methods['micro'] for a in x['stages']),'insert_SLP_trials':len(methods['insert']),'unique_strict_records':len(records),'own_distinct_strict_dimensions':len(ns),'imported_distinct_strict_dimensions':len(extns),'total_submitted_new_target_dimensions_pending':len(pending)}
best={}
for method,rows in methods.items():
 for x in rows:
  n=x['n'];g=x['approx_gamma']
  if n not in best or g<best[n]['approx_gamma']:best[n]=dict(n=n,approx_gamma=g,threshold=str(F(1,n+1)),method=method,seed=x['seed'],certificate=x['certificate'])
# Only exact positive records called proved; nonpositive numerical results are search diagnostics, not proofs of infeasibility.
source=old['source'].copy();source.update(fresh_git_attempt='Fresh git ls-remote returned exit 128, SSL certificate problem: self-signed certificate in certificate chain; no bypass. Reused previously browser-recovered pinned public source files; not a commit-object-verified checkout.',source_integrity_local=val['source_integrity_local'],current_baseline_run=(root/'validator/baseline_log.txt').read_text(),fresh_baseline_command='cd validator && python src/verify_all.py (exit 0; 24/24)',runtime_current='CPU only; C++ g++ -O3 -std=c++17, NumPy/SciPy installed; torch and GPU unavailable, Lean executable absent. Prior corrected local SLP copy reused; original repository untouched.')
leanfile=here/'lean_build/lean/SLRC_Verified.lean';leancheck=load(here/'lean_check.json');leanrows=load(here/'lean_build/data/certificates_18_to_41.json')
lb=[]
for c,z in zip(leanrows,leancheck['generated_data']):
 r=F(z['radius']);d=dict(c,delta_num=r.numerator,delta_den=r.denominator,exact_gamma_witness_t=None)
 lb.append(dict(certificate=d,verification=z))
allproof={'strict_best':[x for x in proof if x['origin']=='own_search'],'external_attributed':[x for x in proof if x['origin']=='external'],'explicit_new_chains':chained,'baseline_explicit_chains':old['explicit_chains'],'lean_generated_bounds':lb}
out=dict(schema='SLRC solver checkpoint v3',run_id='20261225T0318IST_03',project='SLRC paper: Shreyas Narayanan, Prahalad Srikanthan, Abhishek Sekar',target_dimensions=list(range(43,95)),source=source,prior_inventory={'solver_checkpoints':[{'name':'SLRC_SOLVER_CHECKPOINT_20261225T0110IST_01.json','library_id':'libfile_ecf28622957c8191b30c606e520bada7','sha256':sha(root/'SLRC_SOLVER_CHECKPOINT_20261225T0110IST_01.json')},{'name':prior_solver.name,'library_id':'libfile_27dbd53aefd48191b44f11e957117a11','sha256':sha(prior_solver),'counts':old['counts']}],'validator_checkpoints':[{'name':'SLRC_VALIDATOR_CHECKPOINT_20261225T0140IST_01.json','library_id':'libfile_d3684e265a448191a90dbef78027e19f','sha256':sha(root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0140IST_01.json')},{'name':prior_val.name,'library_id':'libfile_b508633ec63c8191aa71a5a3707a6362','sha256':sha(prior_val),'target_confirmed':confirmed,'target_status_counts':val['target_status_counts']}],'prior_raw_certificate_file':{'name':'SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02_CERTIFICATES.json','library_id':'libfile_c0a4dc4c579481918da0912d6dd8e040'},'note':'Append-only inventory references; prior files not changed. Latest Library listing and exact local bytes used before search.'},validator_status={'independently_verified_target_dimensions':confirmed,'reported_independently_verified_count':len(confirmed),'new_candidates_awaiting_validator':pending},solver_verified_strict_new_dimensions=ns,external_attributed_strict_dimensions=extns,target_remaining_without_validator_confirmation=[n for n in range(43,95) if n not in confirmed],target_remaining_without_solver_or_imported_candidate=[n for n in range(43,95) if n not in set(confirmed+pending)],counts=counts,new_certificates=own,external_certificates=external,candidate_certificates=records,raw_compatible_certificate_file=rawfile.name,raw_compatible_certificate_sha256=sha(rawfile),new_chained_dimensions=[x['certificate']['n'] for x in chained],explicit_chains=old['explicit_chains']+chained,preliminary_solver_exact_proofs=allproof,methods=methods,best_numerical_diagnostics=[best[n] for n in sorted(best)],best_exact_gamma_diagnostics=own+external,compact_rational_certificates=compact,clean_parameter_archive=[],literature=old['literature'],lean={'generation_command':'python src/build_lean.py on copy','generation_exit':0,'Lean_command':'lean lean/SLRC_Verified.lean','Lean_exit':127,'Lean_output':'lean: command not found','source_sha256':sha(leanfile),'source_text':leanfile.read_text(),'data_recheck':leancheck['generated_data'],'static_tokens':leancheck['static_tokens'],'theorem_axiom_output':None,'soundness_axiom_output':None,'note':'Generated only; no kernel check. All radii in generated Lean data rechecked by two exact solver-side methods.'},logs={f.name:f.read_text() for f in sorted(here.glob('*.log'))},reproduction_scripts={f.name:f.read_text() for f in sorted(here.glob('*.py')) if f.name!='checkpoint.py'},cpp_source=(here/'anneal.cpp').read_text(),external_source_raw={'Cinna_Davis':load(here/'external_81_84.json'),'MV2_source_transcription':(here/'external_mv2.py').read_text()},next_work=['Independent validator: validate direct own-search and externally attributed vectors separately; cumulative dimensions count only after independent audit.','Prioritize unresolved literature-reported 58–62, 68–78, 85–94; near equality remains at 59/61/62 and 68; no infeasibility claim.','Investigate simultaneous replacement of at least two high even speeds or low-speed rephasing construction rather than same one-runner insertion.','Recover complete pinned repository and Lean 4.19.0, without bypass.'])
out['literature'].update({'external_Cinna_Davis_source':'https://github.com/1337isnot1337/solved-conjectures/blob/main/results/shifted-lonely-runner-counterexamples/new-covers.json','external_MV2_pinned_commit':'194fcdc0fce0aa45a9d18374f7012c4dc49300e3','external_MV2_source':'https://github.com/munimtechnologies/shifted-lonely-runner/tree/194fcdc0fce0aa45a9d18374f7012c4dc49300e3','external_MV2_license':'CC BY 4.0; credit MV2, Munim, Inc.; Ma family/seed, Poliakova rule, Callens predecessor.','qualification':'Already reported n65 and n66 in literature. Own search candidates new to this project, not novel dimensions or first-ever results. External n65,67,81,84 openly attributed; none is an original solver discovery. No global optimum or record claim.'})
out['execution_evidence']={'exact_interval_cover':'Repository greedy rational cover + separate scaled integer event sweep for every preferred strict proof. Exact gamma attained at supplied rational time checked directly. Positive shifts normalized modulo 1; all distinct positive integers; interval cover [0,1], hence by periodicity all real t.','anneal_note':'Integer-bin phase cost on sampled points and adaptive SLP critical point additions are heuristics; their zero costs never constitute proof. Every strict certificate explicitly verified rationally.','structural_note':'Extrapolation and interval ranking use floating heuristics; strict exact certificates preserved separately; nonstrict bounds and searches do not prove nonexistence.','n65_provenance':'Own search anneal seed 260127007 prior to import of MV2 n65; cold follow-up. Same known speed family; no novelty claim.','n66_provenance':'New locally optimized candidate using attributed external n67 seed, not imported n66 record.','chaining':'Baseline n22→23 with added speed31 shift0; n25→26 added37 shift0 separately previously checked. New direct radii cannot be assumed to chain; only explicit added-speed and zero-shift rows count.'}
if not any(c['n']==65 and F(c['delta_num'],c['delta_den'])>=F(1,66) for c in own):out['prior_n65_near_miss']=old['n65_near_miss']
fn=root/'SLRC_SOLVER_CHECKPOINT_20261225T0318IST_03.json';dump(fn,out)
print(fn.name,fn.stat().st_size,rawfile.name,rawfile.stat().st_size)
print('counts',counts,'own',ns,'external',extns,'pending',pending,'confirmed',confirmed)
