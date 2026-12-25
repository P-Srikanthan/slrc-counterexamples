from pathlib import Path
import sys,json,math,hashlib,collections,subprocess,shutil
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent;here=root/'run12'
sys.path[:0]=[str(root/'run6'),str(root/'run/solver_src'),str(root/'run2')]
from threshold_screen import screen
from exact_verifier import check_cover_exact
from verify_positive import check
sid='20261225T1222IST_12'
ps=root/'SLRC_SOLVER_CHECKPOINT_20261225T1113IST_11.json';pv=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T1137IST_11.json'
old=json.load(open(ps));val=json.load(open(pv));confirmed=val['confirmed_target_dimensions'];remaining=val['remaining_target_dimensions']
def lines(f):
 p=here/f
 return [json.loads(x) for x in p.read_text().splitlines() if x.strip()] if p.exists() else []
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,o):Path(p).write_text(json.dumps(o,separators=(',',':'),ensure_ascii=False))
def ident(c,rad=False):
 z=[c['n'],sorted((a,str(F(b,d)%1)) for a,b,d in zip(c['v'],c['s_num'],c['s_den']))]
 if rad:z.append(str(F(c['delta_num'],c['delta_den'])))
 return hashlib.sha256(json.dumps(z,separators=(',',':')).encode()).hexdigest()
def radius(c):return F(c['delta_num'],c['delta_den'])
one=lines('one_free_results.jsonl');pair=lines('complete_pair_results.jsonl');frozen=lines('frozen_extend_results.jsonl');op=lines('open_exact_results.jsonl')+lines('open_new_seed_results.jsonl');opair=lines('open_pair_results.jsonl');refine=lines('new_seed_refine_results.jsonl');exact=lines('exact_improvements.jsonl')
methods=collections.defaultdict(list)
def put(m,j,c,i):
 if c is not None:methods[m].append(dict(n=c['n'],seed=j.get('seed'),mode=j.get('mode'),iteration=i,certificate=c,approx_gamma=float(radius(c))))
for m,rows in [('exact_one_free',one),('whole_menu_pair',pair),('exact_frozen_extension',frozen),('open_threshold_single',op),('open_threshold_pair',opair),('new_seed_joint_refinement',refine)]:
 for j in rows:
  for i,x in enumerate(j['results']):
   put(m+'_raw',j,x.get('certificate'),i);put(m+'_SLP',j,x.get('polished_certificate'),i)
for i,j in enumerate(exact):put('rational_exact_maximum',j,j.get('certificate'),i)
screens=[];cache={};best={};eq={};strict={};archive={};prior_phase={ident(a['raw']) for a in val['audit_records']};derived=[]
for m,rows in methods.items():
 for x in rows:
  c=x['certificate'];n=c['n'];r=radius(c);i=ident(c)
  if i not in cache:cache[i]=screen(c)
  z=cache[i];screens.append(dict(n=n,method=m,seed=x['seed'],iteration=x['iteration'],phase_vector_sha256=i,field='certificate',**z))
  if z.get('exact_equality'):eq[i]=dict(c,delta_num=1,delta_den=n+1,exact_cover=True,disproves_up_to=n-1,exact_gamma_witness_t=z['falsification_time'])
  if z['open_target_cover']:
   if not(c.get('exact_cover') and r<F(1,n+1)):
    v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];tau=F(1,n+1)
    for k in range(1,201):
     rr=tau*(1-F(1,2**k));ok,iv,_=check_cover_exact(v,s,rr)
     if ok:c=dict(c,delta_num=rr.numerator,delta_den=rr.denominator,disproves_up_to=math.ceil(1/rr)-2,exact_cover=True,num_intervals=len(iv));r=rr;derived.append(c);break
    else:raise AssertionError('strict radius extraction failed')
  if c.get('exact_cover') and r<F(1,n+1):
   vv=check(c);k=ident(c,True)
   archive.setdefault(k,dict(certificate_id=k,certificate=c,origin='own_search',sources=[],status='SOLVER-PASS-exact; independent validator pending'))['sources'].append(f'{m}:{x["seed"]}:{x["iteration"]}')
   if n not in strict or r<radius(strict[n]):strict[n]=c
  if c.get('exact_cover') and (n not in best or r<radius(best[n]['certificate'])):best[n]=dict(n=n,approx_gamma=float(r),threshold=str(F(1,n+1)),method=m,seed=x['seed'],certificate=c)
proof=[dict(origin='own_search',certificate=c,verification=check(c)) for n,c in sorted(strict.items())]
chain=[]
for n,c in sorted(strict.items()):
 r=radius(c)
 for m in range(n+1,min(94,math.ceil(1/r)-2)+1):
  extra=list(range(max(c['v'])+1,max(c['v'])+1+m-n));d=dict(c,n=m,v=c['v']+extra,s_num=c['s_num']+[0]*len(extra),s_den=c['s_den']+[1]*len(extra),exact_gamma_witness_t=None,max_v=max(extra));z=check(d)
  chain.append(dict(origin='own_search_chain',source_n=n,added_speeds=extra,added_shifts=['0']*len(extra),certificate=d,verification=z))
  archive[ident(d,True)]=dict(certificate_id=ident(d,True),certificate=d,origin='own_search_chain',sources=[f'chain {n}->{m}'],status='SOLVER-PASS-exact; independent validator pending')
pending=sorted((set(strict)|{x['certificate']['n'] for x in chain})-set(confirmed))
rawfile=root/f'SLRC_SOLVER_CHECKPOINT_{sid}_CERTIFICATES.json';dump(rawfile,list(strict.values())+[x['certificate'] for x in chain])
diag=[]
for n,a in sorted(best.items()):
 c=a['certificate'];z=cache[ident(c)];d=dict(n=n,method=a['method'],seed=a['seed'],threshold=str(F(1,n+1)),certificate=c,closed_target_cover=z['closed_target_cover'])
 if not z['open_target_cover']:d.update(attaining_or_falsifying_time=z['falsification_time'],distance_at_time=z['distance_at_time'],status='EXACT-THRESHOLD-EQUALITY; not strict' if z['closed_target_cover'] else 'NOT-COUNTEREXAMPLE; positive gap at threshold')
 else:d.update(status='strict threshold open cover passed')
 diag.append(d)
gb={a['n']:a for a in old['global_best_numerical_diagnostics']};improvements=[]
for n,a in best.items():
 if n not in gb or radius(a['certificate'])<radius(gb[n]['certificate']):
  improvements.append(dict(n=n,previous=str(radius(gb[n]['certificate'])) if n in gb else None,current=str(radius(a['certificate']))));gb[n]=a
base=json.load(open(root/'validator/data/certificates_18_to_41.json'));basechains=[]
for n,m,w in [(22,23,31),(25,26,37)]:
 c=next(x for x in base if x['n']==n);d=dict(c,n=m,v=c['v']+[w],s_num=c['s_num']+[0],s_den=c['s_den']+[1],max_v=w);basechains.append(dict(source_n=n,certificate=d,added_speeds=[w],added_shifts=['0'],verification=check(d)))
c=next(x for x in base if x['n']==41);v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];g=F(3801,160000);t=F(237889,1440000);assert check_cover_exact(v,s,g)[0] and min(min(z,1-z) for z in [(a+w*t)%1 for a,w in zip(s,v)])==g
baseline_details=dict(chains=[dict(n=z['certificate']['n'],added_speed=z['added_speeds'][0],shift='0',strict_margin=z['verification']['strict_margin']) for z in basechains],n41_cert_radius='119/5000',n41_exact_gamma=str(g),n41_attaining_time=str(t),n43_threshold='1/44',n41_eligible_chain_to_n43=False)
lean=dict(Lean_command='lean --version',Lean_exit=127,Lean_output='lean: command not found',kernel_verified=False,theorem_axiom_output=None,soundness_axiom_output=None,generation_exit=None,generation_reason='No new strict certificate')
if proof:
 h=here/'lean_build'
 for d in ['data','src','lean']:(h/d).mkdir(parents=True,exist_ok=True)
 for fn in ['exact_verifier.py','gen_lean.py','build_lean.py']:shutil.copy2(root/'validator/src'/fn,h/'src'/fn)
 dump(h/'data/certificates_18_to_41.json',[x['certificate'] for x in proof+chain]);p=subprocess.run(['python','src/build_lean.py'],cwd=h,capture_output=True,text=True);lean.update(generation_exit=p.returncode,generation_output=p.stdout+p.stderr)
 if p.returncode==0:lean['generated_lean_source']=(h/'lean/SLRC_Verified.lean').read_text()
prior=old['prior_inventory'];prior['solver_checkpoints'].append(dict(name=ps.name,library_id='libfile_220ba7c96038819186dd868db664efcc',sha256=sha(ps),counts=old['counts']));prior['validator_checkpoints'].append(dict(name=pv.name,library_id='libfile_67e712e82eb0819198bda0e52a9a6a93',sha256=sha(pv),target_confirmed=confirmed,target_status_counts=val['target_status_counts']));rr=root/'SLRC_SOLVER_CHECKPOINT_20261225T1113IST_11_CERTIFICATES.json';prior['prior_raw_certificate_files'].append(dict(name=rr.name,library_id='libfile_b53725d0bd788191abe35417fbba39d8',sha256=sha(rr)))
counts=dict(one_free_requested_jobs=92,one_free_completed_jobs=len(one),one_free_strict_jobs=sum(j['mode']==0 for j in one),one_free_strict_speed_tests=sum(x['speed_tests'] for j in one if j['mode']==0 for x in j['stats']),relaxed_radius_jobs=sum(j['mode']==1 for j in one),relaxed_radius_speed_tests=sum(x['speed_tests'] for j in one if j['mode']==1 for x in j['stats']),frozen_relaxed_requested_jobs=38,frozen_relaxed_completed_jobs=len(frozen),pair_requested_jobs=95,pair_completed_jobs=len(pair),pair_phase_masks=sum(s['options'] for j in pair for s in j['steps']),pair_finite_infeasible=sum(not j['steps'][-1]['feasible'] for j in pair),open_single_requested_jobs=106,open_single_completed_jobs=len(op),open_single_replacement_seed_vectors=sum(j['mode']==0 for j in op),open_single_replacement_fixed_contexts=sum(len(j['stats']) for j in op if j['mode']==0),open_single_replacement_speed_tests=sum(x['speed_tests'] for j in op if j['mode']==0 for x in j['stats']),open_single_extension_seed_vectors=sum(j['mode']==1 for j in op),open_single_extension_speed_tests=sum(x['speed_tests'] for j in op if j['mode']==1 for x in j['stats']),open_single_cap_truncations=sum(x['cap_truncated'] for j in op for x in j['stats']),open_pair_requested_jobs=95,open_pair_completed_jobs=len(opair),open_pair_phase_masks=sum(s['options'] for j in opair for s in j['steps']),open_pair_finite_infeasible=sum(not j['steps'][-1]['feasible'] for j in opair),refine_requested_jobs=12,refine_completed_jobs=len(refine),refine_gradient_calls=sum(x.get('calls',0) for j in refine for x in j['results']),all_trial_vectors=sum(map(len,methods.values())),exact_screen_distinct_phase_vectors=len(cache),exact_screen_distinct_phase_vectors_not_in_prior_validator_archive=sum(i not in prior_phase for i in cache),exact_threshold_closed_gap_distinct=sum(not z['closed_target_cover'] for z in cache.values()),exact_equality_distinct_vectors=len(eq),exact_equality_dimensions=sorted({c['n'] for c in eq.values()}),open_target_strict_distinct=sum(z['open_target_cover'] for z in cache.values()),unique_strict_records=len(archive),independently_verified_dimensions=len(confirmed),new_target_dimensions_pending=len(pending),best_bound_improvements=improvements)
source=old['source'].copy();matches={}
for k,h in source['file_sha256'].items():
 for p in [root/'validator'/k,root/'run/solver_src'/Path(k).name,root/'run/rebuild'/k,here/'pinned_browser'/k]:
  if p.exists():matches[str(p.relative_to(root))]=dict(sha256=sha(p),matches_pinned_browser_recovery_hash=sha(p)==h)
source.update(fresh_git_attempt="git clone --no-checkout https://github.com/P-Srikanthan/slrc-counterexamples baseline: fatal SSL certificate problem: self-signed certificate in certificate chain; no security bypass",current_baseline_run=(here/'baseline.log').read_text(),fresh_baseline_details=baseline_details,source_integrity_local=matches,fresh_baseline_command='cd validator && python src/verify_all.py (exit 0; all 24 dimensions)',runtime_current=(here/'runtime.log').read_text(),fresh_browser_read=dict(commit=source['commit'],README='Pinned GitHub blob opened and preview and 4963-character source textarea read. Confirmed 22 certs covering 24 dims, theorem and chains.',paper='Pinned paper/main.tex blob opened, textarea 17572 characters; title, abstract, theorem, pairwise disjointness and conclusion inspected (prior recovery hash retained, no full local original file this run).',requirements='Pinned requirements.txt: numpy>=1.26, scipy>=1.12, torch>=2.2',lean='Previous validator read original full pinned Lean code; local Lean file is regenerated from JSON only, no Lean runtime. No original full bytes checkout. Local recovered source hashes match baseline except intentional SLP docstring fix and regenerated Lean.'))
literature=old['literature'].copy();literature.update(fresh_source_check_20261225='https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/source-check/ ; external published 18–57, 81/84 source check; current independent validator confirms 26 target dimensions incl other attributed and own cases. No originality or novelty claim for imports.',fresh_Poliakova_source='https://arxiv.org/abs/2609.23952 ; distinct positive speeds, arbitrary shifts, E_n>=1 for n>=95; n>=95 excluded')
out=dict(schema='SLRC solver checkpoint v12',run_id=sid,project=old['project'],target_dimensions=list(range(43,95)),source=source,prior_inventory=prior,validator_status=dict(independently_verified_target_dimensions=confirmed,reported_independently_verified_count=len(confirmed),new_candidates_awaiting_validator=pending,latest_validator_trial_status=val['summary']),solver_verified_strict_new_dimensions=pending,external_attributed_strict_dimensions=[],target_remaining_without_validator_confirmation=remaining,target_remaining_without_solver_or_imported_candidate=sorted(set(remaining)-set(pending)),counts=counts,new_certificates=list(strict.values()),external_certificates=[],known_control_search_certificates=[],candidate_certificates=list(archive.values()),raw_compatible_certificate_file=rawfile.name,raw_compatible_certificate_sha256=sha(rawfile),new_chained_dimensions=[x['certificate']['n'] for x in chain],explicit_chains=basechains,preliminary_solver_exact_proofs=dict(strict_best=proof,explicit_new_chains=chain,baseline_explicit_chains=basechains),methods=dict(methods),one_free_jobs=one,complete_pair_jobs=pair,frozen_extension_jobs=frozen,open_threshold_single_jobs=op,open_threshold_pair_jobs=opair,new_seed_refinement_jobs=refine,exact_maximum_improvements=exact,tangent_local_order_jobs=[],maximum_bottleneck_cycle_jobs=[],exact_pair_cegar_jobs=pair,exact_triple_cegar_jobs=[],whole_family_recombination_jobs=[],modular_mutation_jobs=[],exact_attainment_dual_bounds=[],dual_targeted_jobs=[],rule_job_logs=[],best_numerical_diagnostics=list(best.values()),global_best_numerical_diagnostics=list(gb.values()),exact_threshold_falsification_diagnostics=diag,all_trial_exact_threshold_screen=screens,best_exact_gamma_diagnostics=list({c['n']:c for c in eq.values()}.values()),exact_equality_witnesses=list(eq.values()),compact_rational_certificates=[],clean_parameter_archive=[],derived_certificates=derived,literature=literature,lean=lean,logs={p.name:p.read_text() for p in sorted(here.glob('*.log'))},reproduction_scripts={p.name:p.read_text() for p in sorted(here.glob('*.py'))},next_work=['Use new n75 and n76 rational improvements as warm starts; adapt structural velocity substitutions and larger neighborhoods rather than repeating proven frozen single-runner or finite-menu pair searches.','Independently reproduce all strict-open-threshold frozen exclusion checks and exact non-counterexample maxima; do not generalize to coordinated shifts/speeds.','Try larger multi-runner open-threshold CEGAR with adaptive menus and exact residual singleton contacts, and direct smooth family search for n58,62,68,72,74–78,90–94.'])
out['execution_evidence']=dict(one_free='Exact integer arc intersections at radius tau-1e-10 for each removed runner. Necessary bound w(b-a)<=2r from largest residual gap, all speed tests reported. Relaxed radius completions SLP numerical optimization, exact coverage checks.',open_single='Strict-open threshold method: complement of union of open bands is finite closed intervals, singleton contacts included. New single runner must cover each entire component strictly: phase s in open circular (-tau-wa,tau-wb); necessary strict w(b-a)<2tau. Exact integer cell-midpoints represent every feasible open phase cell. All positive speeds up to necessary bound tested; cap_truncated is false for every completed context. This excludes all possible strict radii for these exact frozen sets only. No global nonexistence or independent verification implied.',complete_pair='All phase masks at rational finite witness points for every speed in finite menu (distinct speed enforced). Exact bitset complement index; infeasibility excludes only tested frozen set/menu at selected radius. All point sets/raw frozen vectors saved.',open_pair='Open threshold finite constraints with interval endpoints and singleton contacts and exact mask sweep of open cells, exhaustive entire finite menu; no arbitrary epsilon. If no pair exists for finite points no strict cover of whole circle possible for this frozen context/menu; not global impossibility.',frozen='Exact one-added-runner completion at requested strict radius and relaxed levels, subset completed before termination due expensive high velocity SLP. All 38 frozen seed contexts also completed with stronger open_single check.',refine='CPU joint gap loss on newly improved n75 and n76 seeds, structured distinct velocity replacements, repository SLP and exact rational checking; not GPU or Lean.',validation='Exact threshold gap screen on every retained raw vector, separate solver-side exact proof check if strict. Raw vectors and all reproducible scripts included. Independent validator pending any new bounds or strict results.')
f=root/f'SLRC_SOLVER_CHECKPOINT_{sid}.json';dump(f,out);print(f.name,f.stat().st_size,rawfile.name,rawfile.stat().st_size);print(json.dumps(counts,indent=2));print('pending',pending)
