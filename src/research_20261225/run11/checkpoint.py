from pathlib import Path
import sys,json,math,hashlib,collections,subprocess,shutil
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent;here=root/'run11'
sys.path[:0]=[str(root/'run6'),str(root/'run/solver_src'),str(root/'run2')]
from threshold_screen import screen
from exact_verifier import check_cover_exact
from verify_positive import check
sid='20261225T1113IST_11'
ps=root/'SLRC_SOLVER_CHECKPOINT_20261225T1019IST_10.json';pv=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T1041IST_10.json'
old=json.load(open(ps));val=json.load(open(pv));confirmed=val['confirmed_target_dimensions'];remaining=val['remaining_target_dimensions']
def lines(name):
 p=here/name
 return [json.loads(x) for x in p.read_text().splitlines() if x.strip()] if p.exists() else []
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,o):Path(p).write_text(json.dumps(o,separators=(',',':'),ensure_ascii=False))
def ident(c,rad=False):
 z=[c['n'],sorted((a,str(F(b,d)%1)) for a,b,d in zip(c['v'],c['s_num'],c['s_den']))]
 if rad:z.append(str(F(c['delta_num'],c['delta_den'])))
 return hashlib.sha256(json.dumps(z,separators=(',',':')).encode()).hexdigest()
def radius(c):return F(c['delta_num'],c['delta_den'])
gap=lines('gap_results.jsonl');beam=lines('beam_results.jsonl');atoms=lines('atom_results.jsonl');walk=lines('atomwalk_results.jsonl');ext=lines('extend_results.jsonl');exactpolish=lines('exact_polish_results.jsonl');extpolish=lines('extend_exact_results.jsonl')
methods=collections.defaultdict(list)
def put(m,j,c,i):
 if c is not None:methods[m].append(dict(n=c['n'],seed=j['seed'],mode=j.get('mode'),iteration=i,certificate=c,approx_gamma=float(radius(c))))
for j in gap:
 put('continuous_gap_raw',j,j['raw_certificate'],0);put('continuous_gap_SLP',j,j['certificate'],0)
for m,rows in [('large_beam',beam),('new_equality_extension',ext)]:
 for j in rows:
  for i,x in enumerate(j['iterations']):
   put(m+'_raw',j,x['raw_certificate'],i);put(m+'_SLP',j,x['certificate'],i)
for j in atoms:put('complete_atom_MILP',j,j.get('certificate'),0)
for j in walk:
 put('complete_atom_walk_raw',j,j.get('raw_certificate'),0);put('complete_atom_walk_SLP',j,j.get('certificate'),0)
for j in exactpolish+extpolish:put('new_seed_exact_cyclic_polish',j,j.get('certificate'),0)
screens=[];cache={};best={};eq={};strict={};archive={};prior_phase={ident(a['raw']) for a in val['audit_records']};derived=[]
for m,rows in methods.items():
 for x in rows:
  c=x['certificate'];n=c['n'];r=radius(c);i=ident(c)
  if i not in cache:cache[i]=screen(c)
  z=cache[i];screens.append(dict(n=n,method=m,seed=x['seed'],iteration=x['iteration'],phase_vector_sha256=i,field='certificate',**z))
  if z.get('exact_equality'):
   eq[i]=dict(c,delta_num=1,delta_den=n+1,exact_cover=True,disproves_up_to=n-1,exact_gamma_witness_t=z['falsification_time'])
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
  if c.get('exact_cover') and (n not in best or r<radius(best[n]['certificate'])):
   best[n]=dict(n=n,approx_gamma=float(r),threshold=str(F(1,n+1)),method=m,seed=x['seed'],certificate=c)
proof=[dict(origin='own_search',certificate=c,verification=check(c)) for n,c in sorted(strict.items())]
chain=[]
for n,c in sorted(strict.items()):
 r=radius(c)
 for m in range(n+1,min(94,math.ceil(1/r)-2)+1):
  extra=list(range(max(c['v'])+1,max(c['v'])+1+m-n));d=dict(c,n=m,v=c['v']+extra,s_num=c['s_num']+[0]*len(extra),s_den=c['s_den']+[1]*len(extra),exact_gamma_witness_t=None);z=check(d)
  chain.append(dict(origin='own_search_chain',source_n=n,added_speeds=extra,added_shifts=['0']*len(extra),certificate=d,verification=z))
  archive[ident(d,True)]=dict(certificate_id=ident(d,True),certificate=d,origin='own_search_chain',sources=[f'chain {n}->{m}'],status='SOLVER-PASS-exact; independent validator pending')
pending=sorted((set(strict)|{x['certificate']['n'] for x in chain})-set(confirmed))
raw=root/f'SLRC_SOLVER_CHECKPOINT_{sid}_CERTIFICATES.json';dump(raw,list(strict.values())+[x['certificate'] for x in chain])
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
 c=next(x for x in base if x['n']==n);d=dict(c,n=m,v=c['v']+[w],s_num=c['s_num']+[0],s_den=c['s_den']+[1]);basechains.append(dict(source_n=n,certificate=d,added_speeds=[w],added_shifts=['0'],verification=check(d)))
lean=dict(Lean_command='cd validator && lean lean/SLRC_Verified.lean',Lean_exit=127,Lean_output=(here/'lean.log').read_text(),kernel_verified=False,theorem_axiom_output=None,soundness_axiom_output=None,generation_exit=None,generation_reason='No new strict certificate')
if proof:
 h=here/'lean_build'
 for d in ['data','src','lean']:(h/d).mkdir(parents=True,exist_ok=True)
 for fn in ['exact_verifier.py','gen_lean.py','build_lean.py']:shutil.copy2(root/'validator/src'/fn,h/'src'/fn)
 dump(h/'data/certificates_18_to_41.json',[x['certificate'] for x in proof+chain]);p=subprocess.run(['python','src/build_lean.py'],cwd=h,capture_output=True,text=True);lean.update(generation_exit=p.returncode,generation_output=p.stdout+p.stderr)
 if p.returncode==0:lean['generated_lean_source']=(h/'lean/SLRC_Verified.lean').read_text()
# Append prior inventory without changing prior checkpoint bytes.
prior=old['prior_inventory'];prior['solver_checkpoints'].append(dict(name=ps.name,library_id='libfile_18d6904dccc481919f4d5a7212b8d248',sha256=sha(ps),counts=old['counts']));prior['validator_checkpoints'].append(dict(name=pv.name,library_id='libfile_98eae9c6cce08191b5ba327e89199050',sha256=sha(pv),target_confirmed=confirmed,target_status_counts=val['target_status_counts']));rr=root/'SLRC_SOLVER_CHECKPOINT_20261225T1019IST_10_CERTIFICATES.json';prior['prior_raw_certificate_files'].append(dict(name=rr.name,library_id='libfile_cf6f49c5d09c8191aeb751158b5839fb',sha256=sha(rr)))
counts=dict(gap_requested_jobs=71,gap_completed_jobs=len(gap),gap_gradient_evaluations=sum(j['calls'] for j in gap),gap_velocity_substitutions=sum(len(j['edits']) for j in gap),beam_requested_jobs=34,beam_completed_jobs=len(beam),beam_phase_fit_calls=sum(int(j['stats'][1]) for j in beam),beam_expanded_nodes=sum(int(j['stats'][2]) for j in beam),beam_polished=sum(len(j['iterations']) for j in beam),extension_requested_jobs=16,extension_completed_jobs=len(ext),extension_phase_fit_calls=sum(int(j['stats'][1]) for j in ext),extension_polished=sum(len(j['iterations']) for j in ext),atom_MILP_requested_jobs=32,atom_MILP_completed_jobs=len(atoms),atom_total_exact_atoms=sum(j['atom_summary']['atoms_examined'] for j in atoms),atom_unique_signature_rows=sum(j['atom_summary'].get('unique_rows',0) for j in atoms),atom_status=dict(collections.Counter(str(j.get('MILP',{}).get('status',j['atom_summary']['status'])) for j in atoms)),atom_walk_requested_jobs=12,atom_walk_completed_jobs=len(walk),atom_walk_moves=sum(j.get('stats',[0,0,0])[2] for j in walk),exact_polish_jobs=len(exactpolish)+len(extpolish),exact_polish_unique_chains=sum(x['unique_chains'] for x in exactpolish+extpolish),all_trial_vectors=sum(map(len,methods.values())),exact_screen_distinct_phase_vectors=len(cache),exact_screen_distinct_phase_vectors_not_in_prior_validator_archive=sum(i not in prior_phase for i in cache),exact_threshold_closed_gap_distinct=sum(not z['closed_target_cover'] for z in cache.values()),exact_equality_distinct_vectors=len(eq),exact_equality_dimensions=sorted({c['n'] for c in eq.values()}),open_target_strict_distinct=sum(z['open_target_cover'] for z in cache.values()),unique_strict_records=len(archive),independently_verified_dimensions=len(confirmed),new_target_dimensions_pending=len(pending),best_bound_improvements=improvements)
source=old['source'].copy();source.update(fresh_git_attempt=(here/'git.log').read_text(),current_baseline_run=(here/'baseline.log').read_text(),fresh_baseline_details=(here/'baseline_detail.log').read_text(),source_integrity_local=val['source_integrity_local'],fresh_baseline_command='cd validator && python src/verify_all.py (exit 0; 24/24)',runtime_current='CPU C++17, NumPy/SciPy HiGHS; torch and Lean unavailable. Prior pinned browser access and source recovery; no authenticated Git checkout. Five critical recovered source hashes match.')
literature=old['literature'].copy();literature['prior_source_check_20261225']='https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/';literature['fresh_pol_check']='https://arxiv.org/abs/2609.23952';literature['prior_fang_check']='https://hexagonmath.org/pdf/2611.01188v1#page=1'
out=dict(schema='SLRC solver checkpoint v11',run_id=sid,project=old['project'],target_dimensions=list(range(43,95)),source=source,prior_inventory=prior,validator_status=dict(independently_verified_target_dimensions=confirmed,reported_independently_verified_count=len(confirmed),new_candidates_awaiting_validator=pending,latest_validator_trial_status=val['summary']),solver_verified_strict_new_dimensions=pending,external_attributed_strict_dimensions=[],target_remaining_without_validator_confirmation=remaining,target_remaining_without_solver_or_imported_candidate=sorted(set(remaining)-set(pending)),counts=counts,new_certificates=list(strict.values()),external_certificates=[],known_control_search_certificates=[],candidate_certificates=list(archive.values()),raw_compatible_certificate_file=raw.name,raw_compatible_certificate_sha256=sha(raw),new_chained_dimensions=[x['certificate']['n'] for x in chain],explicit_chains=old['explicit_chains'],preliminary_solver_exact_proofs=dict(strict_best=proof,explicit_new_chains=chain,baseline_explicit_chains=basechains),methods=dict(methods),continuous_gap_jobs=gap,weighted_large_beam_jobs=beam,exact_complete_atom_MILP_jobs=atoms,exact_complete_atom_walk_jobs=walk,new_equality_extension_jobs=ext,exact_new_seed_polish_jobs=exactpolish+extpolish,tangent_local_order_jobs=[],maximum_bottleneck_cycle_jobs=[],exact_pair_cegar_jobs=[],exact_triple_cegar_jobs=[],whole_family_recombination_jobs=[],modular_mutation_jobs=[],exact_attainment_dual_bounds=[],dual_targeted_jobs=[],rule_job_logs=[],best_numerical_diagnostics=list(best.values()),global_best_numerical_diagnostics=list(gb.values()),exact_threshold_falsification_diagnostics=diag,all_trial_exact_threshold_screen=screens,best_exact_gamma_diagnostics=list({c['n']:c for c in eq.values()}.values()),exact_equality_witnesses=list(eq.values()),compact_rational_certificates=[],clean_parameter_archive=[],derived_certificates=derived,literature=literature,lean=lean,logs={p.name:p.read_text() for p in sorted(here.glob('*.log'))},reproduction_scripts={p.name:p.read_text() for p in sorted(here.glob('*.py')) if p.name!='checkpoint.py'}|{'beam.cpp':(here/'beam.cpp').read_text(),'atom_walk.cpp':(here/'atom_walk.cpp').read_text(),'checkpoint.py':Path(__file__).read_text()},next_work=['Prioritize new exact equality seeds, especially n=73 if exact polishing confirms equality; search coordinated displacements and velocity choices rather than declaring strict.','Use complete exact atom coverage and weighted tabu search, not sampled success; compress atom constraints with safe dominance and improve MILP feasibility search.','Continue all unresolved targets, no external novelty claims.'])
out['execution_evidence']=dict(gap='Continuous floating interval union at several radii; analytic gap-endpoint gradient and joint L-BFGS-B then repository SLP. Finite-difference fixture. Numerical only; exact rational cover checked separately.',beam='Remove 6 or 8 runners, global continuous weighted gap phase fitting over speed menu in beam search; unique speed sets and weighted gap subtraction; joint gradient and SLP. Numerical only.',extension='New run10 equality seeds at n=69,71,86,88 extended by one or two distinct new speeds, globally fitted phases and joint refinement; tested each actual higher dimension with exact rational cover. Not assumed chaining.',atom='Exact integer-scaled endpoints partition [0,1] into atoms. A selected finite menu must hit every open atom; finite union closed covers boundaries. Distinct-speed cardinality MILP is numerical; timeout or MILP status2 is not exact impossibility. Full menus and exact atom counts saved.',atom_walk='Tabu local search over complete exact atom row signatures with safe subset dominance. Zero complete row cost would certify full cover; still check repo. Nonzero is only failure of selected configuration, not global infeasibility.',exact_polish='New near-threshold seeds; choose cyclic chain numerically then exact integer Bellman-Ford at strict tau-1e-12 and equality tau; exact cover check. Equality is not strict.',validation='Exact threshold gap screen for every retained raw vector. Strict candidates independently pending validator; explicit chains verified individually.')
f=root/f'SLRC_SOLVER_CHECKPOINT_{sid}.json';dump(f,out);print(f.name,f.stat().st_size,raw.name,raw.stat().st_size);print(json.dumps(counts,indent=2));print('pending',pending)
