from pathlib import Path
import sys,json,math,hashlib,collections,subprocess,shutil
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent;here=root/'run10'
sys.path[:0]=[str(root/'run6'),str(root/'run/solver_src'),str(root/'run2')]
from threshold_screen import screen
from exact_verifier import check_cover_exact
from verify_positive import check
sid='20261225T1019IST_10'
ps=root/'SLRC_SOLVER_CHECKPOINT_20261225T0719IST_07.json';pv=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0742IST_07.json'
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
focused=lines('results.jsonl');tangent=lines('tangent_results.jsonl');cells=lines('cells_results.jsonl');cyclebounds=lines('cycle_bounds_results.jsonl');exactpolish=lines('exact_polish_results.jsonl')
methods=collections.defaultdict(list)
def put(m,j,c,i):
 if c is not None:methods[m].append(dict(n=c['n'],seed=j['seed'],mode=j.get('mode'),iteration=i,certificate=c,approx_gamma=float(radius(c))))
for j in focused:
 for i,x in enumerate(j['iterations']):
  put('focused_raw',j,x['raw_certificate'],i);put('focused_polished',j,x['certificate'],i)
for j in tangent:
 for i,x in enumerate(j['moves']):put('tangent_cycle_escape',j,x['certificate'],i)
 put('tangent_order_exact',j,j.get('strict_certificate'),0)
for j in cells:
 put('variable_cell_raw',j,j.get('raw_certificate'),0);put('variable_cell_polished',j,j.get('certificate'),0)
for j in cyclebounds:
 for i,x in enumerate(j['moves']):put('maximum_bottleneck_cycle_escape',j,x['certificate'],i)
for j in exactpolish:put('new_seed_exact_cyclic_polish',j,j.get('certificate'),0)
screens=[];cache={};best={};eq={};strict={};archive={};prior_phase={a.get('phase_vector_sha256') for a in val['audit_records']};derived=[]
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
prior=old['prior_inventory'];prior['solver_checkpoints'].append(dict(name=ps.name,library_id='libfile_a2f343391e488191b8c37bf27cb5d823',sha256=sha(ps),counts=old['counts']));prior['validator_checkpoints'].append(dict(name=pv.name,library_id='libfile_6b05565212b88191848c13e1fffd355e',sha256=sha(pv),target_confirmed=confirmed,target_status_counts=val['target_status_counts']));rr=root/'SLRC_SOLVER_CHECKPOINT_20261225T0719IST_07_CERTIFICATES.json';prior['prior_raw_certificate_files'].append(dict(name=rr.name,library_id='libfile_54bcc00ad1e08191aa693175a3c72d58',sha256=sha(rr)))
counts=dict(focused_requested_jobs=38,focused_completed_jobs=len(focused),focused_stages=sum(len(j['iterations']) for j in focused),focused_sample_zero_cost_stages=sum(x['stats'][1]==0 for j in focused for x in j['iterations']),focused_distinct_phase_menu_options_total=sum(x['stats'][2] for j in focused for x in j['iterations']),focused_accepted_moves=sum(x['stats'][3] for j in focused for x in j['iterations']),focused_speed_swaps=sum(x['stats'][4] for j in focused for x in j['iterations']),tangent_requested_jobs=34,tangent_completed_jobs=len(tangent),tangent_status=dict(collections.Counter(j['status'] for j in tangent)),tangent_attainment_points=sum(len(j['attaining_times']) for j in tangent),tangent_forced_edges=sum(j['forced_edges'] for j in tangent),tangent_cycle_escape_trials=sum(len(j['moves']) for j in tangent),bottleneck_cycle_jobs=len(cyclebounds),bottleneck_cycle_escape_trials=sum(len(x['moves']) for x in cyclebounds),bottleneck_max_improvement=str(max((F(x['improvement_factor']) for x in cyclebounds),default=F(0))),exact_polish_jobs=len(exactpolish),exact_polish_unique_chains=sum(x['unique_chains'] for x in exactpolish),cells_requested_jobs=27,cells_completed_jobs=len(cells),cells_status=dict(collections.Counter(str(j['MILP']['status']) for j in cells)),cells_proposals=sum('certificate' in j for j in cells),all_trial_vectors=sum(map(len,methods.values())),exact_screen_distinct_phase_vectors=len(cache),exact_screen_distinct_phase_vectors_not_in_prior_validator_archive=sum(i not in prior_phase for i in cache),exact_threshold_closed_gap_distinct=sum(not z['closed_target_cover'] for z in cache.values()),exact_equality_distinct_vectors=len(eq),open_target_strict_distinct=sum(z['open_target_cover'] for z in cache.values()),unique_strict_records=len(archive),independently_verified_dimensions=len(confirmed),new_target_dimensions_pending=len(pending),best_bound_improvements=improvements)
source=old['source'].copy();source.update(fresh_git_attempt=(here/'git.log').read_text(),current_baseline_run=(here/'baseline.log').read_text(),fresh_baseline_details=(here/'baseline_detail.log').read_text(),source_integrity_local=val['source_integrity_local'],fresh_baseline_command='cd validator && python src/verify_all.py (exit 0; 24/24)',runtime_current='CPU C++17, NumPy/SciPy HiGHS; torch and Lean unavailable. Prior pinned browser access and source recovery; no authenticated Git checkout. Five critical recovered source hashes match.')
literature=old['literature'].copy();literature['fresh_source_check_20261225']='https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/';literature['fresh_pol_check']='https://arxiv.org/abs/2609.23952';literature['fresh_fang_check']='https://hexagonmath.org/pdf/2611.01188v1#page=1'
out=dict(schema='SLRC solver checkpoint v10',run_id=sid,project=old['project'],target_dimensions=list(range(43,95)),source=source,prior_inventory=prior,validator_status=dict(independently_verified_target_dimensions=confirmed,reported_independently_verified_count=len(confirmed),new_candidates_awaiting_validator=pending,latest_validator_trial_status=val['summary']),solver_verified_strict_new_dimensions=pending,external_attributed_strict_dimensions=[],target_remaining_without_validator_confirmation=remaining,target_remaining_without_solver_or_imported_candidate=sorted(set(remaining)-set(pending)),counts=counts,new_certificates=list(strict.values()),external_certificates=[],known_control_search_certificates=[],candidate_certificates=list(archive.values()),raw_compatible_certificate_file=raw.name,raw_compatible_certificate_sha256=sha(raw),new_chained_dimensions=[x['certificate']['n'] for x in chain],explicit_chains=old['explicit_chains'],preliminary_solver_exact_proofs=dict(strict_best=proof,explicit_new_chains=chain,baseline_explicit_chains=basechains),methods=dict(methods),focused_cover_jobs=focused,tangent_local_order_jobs=tangent,variable_boundary_cell_jobs=cells,maximum_bottleneck_cycle_jobs=cyclebounds,exact_new_seed_polish_jobs=exactpolish,exact_pair_cegar_jobs=[],exact_triple_cegar_jobs=[],whole_family_recombination_jobs=[],modular_mutation_jobs=[],exact_attainment_dual_bounds=[],dual_targeted_jobs=[],rule_job_logs=[],best_numerical_diagnostics=list(best.values()),global_best_numerical_diagnostics=list(gb.values()),exact_threshold_falsification_diagnostics=diag,all_trial_exact_threshold_screen=screens,best_exact_gamma_diagnostics=list({c['n']:c for c in eq.values()}.values()),exact_equality_witnesses=list(eq.values()),compact_rational_certificates=[],clean_parameter_archive=[],derived_certificates=derived,literature=literature,lean=lean,logs={p.name:p.read_text() for p in sorted(here.glob('*.log'))},reproduction_scripts={p.name:p.read_text() for p in sorted(here.glob('*.py')) if p.name!='checkpoint.py'}|{'focused.cpp':(here/'focused.cpp').read_text(),'checkpoint.py':Path(__file__).read_text()},next_work=['Avoid small-grid overfit: exact cuts from uncovered rational intervals should be accumulated, increase grid resolution and retain finely quantized incumbent options.','Use exact tangent obstruction cycles to determine which nearby alternate intervals must enter; do not treat local phase obstruction as global speed-family impossibility.','Expand variable cut cell MILP with adaptive partitions and coordinated speed menus; distinguish numerical MILP infeasibility from exact exclusion.','Prioritize the 26 remaining target dimensions only.'])
out['execution_evidence']=dict(focused='Finite weighted grid with recent numerical peaks and exact prior attainment times converted to doubles; C++ focused one-exchange over phase options, repository SLP; exact rational screening of retained raw and polished configurations. Zero sample cost not proof.',tangent='Exact circular open-interval endpoint sweep. At equality t left ends (+tau) and right starts (-tau) determine disjunctive pair order on normalized phase displacement h=ds/v. Every forced pair demands h_left<h_right for strict overlap. A directed forced cycle excludes strict cover for that seed with every phase displacement bounded by the reported rational local_radius; no speed changes within theorem. Alternate-runner edits and SLP are separate search attempts. Independent validator should rederive events, active sets, edges and epsilon scope.',bottleneck='Exact edge-specific safe phase radius, choose maximum bottleneck cycle by adding directed edges in decreasing radius order. For each edge midpoint lies within epsilon/min(v_left,v_right), nonactive distances cannot enter; strict overlap forces order. Reported radius applies only to fixed seed and fixed speeds. Minimal alternate-entry phase edits and SLP searched separately.',cells='Numerical MILP selecting intervals covering adjacent variable-boundary cells, fixed velocities, shifts bounded by trust, cut motions bounded by jitter; sufficient proposed coverage topology, not global exact feasibility. Exact screen and SLP after any numerical solution; timeout or MILP infeasibility is not theorem.',exact_polish='New near-threshold phase seeds, propose cyclic covers in floating point then exact integer Bellman-Ford feasibility for candidate chains at strict tau-1e-12 and equality tau; repository exact verifier confirms all retained covers.',validation='Exact integer interval union at threshold identifies gaps and strict open cover. Explicit smaller rational radius and repo + redundant check for all strict witnesses.')
f=root/f'SLRC_SOLVER_CHECKPOINT_{sid}.json';dump(f,out);print(f.name,f.stat().st_size,raw.name,raw.stat().st_size);print(json.dumps(counts,indent=2));print('pending',pending)
