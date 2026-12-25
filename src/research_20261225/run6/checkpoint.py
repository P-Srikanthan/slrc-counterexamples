from pathlib import Path
from fractions import Fraction as F
from math import ceil
import hashlib,json,collections,sys,subprocess,shutil
root=Path(__file__).resolve().parent.parent;here=root/'run6'
sys.path[:0]=[str(here),str(root/'run/solver_src'),str(root/'run2'),str(root/'run4')]
from exact_verifier import check_cover_exact
from verify_positive import check
from threshold_screen import screen
from barriers import explain
def load(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def lines(p):return [json.loads(l) for l in Path(p).read_text().splitlines() if l.strip()] if p.exists() else []
def dump(p,o):Path(p).write_text(json.dumps(o,separators=(',',':'),ensure_ascii=False))
S='20261225T0617IST_06'
prior_solver=root/'SLRC_SOLVER_CHECKPOINT_20261225T0518IST_05.json'
prior_val=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0539IST_05.json'
old=load(prior_solver);val=load(prior_val);confirmed=val['confirmed_target_dimensions'];remaining=sorted(set(range(43,95))-set(confirmed))
methods={k:lines(here/(k+'_results.jsonl')) for k in ['cycle','graph','repair','polytope','pair']}
archive={};strict=[];best={};screened=[];scache={};equality={};bounds=[]
def ident(c,with_radius=False):
 n=c['n'];z=[n,sorted((a,str(F(b,d)%1)) for a,b,d in zip(c['v'],c['s_num'],c['s_den']))]
 if with_radius:z.append(str(F(c['delta_num'],c['delta_den'])))
 return hashlib.sha256(json.dumps(z,separators=(',',':')).encode()).hexdigest()
def add(c,source,origin):
 assert len(c['v'])==len(set(c['v']))==c['n'] and min(c['v'])>0 and F(c['delta_num'],c['delta_den'])<F(1,c['n']+1)
 i=ident(c,True)
 if i not in archive:archive[i]=dict(certificate_id=i,sources=[],origin=origin,certificate=c,status='SOLVER-PASS-exact; independent validator pending')
 archive[i]['sources'].append(source)
for m,rows in methods.items():
 for x in rows:
  c=x['certificate'];n=c['n'];r=F(c['delta_num'],c['delta_den']);i=ident(c)
  if i not in scache:scache[i]=screen(c)
  z=scache[i];screened.append(dict(n=n,method=m,seed=x['seed'],iteration=x.get('iteration'),phase_vector_sha256=i,field='certificate',**z))
  if z.get('exact_equality'):
   d=dict(c,delta_num=1,delta_den=n+1,disproves_up_to=n-1,exact_gamma_witness_t=z['falsification_time'],exact_cover=True)
   equality.setdefault(i,d)
  if z['open_target_cover']:
   # In case a strict pass was smaller than the supplied covering radius, extract an exact strict bound.
   if not (c.get('exact_cover') and r<F(1,n+1)):
    v=c['v'];s=[F(a,b) for a,b in zip(c['s_num'],c['s_den'])];tau=F(1,n+1)
    for k in range(1,200):
     rr=tau*(1-F(1,2**k));ok,iv,_=check_cover_exact(v,s,rr)
     if ok:c=dict(c,delta_num=rr.numerator,delta_den=rr.denominator,disproves_up_to=ceil(1/rr)-2,exact_cover=True,num_intervals=len(iv));r=rr;break
    else:raise RuntimeError('strict open cover but failed exact rational radius extraction')
  if c.get('exact_cover') and r<F(1,n+1):
   check(c);o='known_control' if n in confirmed else 'own_search';add(c,f'{m} seed {x["seed"]}',o);strict.append((c,o))
  if n not in best or r<F(best[n]['certificate']['delta_num'],best[n]['certificate']['delta_den']):
   best[n]=dict(n=n,approx_gamma=float(r),threshold=str(F(1,n+1)),method=m,seed=x['seed'],certificate=c)
  if m in ('cycle','repair','polytope') and x.get('best_chain'):
   obs=explain(x)
   if obs:bounds.append(dict(method=m,**obs))
b={}
for c,o in strict:
 k=(c['n'],o)
 if k not in b or F(c['delta_num'],c['delta_den'])<F(b[k]['delta_num'],b[k]['delta_den']):b[k]=c
proof=[]
for (n,o),c in sorted(b.items()):
 z=check(c);proof.append(dict(origin=o,certificate=c,verification=z))
 for m in range(n+1,min(94,c['disproves_up_to'])+1):
  ex=list(range(max(c['v'])+1,max(c['v'])+1+m-n));d=dict(c,n=m,v=c['v']+ex,s_num=c['s_num']+[0]*len(ex),s_den=c['s_den']+[1]*len(ex),exact_gamma_witness_t=None);z=check(d);proof.append(dict(origin=o+'_chain',source_n=n,added_speeds=ex,added_shifts=['0']*len(ex),certificate=d,verification=z));add(d,o+' exact chain',o+'_chain')
own=[x['certificate'] for x in proof if x['origin']=='own_search'];known=[x['certificate'] for x in proof if x['origin']=='known_control'];chained=[x for x in proof if x['origin'].endswith('_chain')];pending=sorted(set(c['n'] for c in own+[x['certificate'] for x in chained])-set(confirmed))
rawfile=root/f'SLRC_SOLVER_CHECKPOINT_{S}_CERTIFICATES.json';dump(rawfile,own+known+[x['certificate'] for x in chained])
diag=[]
for n,a in sorted(best.items()):
 c=a['certificate'];z=scache[ident(c)];d=dict(n=n,method=a['method'],seed=a['seed'],threshold=str(F(1,n+1)),certificate=c)
 if not z['open_target_cover']:
  d.update(attaining_or_falsifying_time=z['falsification_time'],distance_at_time=z['distance_at_time'],status='EXACT-THRESHOLD-EQUALITY; not strict' if z['closed_target_cover'] else 'NOT-COUNTEREXAMPLE; positive gap at threshold',closed_target_cover=z['closed_target_cover'])
 else:d.update(status='strict threshold open cover passed')
 diag.append(d)
# Distinct exact equality vectors are not strict certificates. Supply one preferred vector per dimension.
eqbest={}
for c in equality.values():eqbest.setdefault(c['n'],c)
# New strict proof generation only on a separate copy.
leanout=here/'lean_build';lean={'generation_command':None,'generation_exit':None,'kernel_verified':False,'theorem_axiom_output':None,'soundness_axiom_output':None}
if proof:
 for d in ['data','src','lean']:(leanout/d).mkdir(parents=True,exist_ok=True)
 for fn in ['exact_verifier.py','gen_lean.py','build_lean.py']:shutil.copy2(root/'validator/src'/fn,leanout/'src'/fn)
 dump(leanout/'data/certificates_18_to_41.json',[x['certificate'] for x in proof])
 p=subprocess.run(['python','src/build_lean.py'],cwd=leanout,capture_output=True,text=True);lean.update(generation_command='python src/build_lean.py on copied source',generation_exit=p.returncode,generation_output=p.stdout+p.stderr)
 if p.returncode==0:lean.update(generated_lean_source=(leanout/'lean/SLRC_Verified.lean').read_text(),generated_lean_sha256=sha(leanout/'lean/SLRC_Verified.lean'))
p=subprocess.run(['bash','-lc','lean lean/SLRC_Verified.lean'],cwd=leanout if proof else root/'validator',capture_output=True,text=True);lean.update(Lean_command='lean lean/SLRC_Verified.lean',Lean_exit=p.returncode,Lean_output=p.stdout+p.stderr,note='No Lean kernel claim; no new strict certificates to generate when proof list empty. Original Lean literals were checked in prior independent validator browser run.')
counts={'pair_requested_jobs':8,'pair_completed_jobs':len({x['seed'] for x in methods['pair']}),'pair_polished_vectors':len(methods['pair']),'pair_phase_sweeps':sum(next(x['phase_option_sweeps'] for x in methods['pair'] if x['seed']==k) for k in {x['seed'] for x in methods['pair']}),'cycle_requested_jobs':52,'cycle_completed_jobs':len(methods['cycle']),'cycle_chain_attempts':sum(x['attempts'] for x in methods['cycle']),'cycle_unique_chains':sum(x['stats'].get('unique_chains',0) for x in methods['cycle']),'cycle_bf_calls':sum(x['stats'].get('bf_calls',0) for x in methods['cycle']),'graph_requested_jobs':52,'graph_completed_jobs':len({x['seed'] for x in methods['graph']}),'graph_polished_vectors':len(methods['graph']),'graph_phase_sweeps':sum(next(x['phase_option_sweeps'] for x in methods['graph'] if x['seed']==k) for k in {x['seed'] for x in methods['graph']}),'repair_requested_jobs':52,'repair_completed_jobs':len(methods['repair']),'repair_proposals':sum(x['stats'].get('topology_proposals',0)+x['stats'].get('velocity_proposals',0)+x['stats'].get('skip_proposals',0) for x in methods['repair']),'repair_bf_calls':sum(x['stats'].get('bf_calls',0) for x in methods['repair']),'repair_accepted':sum(x['stats'].get('accepted',0) for x in methods['repair']),'polytope_requested_jobs':52,'polytope_completed_jobs':len(methods['polytope']),'polytope_projection_calls':sum(x['stats'].get('projection_calls',0) for x in methods['polytope']),'polytope_unique_chains':sum(x['stats'].get('unique_chains',0) for x in methods['polytope']),'polytope_bf_calls':sum(x['stats'].get('bf_calls',0) for x in methods['polytope']),'all_trial_vectors':sum(len(x) for x in methods.values()),'exact_screen_distinct_phase_vectors':len(scache),'exact_threshold_closed_gap_distinct':sum(not x['closed_target_cover'] for x in scache.values()),'exact_equality_distinct_vectors':len(equality),'exact_equality_dimensions':sorted(eqbest),'open_target_strict_distinct':sum(x['open_target_cover'] for x in scache.values()),'fixed_chain_exact_threshold_obstructions':sum(x.get('bound_minus_threshold')=='0' for x in bounds),'unique_strict_records':len(archive),'independently_verified_dimensions':len(confirmed),'new_target_dimensions_pending':len(pending)}
source=old['source'].copy();source.update(fresh_git_attempt=(here/'git.log').read_text(),source_integrity_local=val['source_integrity_local'],current_baseline_run=(here/'baseline.log').read_text(),fresh_baseline_details=(here/'baseline_detail.log').read_text(),fresh_baseline_command='cd validator && python src/verify_all.py (exit 0; 24/24)',runtime_current='CPU C++17, NumPy/SciPy; torch/CUDA and Lean absent. Prior corrected SLP copy reused. Original Lean complete browser-readable in validator05; no full Git checkout.')
prior=old['prior_inventory'];prior['solver_checkpoints'].append({'name':prior_solver.name,'library_id':'libfile_ebc72b95e5bc8191bed560c965c416a5','sha256':sha(prior_solver),'counts':old['counts']})
prior['validator_checkpoints'].append({'name':prior_val.name,'library_id':'libfile_63dc115c17e48191bbed950721ff7d1b','sha256':sha(prior_val),'target_confirmed':confirmed,'target_status_counts':val['target_status_counts']})
rawprev=root/'SLRC_SOLVER_CHECKPOINT_20261225T0518IST_05_CERTIFICATES.json';prior['prior_raw_certificate_files'].append({'name':rawprev.name,'library_id':'libfile_dbf3db31acc881919acce16c2a66eb60','sha256':sha(rawprev)})
out=dict(schema='SLRC solver checkpoint v6',run_id=S,project=old['project'],target_dimensions=list(range(43,95)),source=source,prior_inventory=prior,validator_status={'independently_verified_target_dimensions':confirmed,'reported_independently_verified_count':len(confirmed),'new_candidates_awaiting_validator':pending,'latest_validator_trial_status':val['summary']},solver_verified_strict_new_dimensions=sorted(set(c['n'] for c in own)),external_attributed_strict_dimensions=[],target_remaining_without_validator_confirmation=remaining,target_remaining_without_solver_or_imported_candidate=sorted(set(remaining)-set(pending)),counts=counts,new_certificates=own,external_certificates=[],known_control_search_certificates=known,candidate_certificates=list(archive.values()),raw_compatible_certificate_file=rawfile.name,raw_compatible_certificate_sha256=sha(rawfile),new_chained_dimensions=[x['certificate']['n'] for x in chained],explicit_chains=old['explicit_chains']+chained,preliminary_solver_exact_proofs={'strict_best':[x for x in proof if x['origin']=='own_search'],'explicit_new_chains':chained,'baseline_explicit_chains':old['explicit_chains'],'lean_generated_bounds':[]},methods=methods,rule_job_logs=[],best_numerical_diagnostics=[best[n] for n in sorted(best)],exact_threshold_falsification_diagnostics=diag,all_trial_exact_threshold_screen=screened,best_exact_gamma_diagnostics=list(eqbest.values()),exact_equality_witnesses=list(equality.values()),exact_fixed_chain_cycle_obstructions=bounds,exact_disjoint_pair_obstructions=load(here/'pair_obstructions.json') if (here/'pair_obstructions.json').exists() else [],compact_rational_certificates=[],clean_parameter_archive=[],literature=old['literature'],lean=lean,logs={f.name:f.read_text() for f in sorted(here.glob('*.log'))},reproduction_scripts={f.name:f.read_text() for f in sorted(here.glob('*.py'))},next_work=['Target structural speed changes that remove fixed-chain negative cycles; exact equality vectors are not strict counterexamples.','Explore exact interval ordering changes with nonlocal simultaneous replacements and phase gadgets; do not repeat finite chain seeds without material change.','Prioritize 58–62,68–78,85–94; n94 has completed trials this run.','Recover complete verified Git checkout and Lean 4.19.0 without bypass.'])
out['execution_evidence']={'cycle':'Exact Bellman-Ford integer difference constraints for finite cyclic interval chains. Chains chosen numerically, feasible potentials exact. For an edge between intervals (i,k_i),(j,k_j), x_i-x_j≤k_i/v_i-k_j/v_j+r(1/v_i+1/v_j), x=s/v. A negative cycle gives r≥-sumA/sumB for that particular chain only.','graph':'Active peak graph SCC/LP dual-directed removal; continuous folded-boxcar insertion via run4/seed_insert C++ with 7/11/13-smooth menus, repository SLP.','pair':'Simultaneous removal of one endpoint from every disjoint exact-threshold two-cycle of one chain, then continuous beam insertion and SLP. Pair obstructions constrain only original chain, not all topologies.','repair':'Negative-cycle directed topology/velocity modifications, exact rational feasibility for fixed chain.','polytope':'Randomized exact rational feasible potential traversal, regenerating cycles; strict target screened exactly.','validation':'Every trial tested using exact closed target interval union and open target. Closed gaps have rational midpoint with point distance strictly > threshold. If closed cover and open fails then exact equality for THAT vector; no novelty. Strict proof check requires strict rational covering radius and explicit chains.','baseline':'22 baseline certificates cover 24 dimensions; explicit n22→23 speed31 shift0 and n25→26 speed37 shift0; n41 119/5000 bound and exact max3801/160000.','scope':'Poliakova n≥95 excluded; previously publicly attributed results are not novelty.'}
fn=root/f'SLRC_SOLVER_CHECKPOINT_{S}.json';dump(fn,out)
print('written',fn.name,fn.stat().st_size,rawfile.name,rawfile.stat().st_size,flush=True);print('counts',counts,'new',pending,flush=True)
