from pathlib import Path
from fractions import Fraction as F
from math import ceil,floor,lcm
import json,hashlib,collections,sys,subprocess,shutil
root=Path(__file__).resolve().parent.parent;here=root/'run7';sys.path[:0]=[str(root/'run6'),str(root/'run/solver_src'),str(root/'run2')]
from threshold_screen import screen
from exact_verifier import check_cover_exact
from verify_positive import check
S='20261225T0719IST_07'
def load(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def lines(p):return [json.loads(l) for l in Path(p).read_text().splitlines() if l.strip()] if p.exists() else []
def dump(p,o):Path(p).write_text(json.dumps(o,separators=(',',':'),ensure_ascii=False))
ps=root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json';pv=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0642IST_06.json'
old=load(ps);val=load(pv);confirmed=val['confirmed_target_dimensions'];remaining=val['remaining_target_dimensions']
jobs={m:lines(here/(m+'_results.jsonl')) for m in ['pair_cegar','triple_cegar','recombine','modular','attainment','dual_targeted']}
methods=collections.defaultdict(list)
def put(m,j,c,meta=None):
 if not c:return
 methods[m].append(dict(n=c['n'],seed=j['seed'],mode=j.get('mode'),**(meta or {}),certificate=c,approx_gamma=float(F(c['delta_num'],c['delta_den']))))
def raw(v,s,r,label):
 n=len(v);D=lcm(r.denominator,*(z.denominator for z in s));L=D*lcm(*v);R=int(r*D);arr=[]
 for w,z in zip(v,s):
  f=L//(D*w);p=int(z*D)
  for k in range(ceil(z-r),floor(z+w+r)+1):
   a=max(0,(D*k-p-R)*f);b=min(L,(D*k-p+R)*f)
   if a<=b:arr.append((a,b))
 arr.sort();front=0;ok=True
 for a,b in arr:
  if a>front:ok=False;break
  front=max(front,b)
  if front>=L:break
 ok=ok and front>=L
 if ok:
  p,iv,_=check_cover_exact(v,s,r);assert p
 else:iv=[]
 return dict(n=n,v=v,s_num=[z.numerator for z in s],s_den=[z.denominator for z in s],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=ceil(1/r)-2 if ok else n-1,max_v=max(v),num_intervals=len(iv),speed_family=label,exact_cover=ok)
for m in ['pair_cegar','triple_cegar']:
 for j in jobs[m]:
  for i,x in enumerate(j['details']):put(m,j,x.get('certificate'),{'iteration':i,'status':x['status']})
for j in jobs['recombine']:
 for i,x in enumerate(j['iterations']):
  if 'selected' in x:
   ss=x['selected'];r=F(j['target_radius']);put('recombine_raw',j,raw([a for a,b in ss],[F(b,10**8) for a,b in ss],r,'whole-family-finite-point-selection'),{'iteration':i})
  put('recombine',j,x.get('certificate'),{'iteration':i})
for j in jobs['modular']:
 for i,x in enumerate(j['iterations']):
  r=F(1,j['n']+1)-F(1,10**10);put('modular_raw',j,raw(x['pre_slp_v'],list(map(F,x['pre_slp_s'])),r,'modular-lattice-deformation-pre-SLP'),{'iteration':i})
  put('modular',j,x['certificate'],{'iteration':i,'period':x['period']})
for j in jobs['dual_targeted']:
 for i,x in enumerate(j['iterations']):
  if 'selected' in x:
   ss=x['selected'];r=F(j['target_radius']);put('dual_targeted_raw',j,raw([a for a,b in ss],[F(b) for a,b in ss],r,'dual-targeted-finite-point-selection'),{'iteration':i})
  put('dual_targeted',j,x.get('certificate'),{'iteration':i})
# Exact continuous screen at threshold. Raw candidates with failed covering radii are preserved, not accepted.
def ident(c,with_radius=False):
 z=[c['n'],sorted((a,str(F(b,d)%1)) for a,b,d in zip(c['v'],c['s_num'],c['s_den']))]
 if with_radius:z.append(str(F(c['delta_num'],c['delta_den'])))
 return hashlib.sha256(json.dumps(z,separators=(',',':')).encode()).hexdigest()
archive={};strict=[];best={};screened=[];scache={};eq={}
# Reuse exact phase screens only from the current run's previously completed local draft, not prior runs.
draft=root/f'SLRC_SOLVER_CHECKPOINT_{S}.json'
if draft.exists():
 for a in load(draft).get('all_trial_exact_threshold_screen',[]):
  scache[a['phase_vector_sha256']]={k:v for k,v in a.items() if k not in ['n','method','seed','iteration','phase_vector_sha256','field']}

def add(c,source,origin):
 z=check(c);i=ident(c,True)
 if i not in archive:archive[i]=dict(certificate_id=i,sources=[],origin=origin,certificate=c,status='SOLVER-PASS-exact; independent validator pending')
 archive[i]['sources'].append(source);return z
for m,rows in methods.items():
 for x in rows:
  c=x['certificate'];n=c['n'];r=F(c['delta_num'],c['delta_den']);i=ident(c)
  if i not in scache:scache[i]=screen(c)
  z=scache[i];screened.append(dict(n=n,method=m,seed=x['seed'],iteration=x.get('iteration'),phase_vector_sha256=i,field='certificate',**z))
  if z.get('exact_equality'):
   d=dict(c,delta_num=1,delta_den=n+1,disproves_up_to=n-1,exact_gamma_witness_t=z['falsification_time'],exact_cover=True);eq.setdefault(i,d)
  if z['open_target_cover']:
   if not(c.get('exact_cover') and r<F(1,n+1)):
    v=c['v'];s=[F(a,b) for a,b in zip(c['s_num'],c['s_den'])];tau=F(1,n+1)
    for k in range(1,180):
     rr=tau*(1-F(1,2**k));ok,iv,_=check_cover_exact(v,s,rr)
     if ok:c=dict(c,delta_num=rr.numerator,delta_den=rr.denominator,disproves_up_to=ceil(1/rr)-2,exact_cover=True,num_intervals=len(iv));r=rr;break
    else:raise RuntimeError('open strict cover failed radius extraction')
  if c.get('exact_cover') and r<F(1,n+1):
   o='known_control' if n in confirmed else 'own_search';add(c,f'{m} seed {x["seed"]}',o);strict.append((c,o))
  if c.get('exact_cover') and (n not in best or r<F(best[n]['certificate']['delta_num'],best[n]['certificate']['delta_den'])):
   best[n]=dict(n=n,approx_gamma=float(r),threshold=str(F(1,n+1)),method=m,seed=x['seed'],certificate=c)
# Include new selected strict passes and explicit chaining.
scache={a['phase_vector_sha256']:scache[a['phase_vector_sha256']] for a in screened}
b={}
for c,o in strict:
 k=(c['n'],o)
 if k not in b or F(c['delta_num'],c['delta_den'])<F(b[k]['delta_num'],b[k]['delta_den']):b[k]=c
proof=[];chained=[]
for (n,o),c in sorted(b.items()):
 proof.append(dict(origin=o,certificate=c,verification=check(c)))
 for m in range(n+1,min(94,c['disproves_up_to'])+1):
  extra=list(range(max(c['v'])+1,max(c['v'])+1+m-n));d=dict(c,n=m,v=c['v']+extra,s_num=c['s_num']+[0]*len(extra),s_den=c['s_den']+[1]*len(extra),exact_gamma_witness_t=None);z=add(d,o+' exact chain',o+'_chain')
  chained.append(dict(origin=o+'_chain',source_n=n,added_speeds=extra,added_shifts=['0']*len(extra),certificate=d,verification=z))
own=[x['certificate'] for x in proof if x['origin']=='own_search'];known=[x['certificate'] for x in proof if x['origin']=='known_control'];pending=sorted(set(c['n'] for c in own+[x['certificate'] for x in chained])-set(confirmed))
rawfile=root/f'SLRC_SOLVER_CHECKPOINT_{S}_CERTIFICATES.json';dump(rawfile,own+known+[x['certificate'] for x in chained])
diag=[]
for n,a in sorted(best.items()):
 c=a['certificate'];z=scache[ident(c)];d=dict(n=n,method=a['method'],seed=a['seed'],threshold=str(F(1,n+1)),certificate=c)
 if not z['open_target_cover']:d.update(attaining_or_falsifying_time=z['falsification_time'],distance_at_time=z['distance_at_time'],status='EXACT-THRESHOLD-EQUALITY; not strict' if z['closed_target_cover'] else 'NOT-COUNTEREXAMPLE; positive gap at threshold',closed_target_cover=z['closed_target_cover'])
 else:d.update(status='strict threshold open cover passed')
 diag.append(d)
eqbest={}
for c in eq.values():eqbest.setdefault(c['n'],c)
global_best={a['n']:a for a in old['best_numerical_diagnostics']};improved=[]
for n,x in best.items():
 if n not in global_best or F(x['certificate']['delta_num'],x['certificate']['delta_den'])<F(global_best[n]['certificate']['delta_num'],global_best[n]['certificate']['delta_den']):
  improved.append(dict(n=n,previous=str(F(global_best[n]['certificate']['delta_num'],global_best[n]['certificate']['delta_den'])) if n in global_best else None,current=str(F(x['certificate']['delta_num'],x['certificate']['delta_den']))));global_best[n]=x
lean=dict(generation_command=None,generation_exit=None,kernel_verified=False,theorem_axiom_output=None,soundness_axiom_output=None,Lean_command='lean lean/SLRC_Verified.lean',Lean_exit=127,Lean_output=(here/'lean.log').read_text())
if proof:
 leanout=here/'lean_build'
 for d in ['data','src','lean']:(leanout/d).mkdir(parents=True,exist_ok=True)
 for fn in ['exact_verifier.py','gen_lean.py','build_lean.py']:shutil.copy2(root/'validator/src'/fn,leanout/'src'/fn)
 dump(leanout/'data/certificates_18_to_41.json',[x['certificate'] for x in proof+chained])
 p=subprocess.run(['python','src/build_lean.py'],cwd=leanout,capture_output=True,text=True);lean.update(generation_command='python src/build_lean.py on copy',generation_exit=p.returncode,generation_output=p.stdout+p.stderr)
 if p.returncode==0:lean.update(generated_lean_source=(leanout/'lean/SLRC_Verified.lean').read_text())
counts=dict(pair_requested_jobs=36,pair_completed_jobs=len(jobs['pair_cegar']),pair_speed_pairs=sum(j['stats'].get('speed_pairs_tested',0) for j in jobs['pair_cegar']),pair_exact_finite_point_infeasible=sum(j['stats'].get('exact_finite_point_infeasible',0)+j['stats'].get('refined_finite_point_infeasible',0) for j in jobs['pair_cegar']),triple_requested_jobs=26,triple_completed_jobs=len(jobs['triple_cegar']),triple_speed_triples=sum(j['stats'].get('speed_triples_tested',0) for j in jobs['triple_cegar']),triple_exact_finite_point_infeasible=sum(j['stats'].get('exact_finite_point_infeasible',0)+j['stats'].get('refined_finite_point_infeasible',0) for j in jobs['triple_cegar']),recombine_requested_jobs=62,recombine_completed_jobs=len(jobs['recombine']),recombine_MILP_calls=sum(len(j['iterations']) for j in jobs['recombine']),modular_requested_jobs=36,modular_completed_jobs=len(jobs['modular']),modular_distinct_mutations=sum(j['stats'].get('distinct_mutations',0) for j in jobs['modular']),modular_polished=sum(j['stats'].get('polished',0) for j in jobs['modular']),dual_targeted_requested_jobs=4,dual_targeted_completed_jobs=len(jobs['dual_targeted']),dual_targeted_MILP_calls=sum(len(j['iterations']) for j in jobs['dual_targeted']),attainment_requested_jobs=9,attainment_completed_jobs=len(jobs['attainment']),attainment_exact_dual_constraints=sum(j['dual_constraints_checked'] for j in jobs['attainment']),all_trial_vectors=sum(len(x) for x in methods.values()),exact_screen_distinct_phase_vectors=len(scache),exact_threshold_closed_gap_distinct=sum(not x['closed_target_cover'] for x in scache.values()),exact_equality_distinct_vectors=len(eq),exact_equality_dimensions=sorted(eqbest),open_target_strict_distinct=sum(x['open_target_cover'] for x in scache.values()),unique_strict_records=len(archive),independently_verified_dimensions=len(confirmed),new_target_dimensions_pending=len(pending),best_bound_improvements=improved)
source=old['source'].copy();source.update(fresh_git_attempt='git ls-remote exit 128: SSL certificate problem: self-signed certificate in certificate chain; no bypass',current_baseline_run=(here/'baseline.log').read_text(),fresh_baseline_details=(here/'baseline_detail.log').read_text(),source_integrity_local=val['source_integrity_local'],fresh_baseline_command='cd validator && python src/verify_all.py (exit 0; 24/24)',runtime_current='CPU NumPy/SciPy; no torch, CUDA or Lean executable. Prior browser source recovery and local hash checks; no authenticated complete Git checkout.')
prior=old['prior_inventory'];prior['solver_checkpoints'].append(dict(name=ps.name,library_id='libfile_b4447d1b345c8191a2da27980b95e433',sha256=sha(ps),counts=old['counts']));prior['validator_checkpoints'].append(dict(name=pv.name,library_id='libfile_54ec1f12cc908191be35c44a503a2aa2',sha256=sha(pv),target_confirmed=confirmed,target_status_counts=val['target_status_counts']));rprev=root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06_CERTIFICATES.json';prior['prior_raw_certificate_files'].append(dict(name=rprev.name,library_id='libfile_d51f51ce4a2081918699474428d34378',sha256=sha(rprev)))
out=dict(schema='SLRC solver checkpoint v7',run_id=S,project=old['project'],target_dimensions=list(range(43,95)),source=source,prior_inventory=prior,validator_status=dict(independently_verified_target_dimensions=confirmed,reported_independently_verified_count=len(confirmed),new_candidates_awaiting_validator=pending,latest_validator_trial_status=val['summary']),solver_verified_strict_new_dimensions=pending,external_attributed_strict_dimensions=[],target_remaining_without_validator_confirmation=remaining,target_remaining_without_solver_or_imported_candidate=sorted(set(remaining)-set(pending)),counts=counts,new_certificates=own,external_certificates=[],known_control_search_certificates=known,candidate_certificates=list(archive.values()),raw_compatible_certificate_file=rawfile.name,raw_compatible_certificate_sha256=sha(rawfile),new_chained_dimensions=[x['certificate']['n'] for x in chained],explicit_chains=old['explicit_chains'],preliminary_solver_exact_proofs=dict(strict_best=proof,explicit_new_chains=chained,baseline_explicit_chains=old['preliminary_solver_exact_proofs']['baseline_explicit_chains'],lean_generated_bounds=[]),methods=dict(methods),exact_pair_cegar_jobs=jobs['pair_cegar'],exact_triple_cegar_jobs=jobs['triple_cegar'],whole_family_recombination_jobs=jobs['recombine'],modular_mutation_jobs=jobs['modular'],exact_attainment_dual_bounds=jobs['attainment'],dual_targeted_jobs=jobs['dual_targeted'],rule_job_logs=[],best_numerical_diagnostics=list(best.values()),global_best_numerical_diagnostics=list(global_best.values()),exact_threshold_falsification_diagnostics=diag,all_trial_exact_threshold_screen=screened,best_exact_gamma_diagnostics=list(eqbest.values()),exact_equality_witnesses=list(eq.values()),compact_rational_certificates=[],clean_parameter_archive=[],literature=old['literature'],lean=lean,logs={p.name:p.read_text() for p in sorted(here.glob('*.log'))},reproduction_scripts={p.name:p.read_text() for p in sorted(here.glob('*.py'))},next_work=['Use exact attained-time dual lower bounds to size coordinated replacement neighborhoods; do not infer global impossibility.','Use dual-weighted phase options to select cover of all exact attainment points before recomputing full interval cover; move untouched phases jointly.','Continue unresolved targets only, and preserve previous validated witnesses.','No novelty claims for published cases or known n>=95; recover full Git source and Lean if available.'])
out['execution_evidence']=dict(pair='Exact finite rational point constraints; arbitrary continuous phases for each of two chosen speeds; all other speeds and phases fixed. Infeasibility of finite point restrictions proves fixed-neighborhood nonexistence at tested rational radius only.',triple='Same for three chosen speeds, exact bitset endpoint combinations and cardinality pruning.',recombine='MILP exact rational hits at finite sample points, global option menu from whole seed families; numerical MILP and repository SLP, exact interval screening afterwards.',modular='v_new=epsilon*v+kP and s_new=epsilon*s+(epsilon*v-v_new)t0, preserves lattice distances at t=t0+j/P; checked exactly pre-SLP; full interval cover independently tested.',attainment='For each prior equality seed, exact attainment times at tau. Unchanged runners cannot cover any of these times strictly. For every speed up to cap enumerate exact open phase hit masks and verify rational nonnegative dual weights sum <= 1 over each mask. Ceiling of total weights bounds number of changed runners for a strict cover with changed speeds bounded by cap. No restriction outside this neighborhood and speed cap, no counterexample claim.',dual_targeted='Phase options generated from exact weighted attainment point coverage; MILP with mandatory equality-time constraints and bounded number of changed runners, then full exact screen.',validation='Exact interval union at threshold for all retained raw and polished vectors; strict open cover requires explicit smaller rational radius; finite sample methods not proofs of cover.',scope='26 prior independently verified, all 26 remaining prioritized; known external cases not research novelty.')
fn=root/f'SLRC_SOLVER_CHECKPOINT_{S}.json';dump(fn,out);print('written',fn.name,fn.stat().st_size,rawfile.name,rawfile.stat().st_size,flush=True);print('counts',counts,'new',pending,flush=True)
