from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math,collections,sys,subprocess,datetime
root=Path(__file__).resolve().parent.parent;here=root/'run5'
sys.path[:0]=[str(root/'run/solver_src'),str(root/'run2'),str(root/'run4')]
from exact_verifier import check_cover_exact
from prove import tighten
from verify_positive import check
from strict_screen import screen
def load(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def lines(p):return [json.loads(l) for l in Path(p).read_text().splitlines() if l.strip()] if p.exists() else []
def dump(p,o):Path(p).write_text(json.dumps(o,separators=(',',':'),ensure_ascii=False))
S='20261225T0518IST_05'
prior_solver=root/'SLRC_SOLVER_CHECKPOINT_20261225T0416IST_04.json'
prior_val=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0440IST_04.json'
old=load(prior_solver);val=load(prior_val);confirmed=val['confirmed_target_dimensions'];remaining=sorted(set(range(43,95))-set(confirmed))
methods={k:lines(here/(k+'_results.jsonl')) for k in ['setcover','softmin']}
rjobs=lines(here/'rule_results.jsonl')
methods['rule']=[dict(i,n=x['n'],seed=x['seed'],mode=x['mode']) for x in rjobs for i in x['iterations'] if 'certificate' in i]
archive={};strict=[]
def add(c,source,origin):
 assert F(c['delta_num'],c['delta_den'])<F(1,c['n']+1)
 assert len(c['v'])==len(set(c['v']))==len(c['s_num'])==len(c['s_den'])==c['n'] and min(c['v'])>0
 key=json.dumps([c['n'],sorted((a,str(F(b,d)%1)) for a,b,d in zip(c['v'],c['s_num'],c['s_den'])),str(F(c['delta_num'],c['delta_den']))],separators=(',',':'))
 ident=hashlib.sha256(key.encode()).hexdigest()
 if ident not in archive:archive[ident]=dict(certificate_id=ident,sources=[],origin=origin,certificate=c,status='SOLVER-PASS-exact; independent validator pending')
 archive[ident]['sources'].append(source)
best={}
screened=[]; screen_cache={}
for m,rows in methods.items():
 for x in rows:
  for field in ['certificate','exact_rule_certificate']:
   c=x.get(field)
   if c is None:continue
   n=c['n'];g=x['approx_gamma']
   key=json.dumps([n,sorted((v,str(F(a,b)%1)) for v,a,b in zip(c['v'],c['s_num'],c['s_den']))],separators=(',',':')); ident=hashlib.sha256(key.encode()).hexdigest()
   if ident not in screen_cache:screen_cache[ident]=screen(c)
   screened.append(dict(n=n,method=m,seed=x['seed'],iteration=x.get('iteration'),phase_vector_sha256=ident,field=field,**screen_cache[ident]))
   if screen_cache[ident]['open_target_cover'] and not (c.get('exact_cover') and F(c['delta_num'],c['delta_den'])<F(1,n+1)):
    t=tighten(c);o='known_control' if n in confirmed else 'own_search';add(t,f'{m} seed {x["seed"]} strict open threshold',o);strict.append((t,o))
   if field=='certificate' and (n not in best or g<best[n]['approx_gamma']):best[n]=dict(n=n,approx_gamma=g,threshold=str(F(1,n+1)),method=m,seed=x['seed'],certificate=c)
   if c.get('exact_cover') and F(c['delta_num'],c['delta_den'])<F(1,n+1):
    origin='known_control' if n in confirmed else 'own_search'
    add(c,f"{m} seed {x['seed']} {field}",origin);strict.append((c,origin))
b={}
for c,o in strict:
 n=c['n'];k=(n,o)
 if k not in b or F(c['delta_num'],c['delta_den'])<F(b[k]['delta_num'],b[k]['delta_den']):b[k]=c
proof=[]
for (n,o),c in sorted(b.items()):
 c=tighten(c);z=check(c);proof.append(dict(origin=o,certificate=c,verification=z));add(c,o+' exact gamma',o)
 for m in range(n+1,min(94,c['disproves_up_to'])+1):
  ex=list(range(max(c['v'])+1,max(c['v'])+1+m-n));d=dict(c,n=m,v=c['v']+ex,s_num=c['s_num']+[0]*len(ex),s_den=c['s_den']+[1]*len(ex),exact_gamma_witness_t=None)
  z=check(d);proof.append(dict(origin=o+'_chain',source_n=n,added_speeds=ex,added_shifts=['0']*len(ex),certificate=d,verification=z));add(d,o+' chain',o+'_chain')
own=[x['certificate'] for x in proof if x['origin']=='own_search'];known=[x['certificate'] for x in proof if x['origin']=='known_control'];chained=[x for x in proof if x['origin'].endswith('_chain')];pending=sorted(set(c['n'] for c in own+[x['certificate'] for x in chained])-set(confirmed))
rawfile=root/f'SLRC_SOLVER_CHECKPOINT_{S}_CERTIFICATES.json';dump(rawfile,own+known+[x['certificate'] for x in chained])
diag=[]
for n,a in sorted(best.items()):
 c=a['certificate'];v=c['v'];s=[F(x,y) for x,y in zip(c['s_num'],c['s_den'])];target=F(1,n+1)
 ok,_,t=check_cover_exact(v,s,target,strict=True)
 d=dict(n=n,method=a['method'],seed=a['seed'],threshold=str(target),certificate=c)
 if not ok:
  assert t is not None
  q=min(min(x,1-x) for x in [(si+vi*t)%1 for vi,si in zip(v,s)]);assert q>=target
  d.update(attaining_or_falsifying_time=str(t),distance_at_time=str(q),status='NOT-COUNTEREXAMPLE for this rational vector')
 else:d.update(status='strict target open cover passed; exact tightening needed')
 print(n,d['status'],d.get('distance_at_time'),flush=True);diag.append(d)
# Direct rerun from already known raw witness as a positive control, not a discovery.
control_c=next(c for c in old['external_certificates'] if c['n']==79)
control=tighten(control_c);control_ver=check(control)
counts={'setcover_requested_jobs':38,'setcover_completed_jobs':len(set(x['seed'] for x in methods['setcover'])),'setcover_completed_iterations':len(methods['setcover']),'setcover_milp_statuses':dict(collections.Counter(str(x['MILP']['status']) for x in methods['setcover'])),'setcover_phase_options_total':sum(x['phase_options'] for x in methods['setcover']),'softmin_requested_jobs':36,'softmin_completed_jobs':len(methods['softmin']),'softmin_gradient_steps':300*len(methods['softmin']),'softmin_point_evaluations':sum(x['total_point_evaluations'] for x in methods['softmin']),'rule_requested_jobs':34,'rule_completed_jobs':len(rjobs),'rule_completed_iterations':sum(len(x['iterations']) for x in rjobs),'rule_milp_statuses':dict(collections.Counter(str(x['status']) for j in rjobs for x in j['iterations'])),'rule_polished_vectors':len(methods['rule']),'all_polished_trial_vectors':sum(len(rows) for rows in methods.values()),'unique_strict_records':len(archive),'independently_verified_dimensions':len(confirmed),'new_target_dimensions_pending':len(pending),'threshold_falsification_count':sum('distance_at_time' in x for x in diag),'exact_threshold_screen_records':len(screened),'exact_threshold_screen_unique_phase_vectors':len(screen_cache),'exact_threshold_screen_strict_passes':sum(x['open_target_cover'] for x in screened)}
source=old['source'].copy();source.update(fresh_git_attempt=(here/'git.log').read_text(),source_integrity_local=val['source_integrity_local'],current_baseline_run=(here/'baseline.log').read_text(),fresh_baseline_command='cd validator && python src/verify_all.py (exit 0; 24/24)',runtime_current='CPU only; C++17, NumPy/SciPy (HiGHS MILP); torch and GPU unavailable, Lean executable absent. Prior corrected local SLP copy reused; original repository untouched.')
prior=old['prior_inventory'];prior['solver_checkpoints'].append({'name':prior_solver.name,'library_id':'libfile_d4bd3920ff588191965a40553ea89a92','sha256':sha(prior_solver),'counts':old['counts']})
prior['validator_checkpoints'].append({'name':prior_val.name,'library_id':'libfile_f2a45414d21c81919a72b5659c180467','sha256':sha(prior_val),'target_confirmed':confirmed,'target_status_counts':val['target_status_counts']})
rawprev=root/'SLRC_SOLVER_CHECKPOINT_20261225T0416IST_04_CERTIFICATES.json';prior['prior_raw_certificate_files'].append({'name':rawprev.name,'library_id':'libfile_fef5bf85a87481919a29eadced1d7cc2','sha256':sha(rawprev)})
p=subprocess.run(['bash','-lc','cd validator && lean lean/SLRC_Verified.lean'],cwd=root,capture_output=True,text=True)
lean={'generation_command':None,'generation_exit':None,'Lean_command':'cd validator && lean lean/SLRC_Verified.lean','Lean_exit':p.returncode,'Lean_output':p.stdout+p.stderr,'theorem_axiom_output':None,'soundness_axiom_output':None,'note':'No new strict witness to generate if no new certificates; Lean executable unavailable, no kernel check.'}
if pending:
 print('NEW CANDIDATES: generate Lean witnesses before finalizing',pending,flush=True)
out=dict(schema='SLRC solver checkpoint v5',run_id=S,project=old['project'],target_dimensions=list(range(43,95)),source=source,prior_inventory=prior,validator_status={'independently_verified_target_dimensions':confirmed,'reported_independently_verified_count':len(confirmed),'new_candidates_awaiting_validator':pending,'audit_recovered_from_prior_validator_work':'run04 audit was completed earlier in separate validator execution; persisted by solver run05 without performing additional independent tests of its own'},solver_verified_strict_new_dimensions=sorted(set(c['n'] for c in own)),external_attributed_strict_dimensions=[],target_remaining_without_validator_confirmation=remaining,target_remaining_without_solver_or_imported_candidate=sorted(set(remaining)-set(pending)),counts=counts,new_certificates=own,external_certificates=[],known_control_search_certificates=known,candidate_certificates=list(archive.values()),raw_compatible_certificate_file=rawfile.name,raw_compatible_certificate_sha256=sha(rawfile),new_chained_dimensions=[x['certificate']['n'] for x in chained],explicit_chains=old['explicit_chains']+chained,preliminary_solver_exact_proofs={'strict_best':[x for x in proof if x['origin']=='own_search'],'known_control':dict(certificate=control,verification=control_ver),'explicit_new_chains':chained,'baseline_explicit_chains':old['explicit_chains'],'lean_generated_bounds':[]},methods=methods,rule_job_logs=rjobs,best_numerical_diagnostics=[best[n] for n in sorted(best)],exact_threshold_falsification_diagnostics=diag,all_trial_exact_threshold_screen=screened,best_exact_gamma_diagnostics=own+known,compact_rational_certificates=[],clean_parameter_archive=[],literature=old['literature'],lean=lean,logs={f.name:f.read_text() for f in sorted(here.glob('*.log'))},reproduction_scripts={f.name:f.read_text() for f in sorted(here.glob('*.py'))},next_work=['Prioritize 58–62,68–78,85–94. Structural speed substitutions breaking congruence barriers; finite rule templates were not sufficient.','Investigate near equality rational witnesses with active graph cycle decomposition and combinatorial changes; merely continuing SLP from same exact equality configuration is insufficient.','Try more general replacement gadgets without fixed even background, using 7-,11-,13-smooth pools; avoid duplicate finite menus and seeds.','Recover full pinned repository and Lean 4.19.0 without bypass.'])
out['execution_evidence']={'setcover':'Floating probe MILP selecting four to six runner phases then corrected local exact-SLP polishing; finite subproblem status not global proof.','rule':'Fixed zero-shift even background; rational phase-menu exact gap reconstruction and exact point membership; finite MILP and CEGAR only. Known n79 run is a search calibration, not novelty.','softmin':'CPU adaptive active-peak softmin-hinge Adam and local SLP; finite floats used only for search.','validation':'Strict rational bounds checked by repo greedy verifier and separate scaled integer event sweep before counting. All trial rational vectors screened at the strict open threshold using scaled integer interval endpoints (including endpoints); exact rejection of a particular vector is not impossibility of dimension.','baseline':'22 stored certificates cover 24 dimensions, explicit n22→23 speed31 shift0 and n25→26 speed37 shift0, all verified previously. n41 delta119/5000 and gamma3801/160000 cannot chain to 43.','scope':'No novelty search at n>=95; publicly known 19 imports in prior run not original discoveries.'}
fn=root/f'SLRC_SOLVER_CHECKPOINT_{S}.json';dump(fn,out)
print('written',fn.name,fn.stat().st_size,rawfile.name,rawfile.stat().st_size,flush=True);print('counts',counts,'new',pending,'control',control_ver['radius'],flush=True)
