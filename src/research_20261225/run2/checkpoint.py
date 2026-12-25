from pathlib import Path
from fractions import Fraction as F
import json,hashlib,collections,re,math,sys
root=Path(__file__).resolve().parent.parent;run=root/'run2'
old=root/'SLRC_SOLVER_CHECKPOINT_20261225T0110IST_01.json';val=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0140IST_01.json'
p=json.loads(old.read_text());v=json.loads(val.read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def lines(f):return [json.loads(l) for l in (run/f).read_text().splitlines() if l.strip()]
def load(f):return json.loads((run/f).read_text())
def dump(f,x): (root/f).write_text(json.dumps(x,indent=2))
phase={k:lines(f) for k,f in [('fixed_phase_replacements','replace_results.jsonl'),('expanded_structural_replacements','extend_results.jsonl'),('n65_replacements','swap65_results.jsonl')]}
polish={k:lines(f) for k,f in [('gap_guided_mutation','polish_results.jsonl'),('minimax_insertion','add_results.jsonl'),('n63_followup_insertion','chain_results.jsonl'),('n64_coordinate_jitter_and_insertion','chain64_results.jsonl'),('partial_gap_insertions','partial_results.jsonl'),('n65_followup_polish','swap65_polish.jsonl')]}
allc=[]
for k,a in phase.items():
 for x in a:
  for c in x['certificates']:allc.append((k,c))
for k,a in polish.items():
 for x in a:
  if x['exact_cover'] and x['strict_dimension']>=x['n']:allc.append((k,x['certificate']))
for k,f in [('n63_exact_tightening','tight63.json'),('n63_clean_exact_gamma','clean63.json'),('n63_clean_parameter_archive','clean_archive.json'),('compact_rational_snap','compact.json'),('best_exact_gamma','exact_best.json')]:
 for c in load(f):
  if F(c['delta_num'],c['delta_den'])<F(1,c['n']+1):allc.append((k,c))
# Canonical deduplication by sorted speed/phase pairs and radius; preserves alternate rational bounds.
uniq={}
for label,c in allc:
 key=json.dumps([c['n'],sorted((a,str(F(b,d)%1)) for a,b,d in zip(c['v'],c['s_num'],c['s_den'])),str(F(c['delta_num'],c['delta_den']))],separators=(',',':'))
 h=hashlib.sha256(key.encode()).hexdigest()
 if h not in uniq:uniq[h]={'certificate_id':h,'sources':[],'certificate':c,'status':'SOLVER-PASS-exact; independent validator pending'}
 uniq[h]['sources'].append(label)
records=list(uniq.values());ns=sorted({x['certificate']['n'] for x in records})
assert ns==[63,64]
proof=load('proofs.json');best=[x['certificate'] for x in proof['strict_best']]
compact=load('compact.json');clean=load('clean63.json')
# Direct compatible certificate list: strongest two, then clean and compact alternatives.
deliver=best+[clean[0]]+[x for x in compact if x['n']==64]
certificate_file='SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02_CERTIFICATES.json'
dump(certificate_file,deliver)
source=p['source'].copy()
source.update({'fresh_git_attempt':'git ls-remote https://github.com/P-Srikanthan/slrc-counterexamples refs/heads/main -> SSL certificate problem: self-signed certificate in certificate chain; no bypass','source_integrity_local':v['source_integrity_local'],'current_baseline_run':(root/'validator/baseline_log.txt').read_text(),'fresh_baseline_command':'cd validator && python src/verify_all.py (exit 0; current run independently repeated)','runtime_current':'Python CPU; numpy/scipy available; torch, nvidia-smi and Lean command unavailable; inherited locally corrected SLP script, original repository unchanged'})
leanpath=run/'lean_build/lean/SLRC_Verified.lean';lean=leanpath.read_text();body=re.sub(r'/\-.*?\-/', '',lean,flags=re.S);body=re.sub(r'--[^\n]*','',body)
log={f.name:f.read_text() for f in sorted(run.glob('*.log'))}
counts={'phase_variant_runs':sum(len(a) for a in phase.values()),'phase_speed_family_screens':sum(x['tested_speed_phase_families'] for a in phase.values() for x in a),'floating_filter_feasible':sum(x['approx_feasible'] for a in phase.values() for x in a),'exact_phase_replacement_strict_certs':sum(len(x['certificates']) for a in phase.values() for x in a),'SLP_attempts':sum(len(a) for a in polish.values()),'clean_parameter_strict_combinations':len(load('clean_archive.json')),'unique_strict_certificate_records':len(records),'new_solver_strict_distinct_dimensions':len(ns)}
out={'schema':'SLRC solver checkpoint v2','run_id':'20261225T0216IST_02','project':'SLRC paper: Shreyas Narayanan, Prahalad Srikanthan, Abhishek Sekar','target_dimensions':list(range(43,95)),'source':source,'prior_inventory':{'solver_checkpoints':[{'name':old.name,'library_id':'libfile_ecf28622957c8191b30c606e520bada7','sha256':sha(old),'counts':p['counts']}],'validator_checkpoints':[{'name':val.name,'library_id':'libfile_d3684e265a448191a90dbef78027e19f','sha256':sha(val),'target_confirmed':v['confirmed_target_dimensions'],'target_rejections':v['target_status_counts']}],'note':'Latest Library folder listing showed precisely these prior checkpoints.'},'validator_status':{'independently_verified_target_dimensions':v['confirmed_target_dimensions'],'reported_independently_verified_count':len(v['confirmed_target_dimensions']),'new_candidates_awaiting_validator':ns},'solver_verified_strict_new_dimensions':ns,'target_remaining_without_validator_confirmation':list(range(43,95)),'target_remaining_without_solver_candidate':[n for n in range(43,95) if n not in ns],'counts':counts,'new_certificates':best,'candidate_certificates':records,'best_exact_gamma_diagnostics':load('exact_best.json'),'n65_near_miss':load('n65_nearmiss.json'),'raw_compatible_certificate_file':certificate_file,'explicit_chains':proof['baseline_explicit_chains'],'new_chained_dimensions':[],'chain_note':'Tight n63 gamma > 1/65; tight n64 gamma > 1/66. n64 is separately optimized after insertion, not assumed chained. n65 exact near miss > 1/66.','preliminary_solver_exact_proofs':proof,'methods':dict(phase,**polish),'clean_parameter_archive':load('clean_archive.json'),'compact_rational_certificates':compact,'literature':{'Poliakova':'https://arxiv.org/abs/2609.23952','Callens_n63':'https://aixiv.online/abs/2611.00795','reported_n63_gamma':'66/4225','other_public_case_record':'https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/source-check/','reported_n64_gamma':'10213/670000','reported_covered_dimensions_43_to_94':list(range(43,58))+[63,64,65,66,67,79,80,81,82,83,84],'reported_remaining_literature_cases':list(range(58,63))+list(range(68,79))+list(range(85,95)),'qualification':'External source claims are not independently validated here. n63 and n64 are new to this project baseline, not claims of first-ever dimensions. Our exact gamma improves the two specified older values; no global record or priority asserted.'},'lean':{'generation_command':'python src/build_lean.py','generation_exit':0,'Lean_command':'lean lean/SLRC_Verified.lean','Lean_exit':127,'Lean_output':'lean: command not found','source_sha256':sha(leanpath),'generated_radius_by_n':{63:'3/193',64:'9/589'},'static_tokens':re.findall(r'\b(?:sorry|admit|axiom|native_decide)\b',body),'theorem_axiom_output':None,'soundness_axiom_output':None,'source_text':lean,'note':'Generated on copy, generator relaxed r to still-strict bounds independently rechecked; not kernel-checked.'},'logs':log,'reproduction_scripts':{f.name:f.read_text() for f in sorted(run.glob('*.py')) if f.name!='checkpoint.py'},'next_work':['Independent validator should check both best and compact raw certificates, supplied exact t and rational covers, verify n64 is direct witness not chain.','Prioritize literature-reported unresolved 58–62, 68–78, 85–94 while maintaining project target 43–94.','Probe n65 near-equality using alternate speed swaps and targeted partial-gap insertion; improve n64 below 1/66 only if exact.','Warm-start around n43 using better discrete phase/speed annealing, avoid repeated fixed one-replacement screens.','Recover complete pinned repository and Lean 4.19.0; no remote modifications.']}
out['execution_evidence']={'phase_filter_note':'Floating-point arc screening accelerates candidate discovery, not exhaustive proof of infeasibility; recovered strict candidates were exactly regenerated and verified.','exact_positive_coverage':'Repository closed interval checker and integer event sweep agree for best n=63 and 64; exact maximizing times independently evaluated in solver process.','repo_failure_witness_warning':'Previous validator flagged repository closed-mode failing witness can lie on covered endpoint; all positive claims use true coverage and direct exact attaining-point check, not returned failure witnesses.','best_comparison':'n43 new gamma 257153693/11000000000, above 1/44; n65 gamma 1537878833/101500000000, exceeds 1/66 by 1489/3349500000000.'}
fn='SLRC_SOLVER_CHECKPOINT_20261225T0216IST_02.json';dump(fn,out)
print(fn,(root/fn).stat().st_size,counts)
print(certificate_file,(root/certificate_file).stat().st_size)
