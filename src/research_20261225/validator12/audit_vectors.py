"""Independent exact validation of every submitted raw vector, not a solver search."""
from pathlib import Path
import sys,json,hashlib,collections
from concurrent.futures import ProcessPoolExecutor
from checker import *
root=Path(__file__).resolve().parent.parent;here=root/'validator12'
sys.path.insert(0,str(root/'validator/src'))
from exact_verifier import check_cover_exact
S=root/'SLRC_SOLVER_CHECKPOINT_20261225T1222IST_12.json';P=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T1137IST_11.json';C=root/'SLRC_SOLVER_CHECKPOINT_20261225T1222IST_12_CERTIFICATES.json'
s=json.load(open(S));p=json.load(open(P));prior={z['id']:z for z in p['audit_records']}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def phase(n,v,sh):return hashlib.sha256(json.dumps([n,sorted((a,str(b)) for a,b in zip(v,sh))],separators=(',',':')).encode()).hexdigest()
pending={}
def add(c,source):
 n,v,sh,r=parse(c);ident=id_of(n,v,sh,r);z=pending.setdefault(ident,dict(c=c,sources=[],claims=[],times=[]))
 z['sources'].append(source);z['claims'].append(c.get('exact_cover'))
 if c.get('exact_gamma_witness_t') is not None:z['times'].append(c['exact_gamma_witness_t'])
def integer_union(v,s,r):
 # Independently sort clipped integer endpoints rather than Fraction objects; return exact gap endpoints.
 D=lcm(r.denominator,*(x.denominator for x in s));V=lcm(*v);L=D*V;rad=int(r*D);iv=[]
 for w,z in zip(v,s):
  a=int(z*D);f=V//w
  for k in range(-1,w+2):
   lo=max(0,(D*k-a-rad)*f);hi=min(L,(D*k-a+rad)*f)
   if lo<=hi:iv.append((lo,hi))
 iv.sort();front=0;g=[]
 for a,b in iv:
  if a>front:g.append((front,a))
  if b>front:front=b
 if front<L:g.append((front,L))
 result=dict(covered=not g,interval_count=len(iv),gap_count=len(g),endpoint_distances=[str(distance(v,s,F(0))),str(distance(v,s,F(1)))])
 if g:
  for k,(a,b) in [('smallest_gap',min(g,key=lambda x:x[1]-x[0])),('largest_gap',max(g,key=lambda x:x[1]-x[0])),('first_gap',g[0])]:
   t=F(a+b,2*L);d=distance(v,s,t);assert d>r
   result[k]=dict(open_interval=[str(F(a,L)),str(F(b,L))],width=str(F(b-a,L)),witness_t=str(t),point_distance=str(d))
 return result
def validate_radius(v,sh,r,repo=True):
 # Two independent exact algorithms: sorted rational interval union and integer union + event sweep.
 z=integer_union(v,sh,r);assert z['covered']==sweep(v,sh,r);z['integer_event_sweep_agrees']=True
 q=union(v,sh,r);assert q=={k:w for k,w in z.items() if k!='integer_event_sweep_agrees'}
 z['rational_union_agrees']=True
 if repo:
  ok,_,t=check_cover_exact(v,sh,r);assert ok==z['covered'];z['repository_verifier_agrees']=True
  if t is not None:z['repository_failure_witness_is_strict']=distance(v,sh,t)>r
 return z
def audit(item):
 ident,e=item;c=e['c'];n,v,sh,r=parse(c);tau=F(1,n+1)
 cov=validate_radius(v,sh,r);assert all(x is None or x==cov['covered'] for x in e['claims'])
 th=cov.copy() if r==tau else validate_radius(v,sh,tau)
 status='PASS-exact' if r<tau and cov['covered'] else 'REJECT'
 z=dict(id=ident,raw=raw(n,v,sh,r),strict_margin=str(tau-r),strict_bound=r<tau,status=status,coverage=cov,at_conjecture_threshold=th,sources=e['sources'],already_audited_in_prior=ident in prior,phase_vector_sha256=phase(n,v,sh),integer_speeds_period_one=True)
 for t in set(e['times']):assert 0<=F(t)<=1 and distance(v,sh,F(t))==r and cov['covered']
 if not th['covered']:z['configuration_status']='REJECT-positive-gap'
 elif status=='PASS-exact':z['configuration_status']='PASS-exact'
 else:
  op,t=strictly_open_cover(v,sh,tau)
  if not op:
   assert distance(v,sh,t)==tau;z.update(configuration_status='REJECT-exact-equality',threshold_equality_witness=str(t))
  else:
   for k in range(1,121):
    rr=tau*(1-F(1,2**k))
    if integer_union(v,sh,rr)['covered']:
     d=examine(raw(n,v,sh,rr),proof=True);assert d['status']=='PASS-exact';z.update(configuration_status='PASS-derived',derived_certificate=d);break
   else:z['configuration_status']='PENDING'
 if ident in prior:assert prior[ident]['status']==status
 return z
def main():
 assert sha(C)==s['raw_compatible_certificate_sha256'] and json.load(open(C))==[]
 for m,rows in s['methods'].items():
  for i,a in enumerate(rows):add(a['certificate'],f'methods.{m}[{i}]')
 for name in ['best_exact_gamma_diagnostics','exact_equality_witnesses','compact_rational_certificates','clean_parameter_archive','new_certificates','external_certificates','known_control_search_certificates']:
  for i,c in enumerate(s[name]):add(c,f'{name}[{i}]')
 for name in ['best_numerical_diagnostics','exact_threshold_falsification_diagnostics','explicit_chains','candidate_certificates']:
  for i,a in enumerate(s[name]):add(a['certificate'],f'{name}[{i}]')
 for i,a in enumerate(s['exact_maximum_improvements']):
  add(a['source_certificate'],f'exact_maximum_improvements[{i}].source_certificate');add(a['certificate'],f'exact_maximum_improvements[{i}].certificate')
 print('unique radius records',len(pending),'aliases',sum(len(e['sources']) for e in pending.values()),flush=True)
 current=[]
 with ProcessPoolExecutor(max_workers=7) as ex:
  for i,z in enumerate(ex.map(audit,pending.items(),chunksize=2),1):
   current.append(z)
   if i%50==0:print(i,'/',len(pending),flush=True)
 target=[z for z in current if 43<=z['raw']['n']<=94];byphase=collections.defaultdict(list)
 for z in target:byphase[z['phase_vector_sha256']].append(z)
 checks=[]
 for a in s['all_trial_exact_threshold_screen']:
  z=byphase[a['phase_vector_sha256']][0];n,v,sh,r=parse(z['raw']);tau=F(1,n+1);t=F(a['falsification_time']);d=distance(v,sh,t)
  th=z['at_conjecture_threshold'];assert n==a['n'] and 0<=t<=1 and d==F(a['distance_at_time']) and tau==F(a['threshold'])
  assert a['closed_target_cover']==th['covered'] and not a['open_target_cover'];assert d==tau if th['covered'] else d>tau
  # Solver's first gap can differ at endpoints only if a different interval clipped; verify exact width and midpoint.
  if not th['covered']:
   g=th['first_gap'];assert F(g['width'])==F(a['positive_gap_width']) and F(g['witness_t'])==t
  checks.append(dict(n=n,phase_vector_sha256=z['phase_vector_sha256'],t=str(t),distance=str(d),threshold=str(tau),given_gap_width=a.get('positive_gap_width'),verified=True))
 best=[]
 for a in s['exact_threshold_falsification_diagnostics']:
  n,v,sh,r=parse(a['certificate']);tau=F(1,n+1);t=F(a['attaining_or_falsifying_time']);d=distance(v,sh,t);assert 0<=t<=1 and d==F(a['distance_at_time']);assert d==tau if a['closed_target_cover'] else d>tau
  best.append(dict(n=n,t=str(t),distance=str(d),threshold=str(tau),verified=True))
 baseline=[]
 for c in json.load(open(root/'validator/data/certificates_18_to_41.json')):
  n,v,sh,r=parse(c)
  for m in range(n,c['disproves_up_to']+1):
   vv=v+[max(v)+j+1 for j in range(m-n)];ss=sh+[F(0)]*(m-n)
   z=validate_radius(vv,ss,r);assert z['covered'] and r<F(1,m+1)
   baseline.append(dict(n=m,parent=n,added_speeds=vv[n:],added_shifts=[str(a) for a in ss[n:]],id=id_of(m,vv,ss,r),margin=str(F(1,m+1)-r),coverage=z))
 assert [a['n'] for a in baseline]==list(range(18,42))
 new=[z for z in current if z['id'] not in prior];records=p['audit_records']+new
 assert records[:len(prior)]==p['audit_records'] and len({z['id'] for z in records})==len(records)
 assert not any(z.get('derived_certificate') for z in current)
 tgt=[z for z in records if 43<=z['raw']['n']<=94];passes=[z for z in tgt if z['status']=='PASS-exact'];confirmed=sorted({z['raw']['n'] for z in passes});chains=[z['id'] for z in passes if F(z['raw']['delta_num'],z['raw']['delta_den'])<F(1,z['raw']['n']+2)]
 assert all(z['configuration_status'] in ['REJECT-positive-gap','REJECT-exact-equality'] for z in target)
 g=min((z for z in target if not z['at_conjecture_threshold']['covered']),key=lambda z:F(z['at_conjecture_threshold']['smallest_gap']['width']));diag=dict(n=g['raw']['n'],id=g['id'],threshold=str(F(1,g['raw']['n']+1)),**g['at_conjecture_threshold']['smallest_gap'])
 priorphase={phase(*parse(z['raw'])[:3]) for z in p['audit_records']}
 summary=dict(submitted_distinct=len(current),new_records=len(new),prior_aliases=len(current)-len(new),unique_trial_phase_vectors=len(byphase),new_phase_vectors=len(set(byphase)-priorphase),phase_status_counts=dict(collections.Counter(z[0]['configuration_status'] for z in byphase.values())),radius_status_counts=dict(collections.Counter(z['configuration_status'] for z in target)),all_screen_rows_verified=len(checks),all_best_rows_verified=len(best),smallest_gap=diag,confirmed_target_dimensions=confirmed,cumulative_target_records=len(tgt),cumulative_target_status_counts=dict(collections.Counter(z['status'] for z in tgt)),eligible_chains=chains,repository_non_strict_failure_witnesses=sum(z['at_conjecture_threshold'].get('repository_failure_witness_is_strict') is False for z in target))
 print(json.dumps(summary),flush=True)
 result=dict(schema='slrc-validator-checkpoint-v12',run_id='20261225T1240IST_12',target_dimensions=list(range(43,95)),confirmed_target_dimensions=confirmed,independently_verified_target_dimensions=confirmed,reported_independently_verified_count=len(confirmed),remaining_target_dimensions=sorted(set(range(43,95))-set(confirmed)),summary=summary,audit_records=records,current_submission_audit=current,new_record_ids=[z['id'] for z in new],prior_record_aliases=[dict(id=z['id'],new_sources=z['sources']) for z in current if z['id'] in prior],baseline=baseline,solver_screen_point_checks=checks,solver_best_point_checks=best,prior_audit_preservation=dict(prior_records=len(prior),preserved_exactly=True,new_distinct_records=len(new)),source_checkpoints=[dict(filename=S.name,library_id='libfile_b2104ab2c4a88191ae5eb738e0ec0a3a',sha256=sha(S)),dict(filename=C.name,library_id='libfile_2651340b67b4819195ec3290644b1787',sha256=sha(C))],prior_validator_checkpoints=[dict(filename=P.name,library_id='libfile_67e712e82eb0819198bda0e52a9a6a93',sha256=sha(P),confirmed_target_dimensions=p['confirmed_target_dimensions'])],source=p['source'],source_integrity_local=p['source_integrity_local'],lean=p['lean'],literature=p['literature'],primary_certificate_details=p['primary_certificate_details'],checker_source=(here/'checker.py').read_text(),audit_orchestration_source=Path(__file__).read_text(),automation_review=dict(task_name='SLRC Counterexample Solver',latest_completed_run_id='9abb1bd4-d77c-8330-ba2b-0f7e7d919518',latest_result_read=True),new_chaining=[])
 (here/'vector_audit.json').write_text(json.dumps(result,separators=(',',':')))
if __name__=='__main__':main()
