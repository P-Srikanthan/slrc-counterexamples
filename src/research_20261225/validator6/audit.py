from pathlib import Path
import sys,json,hashlib,collections,os
from concurrent.futures import ProcessPoolExecutor
from checker import *
root=Path(__file__).resolve().parent.parent; here=root/'validator6'
sys.path.insert(0,str(root/'validator/src'))
from exact_verifier import check_cover_exact
S=root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06.json';P=root/'SLRC_VALIDATOR_CHECKPOINT_20261225T0539IST_05.json';C=root/'SLRC_SOLVER_CHECKPOINT_20261225T0617IST_06_CERTIFICATES.json'
s=json.load(open(S));p=json.load(open(P));prior={z['id']:z for z in p['audit_records']}
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def phase(n,v,sh):return hashlib.sha256(json.dumps([n,sorted((a,str(b)) for a,b in zip(v,sh))],separators=(',',':')).encode()).hexdigest()
pending={}
def add(c,source):
 n,v,sh,r=parse(c); ident=id_of(n,v,sh,r)
 z=pending.setdefault(ident,dict(c=c,sources=[],claims=[],times=[]))
 z['sources'].append(source)
 z['claims'].append(c.get('exact_cover'))
 if 'exact_gamma_witness_t' in c:z['times'].append(c['exact_gamma_witness_t'])
def redundant(v,sh,r,cover):
 ok,_,t=check_cover_exact(v,sh,r);assert ok==cover['covered']
 if t is not None:cover['repository_failure_witness_is_strict']=distance(v,sh,t)>r
 cover['repository_verifier_agrees']=True
def audit(item):
 ident,e=item;c=e['c'];n,v,sh,r=parse(c);tau=F(1,n+1)
 z=examine(c,proof=False);redundant(v,sh,r,z['coverage'])
 assert all(k is None or k==z['coverage']['covered'] for k in e['claims'])
 z.update(sources=e['sources'],already_audited_in_prior=ident in prior,phase_vector_sha256=phase(n,v,sh),reported_attaining_times=[])
 for t in set(e['times']):
  tt=F(t);d=distance(v,sh,tt);z['reported_attaining_times'].append(dict(t=str(tt),distance=str(d),verified=0<=tt<=1 and d==r and z['coverage']['covered']))
 th=union(v,sh,tau);assert th['covered']==sweep(v,sh,tau);redundant(v,sh,tau,th);th['integer_sweep_agrees']=True;z['at_conjecture_threshold']=th
 if not th['covered']:
  z['configuration_status']='REJECT-positive-gap'
 elif z['status']=='PASS-exact':
  z['configuration_status']='PASS-exact'
 else:
  op,t=strictly_open_cover(v,sh,tau)
  if not op:
   assert 0<=t<=1 and distance(v,sh,t)==tau
   z['configuration_status']='REJECT-exact-equality';z['threshold_equality_witness']=str(t)
  else:
   # Fixed vector only: derive strict radius by compactness, if this fires.
   for k in range(1,121):
    rr=tau*(1-F(1,2**k))
    if union(v,sh,rr)['covered']:
     d=examine(raw(n,v,sh,rr),proof=True);assert d['status']=='PASS-exact';redundant(v,sh,rr,d['coverage']);z['derived_certificate']=d;z['configuration_status']='PASS-derived';break
   else:z['configuration_status']='PENDING'
 if ident in prior: assert prior[ident]['status']==z['status']
 return z
def reconstruct(row):
 v=row['certificate']['v'];ch=row['best_chain'];n=len(v)
 assert all(type(i)==int and 0<=i<n and type(k)==int for i,k in ch)
 assert ch[0][0]==ch[-1][0] and ch[-1][1]-ch[0][1]==v[ch[0][0]]
 ed={}
 for (i,k),(j,l) in zip(ch,ch[1:]):
  A=F(k,v[i])-F(l,v[j]);B=F(1,v[i])+F(1,v[j]);key=(j,i)
  if key not in ed or A<ed[key][0]:ed[key]=(A,B)
 return v,ed
def obstructions():
 by={(m,a['seed']):a for m in ['cycle','repair','polytope'] for a in s['methods'][m]};res=[];pairs=[]
 for a in s['exact_fixed_chain_cycle_obstructions']:
  v,E=reconstruct(by[a['method'],a['seed']]);n=len(v);tau=F(1,n+1);es=a.get('cycle_edges',[])
  if not es:
   res.append(dict(method=a['method'],seed=a['seed'],n=n,verified=False,reason='no cycle asserted'));continue
  A=B=F(0)
  # cycle is enumerated backward relative to edge direction; check balanced flow and connectivity.
  assert all(e['from_index']==f['to_index'] for e,f in zip(es,es[1:]+es[:1]))
  for e in es:
   i,j=e['from_index'],e['to_index'];aa,bb=E[i,j]
   assert (aa,bb)==(F(e['constant']),F(e['radius_coefficient']))
   assert (v[i],v[j])==(e['from_speed'],e['to_speed'])
   A+=aa;B+=bb
  bound=-A/B;assert bound==F(a['negative_cycle_bound']) and bound-tau==F(a['bound_minus_threshold']) and tau==F(a['threshold'])
  res.append(dict(method=a['method'],seed=a['seed'],n=n,verified=True,bound=str(bound),margin=str(bound-tau),sum_constant=str(A),sum_radius_coefficient=str(B)))
 for a in s['exact_disjoint_pair_obstructions']:
  v,E=reconstruct(by['cycle',a['source_cycle_seed']]);n=len(v);used=set();pp=[]
  for q in a['pairs']:
   i,j=q['indices'];assert i!=j and not ({i,j}&used);used.update([i,j])
   assert q['speeds']==[v[i],v[j]]
   x,y=E[i,j],E[j,i]
   # Pair edge records may be in either orientation.
   assert sorted([x,y])==sorted(zip(map(F,q['edge_constants']),map(F,q['radius_coefficients'])))
   A=x[0]+y[0];B=x[1]+y[1];bound=-A/B
   assert bound==F(q['bound'])==F(1,n+1)
   pp.append(dict(speeds=q['speeds'],sum_constant=str(A),sum_radius_coefficient=str(B),bound=str(bound)))
  assert len(pp)==a['pair_count'];pairs.append(dict(n=n,verified=True,count=len(pp),pairs=pp))
 return res,pairs
def main():
 assert sha(C)==s['raw_compatible_certificate_sha256'];assert json.load(open(C))==[]
 for m,rows in s['methods'].items():
  for i,a in enumerate(rows):add(a['certificate'],f'methods.{m}[{i}]')
 for name in ['best_exact_gamma_diagnostics','exact_equality_witnesses','compact_rational_certificates','clean_parameter_archive','new_certificates','external_certificates','known_control_search_certificates']:
  for i,c in enumerate(s[name]):add(c,f'{name}[{i}]')
 for name in ['best_numerical_diagnostics','exact_threshold_falsification_diagnostics','explicit_chains','candidate_certificates']:
  for i,a in enumerate(s[name]):add(a['certificate'],f'{name}[{i}]')
 print('unique normalized radius records',len(pending),'aliases',sum(len(x['sources']) for x in pending.values()),flush=True)
 current=[]
 with ProcessPoolExecutor(max_workers=6) as ex:
  for i,z in enumerate(ex.map(audit,pending.items(),chunksize=2),1):
   current.append(z)
   if i%25==0:print(i,'/',len(pending),flush=True)
 target=[z for z in current if 43<=z['raw']['n']<=94];byphase=collections.defaultdict(list)
 for z in target:byphase[z['phase_vector_sha256']].append(z)
 screen=[]
 for a in s['all_trial_exact_threshold_screen']:
  z=byphase[a['phase_vector_sha256']][0];n,v,sh,r=parse(z['raw']);tau=F(1,n+1);t=F(a['falsification_time']);dist=distance(v,sh,t)
  assert n==a['n'] and 0<=t<=1 and dist==F(a['distance_at_time'])>=tau==F(a['threshold'])
  assert a['closed_target_cover']==z['at_conjecture_threshold']['covered'] and not a['open_target_cover']
  assert (dist==tau)==(z['configuration_status']=='REJECT-exact-equality')
  screen.append(dict(n=n,phase_vector_sha256=z['phase_vector_sha256'],t=str(t),distance=str(dist),threshold=str(tau),verified=True,equality=dist==tau))
 best=[]
 for a in s['exact_threshold_falsification_diagnostics']:
  n,v,sh,r=parse(a['certificate']);t=F(a['attaining_or_falsifying_time']);dist=distance(v,sh,t);assert 0<=t<=1 and dist==F(a['distance_at_time'])>=F(1,n+1)
  best.append(dict(n=n,t=str(t),distance=str(dist),threshold=str(F(1,n+1)),verified=True))
 # Baseline: independent exact rational union, integer sweep, and redundant repo check.
 baseline=[]
 for c in json.load(open(root/'validator/data/certificates_18_to_41.json')):
  n,v,sh,r=parse(c)
  for m in range(n,c['disproves_up_to']+1):
   vv=v+[max(v)+j+1 for j in range(m-n)];ss=sh+[F(0)]*(m-n)
   z=examine(raw(m,vv,ss,r));redundant(vv,ss,r,z['coverage']);assert z['status']=='PASS-exact'
   baseline.append(dict(n=m,parent=n,added_speeds=vv[n:],added_shifts=list(map(str,ss[n:])),id=z['id'],margin=z['strict_margin'],coverage=z['coverage']))
 assert [z['n'] for z in baseline]==list(range(18,42))
 ob,pairs=obstructions()
 print('cycle and pair checks',len(ob),len(pairs),flush=True)
 new=[z for z in current if z['id'] not in prior];records=p['audit_records']+new
 assert records[:len(prior)]==p['audit_records'] and len({z['id'] for z in records})==len(records)
 confirmed=sorted({z['raw']['n'] for z in records if 43<=z['raw']['n']<=94 and z['status']=='PASS-exact'})
 assert not any(z.get('derived_certificate') for z in current)
 statuses={k:collections.Counter(z['configuration_status'] for z in zs) for k,zs in byphase.items()}
 assert all(len(c)==1 for c in statuses.values())
 phcounts=collections.Counter(next(iter(c)) for c in statuses.values())
 eq=[zs[0] for zs in byphase.values() if zs[0]['configuration_status']=='REJECT-exact-equality'];gap=[zs[0] for zs in byphase.values() if zs[0]['configuration_status']=='REJECT-positive-gap']
 g=min(gap,key=lambda z:F(z['at_conjecture_threshold']['smallest_gap']['width']))
 diag=dict(n=g['raw']['n'],id=g['id'],threshold=str(F(1,g['raw']['n']+1)),**g['at_conjecture_threshold']['smallest_gap'])
 assert len(byphase)==250
 tgt=[z for z in records if 43<=z['raw']['n']<=94];passes=[z for z in tgt if z['status']=='PASS-exact'];ch=[z['id'] for z in passes if F(z['raw']['delta_num'],z['raw']['delta_den'])<F(1,z['raw']['n']+2)]
 summary=dict(submitted_distinct=len(current),new_records=len(new),prior_aliases=len(current)-len(new),unique_trial_phase_vectors=len(byphase),phase_status_counts=dict(phcounts),equality_dimensions=sorted({z['raw']['n'] for z in eq}),equality_count_by_n=dict(sorted(collections.Counter(z['raw']['n'] for z in eq).items())),all_screen_rows_verified=len(screen),all_best_rows_verified=len(best),cycle_bounds_verified=sum(a['verified'] for a in ob),threshold_equal_cycle_bounds=sum(a.get('margin')=='0' for a in ob),disjoint_pair_counts={a['n']:a['count'] for a in pairs},smallest_gap=diag,confirmed_target_dimensions=confirmed,cumulative_target_records=len(tgt),cumulative_target_status_counts=dict(collections.Counter(z['status'] for z in tgt)),eligible_chains=ch)
 print(json.dumps(summary),flush=True)
 result=dict(schema='slrc-validator-checkpoint-v6',run_id='20261225T0642IST_06',target_dimensions=list(range(43,95)),confirmed_target_dimensions=confirmed,independently_verified_target_dimensions=confirmed,reported_independently_verified_count=len(confirmed),remaining_target_dimensions=sorted(set(range(43,95))-set(confirmed)),summary=summary,audit_records=records,current_submission_audit=current,new_record_ids=[z['id'] for z in new],prior_record_aliases=[dict(id=z['id'],new_sources=z['sources']) for z in current if z['id'] in prior],baseline=baseline,solver_screen_point_checks=screen,solver_best_point_checks=best,independent_cycle_checks=ob,independent_disjoint_pair_checks=pairs,prior_audit_preservation=dict(prior_records=len(prior),preserved_exactly=True,new_distinct_records=len(new)),source_checkpoints=[dict(filename=S.name,library_id='libfile_b4447d1b345c8191a2da27980b95e433',sha256=sha(S)),dict(filename=C.name,library_id='libfile_d51f51ce4a2081918699474428d34378',sha256=sha(C))],prior_validator_checkpoints=[dict(filename=P.name,library_id='libfile_63dc115c17e48191bbed950721ff7d1b',sha256=sha(P),confirmed_target_dimensions=p['confirmed_target_dimensions'])],source=p['source'],source_integrity_local=p['source_integrity_local'],lean=p['lean'],literature=p['literature'],primary_certificate_details=p['primary_certificate_details'],checker_source=(here/'checker.py').read_text(),audit_orchestration_source=Path(__file__).read_text(),automation_review=dict(task_name='SLRC Counterexample Solver',latest_completed_run_id='d46681f5-1ccc-8330-bd14-de6437b557d5',latest_result_read=True),new_chaining=[],next_action=['No acceptance at equality; require strict radius and full exact cover.','Cycle obstructions constrain only retained interval transitions, not all topologies.','Continue testing remaining dimensions when strict candidates appear.'])
 (here/'audit.json').write_text(json.dumps(result,separators=(',',':')))
if __name__=='__main__':main()
