"""Reproduce the curated extension JSONs from the archived completed checkpoints."""
import json
from pathlib import Path
from fractions import Fraction as F
repo=Path(__file__).resolve().parent.parent
archive=repo/'src/research_20261225'

def main():
    # Derive primary sets from recorded solver results, match independent audit IDs.
    from independent_checker import parse,id_of,examine,distance
    from exact_verifier import check_cover_exact
    audit=json.loads((archive/'SLRC_VALIDATOR_CHECKPOINT_20261225T1240IST_12.json').read_text())
    passes={r['id']:r for r in audit['audit_records'] if r['status']=='PASS-exact'}
    own=[];external=[]
    for f in sorted(archive.glob('SLRC_SOLVER*.json')):
     if f.stem.endswith('CERTIFICATES'):continue
     d=json.loads(f.read_text())
     for key,out,kind in [('new_certificates',own,'project-search'),('external_certificates',external,'external-import')]:
      for c in d.get(key,[]):
       n,v,s,r=parse(c);i=id_of(n,v,s,r)
       assert i in passes,(n,i)
       chk=examine(c,True);assert chk['status']=='PASS-exact'
       ok,ivs,_=check_cover_exact(v,s,r);assert ok
       assert distance(v,s,F(c['exact_gamma_witness_t']))==r
       rec=dict(c,disproves_up_to=n,num_intervals=len(ivs),certificate_id=i,origin=kind,solver_checkpoint=f.name,validator_checkpoint='SLRC_VALIDATOR_CHECKPOINT_20261225T1240IST_12.json',strict_margin=str(F(1,n+1)-r))
       out.append(rec)
    own.sort(key=lambda c:c['n']);external.sort(key=lambda c:c['n'])
    assert [c['n'] for c in own]==[63,64,65,66]
    assert len(external)==23
    assert sorted({c['n'] for c in own+external})==audit['confirmed_target_dimensions']
    def write(name,records):
     (repo/'data'/name).write_text(json.dumps(records,indent=2)+'\n')
    write('certificates_63_to_66.json',own)
    write('certificates_external_20261225.json',external)
    # Improved n41 control at tighter proven bound; not a new dimension.
    f=next(archive.glob('SLRC_SOLVER*01.json'));d=json.loads(f.read_text());a=d['n41_seed_improvement'];c=dict(a['certificate']);n,v,s,r=parse(c);g=F(a['reported_exact_gamma']);assert id_of(n,v,s,r) in passes
    assert examine(c)['status']=='PASS-exact'
    c.update(delta_num=g.numerator,delta_den=g.denominator,origin='project-search-control',solver_checkpoint=f.name,validator_checkpoint='SLRC_VALIDATOR_CHECKPOINT_20261225T1240IST_12.json',strict_margin=str(F(1,n+1)-g))
    n,v,s,r=parse(c);assert examine(c)['status']=='PASS-exact';ok,ivs,_=check_cover_exact(v,s,r);assert ok
    c.update(num_intervals=len(ivs),certificate_id=id_of(n,v,s,r),disproves_up_to=n)
    write('certificate_n41_improved.json',[c])
    # Store all strict candidate IDs from cumulative independent audit for replay, not just representative records.
    target=set(audit['target_dimensions']);allpass=[r for r in passes.values() if r['raw']['n'] in target]
    assert len(allpass)==148
    write('audit_pass_records_20261225.json',allpass)
    for rec in own+external: print(rec['origin'],rec['n'],str(F(rec['delta_num'],rec['delta_den'])),rec['strict_margin'],rec['num_intervals'],rec['max_v'])
    print('archive files',sum(1 for f in archive.rglob('*') if f.is_file()))

if __name__ == "__main__":
    main()
