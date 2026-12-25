"""Use exact attainment-dual weights to generate phase options and constrain a large neighborhood.
Mandatory cover of every prior equality time, optional exact grid/gap rows with slacks.
MILP only suggests candidates; full interval exact check and SLP.
"""
from attainment_bound import *
from scipy.optimize import milp,Bounds,LinearConstraint
def hit(v,s,t,r):
 z=(s+v*t)%1;return min(z,1-z)<=r
def make_menu(c,T,weights,r,cap,seed):
 rng=random.Random(seed);v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];base=set(zip(v,s));D=math.lcm(r.denominator,*(t.denominator for t in T));opt=set(base)
 for w in range(1,cap+1):
  _,A=phase_arcs(w,T,r,D);score=[]
  for x,m in A:
   if m:score.append((sum(weights[j] for j in indices(m)),m,x))
  score.sort(reverse=True);seen=set()
  for k,m,x in score:
   if m in seen:continue
   seen.add(m);opt.add((w,F(x,D)))
   if len(seen)>=4:break
  for k,m,x in rng.sample(score,min(2,len(score))):opt.add((w,F(x,D)))
 return sorted(opt),base
def select(opts,base,mandatory,rows,n,K):
 m=len(opts);N=len(rows);I=[];J=[];lo=[];hi=[]
 def add(ids,l,u):
  i=len(lo);I.extend([i]*len(ids));J.extend(ids);lo.append(l);hi.append(u)
 add(list(range(m)),n,n);by=collections.defaultdict(list)
 for i,(w,z) in enumerate(opts):by[w].append(i)
 for ids in by.values():add(ids,0,1)
 add([i for i,x in enumerate(opts) if x not in base],0,K)
 for row in mandatory:
  if not row:return [],dict(status='no covering phase option')
  add(row,1,np.inf)
 for j,row in enumerate(rows):add(list(row)+[m+j],1,np.inf)
 A=coo_matrix((np.ones(len(I)),(I,J)),shape=(len(lo),m+N)).tocsc()
 obj=np.r_[np.array([.01*(x not in base)+1.e-7*x[0] for x in opts]),np.ones(N)]
 ans=milp(obj,integrality=np.r_[np.ones(m,dtype=int),np.zeros(N,dtype=int)],bounds=Bounds(np.zeros(m+N),np.ones(m+N)),constraints=LinearConstraint(A,lo,hi),options={'time_limit':10.,'mip_rel_gap':.05})
 ix=np.flatnonzero(ans.x[:m]>.5) if ans.x is not None else []
 sel=[opts[i] for i in ix] if len(ix)==n else []
 return sel,dict(status=int(ans.status),message=ans.message,objective=float(ans.fun) if ans.fun is not None else None,mandatory=len(mandatory),rows=N,options=m,solution=bool(sel))
def job(a,add,seed):
 c=a['certificate'];n=c['n'];T=list(map(F,a['attaining_times']));weights=a['dual_weights_num'];r=F(1,n+1)-F(1,10**9);K=a['minimum_changed_runners']+add;opts,base=make_menu(c,T,weights,r,min(a['cap'],4*n),seed)
 # exact hit sets via common denominators per point; avoid Fraction hot loop.
 ds=[z.denominator for w,z in opts];DD=math.lcm(r.denominator,*ds);scaled=[int(z*DD) for w,z in opts]
 def row(t):
  D=math.lcm(DD,t.denominator);S=D//DD;Tt=int(t*D);R=int(r*D)
  return tuple(i for i,((w,z),p) in enumerate(zip(opts,scaled)) if (x:=(w*Tt+p*S)%D)<=R or x>=D-R)
 mandatory=list(set(row(t) for t in T));rows=set(row(F(i,1009)) for i in range(1009));logs=[];bestc=None;bestg=float('inf')
 for k in range(4):
  sel,l=select(opts,base,mandatory,sorted(rows),n,K);l['iteration']=k
  if not sel:logs.append(l);break
  v=[w for w,z in sel];s=[z for w,z in sel];assert len(set(v))==n
  G=exact_gaps(v,s,r);l.update(selected=[[w,str(z)] for w,z in sel],changed=sum(x not in base for x in sel),gap_count=len(G),gap_measure=str(sum((b-a for a,b in G),F(0))))
  if not G:
   ok,iv,_=check_cover_exact(v,s,r);assert ok;cc=dict(n=n,v=v,s_num=[z.numerator for z in s],s_den=[z.denominator for z in s],delta_num=r.numerator,delta_den=r.denominator,disproves_up_to=math.ceil(1/r)-2,max_v=max(v),num_intervals=len(iv),exact_cover=True,speed_family='dual-targeted-large-neighborhood')
  else:
   g,z=slp_polish_worker((v,np.array(list(map(float,s))),45));cc=cert(v,z,g,'dual-targeted-large-neighborhood-SLP')
  q=F(cc['delta_num'],cc['delta_den']);l.update(certificate=cc,approx_gamma=float(q));logs.append(l)
  if cc['exact_cover'] and q<bestg:bestc=cc;bestg=q
  if cc['exact_cover'] and q<F(1,n+1):break
  old=len(rows)
  for a,b in G:rows.add(row((a+b)/2))
  if len(rows)==old:break
 return dict(n=n,seed=seed,mode=add,changed_budget=K,cap=min(a['cap'],4*n),target_radius=str(r),iterations=logs,certificate=bestc,approx_gamma=float(bestg) if bestc else None)
if __name__=='__main__':
 vals=[json.loads(l) for l in open(here/'attainment_results.jsonl')];jobs=[(a,add,260147000+i) for i,(a,add) in enumerate((a,2) for a in vals)]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=2) as ex:
  fs={ex.submit(job,*j):j[0]['n'] for j in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['changed_budget'],a['approx_gamma'],[(x['status'],x.get('gap_count')) for x in a['iterations']],flush=True)
    with open(here/'dual_targeted_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
