"""All strict radii at once for frozen context: complement of OPEN threshold coverage.
Residual closed intervals include singleton contacts, unlike finite r<tau screens.
For candidate speed w, strict phase constraint is open circular (-tau-wa,tau-wb).
Integer-scaled endpoints imply feasible open phase cell represented by midpoint between
consecutive integer endpoints. This exact test rules out EVERY radius <tau in frozen scope
if all feasible speeds within longest positive residual gap bound are exhausted."""
from one_free import *
from frozen_extend import phase_id
def open_intervals(v,s,r):
 D=math.lcm(r.denominator,*(x.denominator for x in s));L=D*math.lcm(*v);R=int(r*L);iv=[]
 for i,(w,z) in enumerate(zip(v,s)):
  p=int(z*D);f=L//(D*w);rad=int(r*D)
  for k in range(math.ceil(z-r),math.floor(z+w+r)+1):
   a=(k*D-p-rad)*f;b=(k*D-p+rad)*f
   if a<L and b>0:iv.append((a,b,i))
 iv.sort();return L,R,iv
def closed_gaps(iv,L,skip):
 end=0;out=[]
 for a,b,i in iv:
  if i==skip or b<=end:continue
  if a>=end:out.append((end,min(a,L)))
  end=b
  if end>L:break
 if end<=L:out.append((end,L))
 return sorted(out,key=lambda ab:ab[1]-ab[0],reverse=True)
def open_arcs(G,L,R,w):
 cur=[(0,L-1)]
 for a,b in G:
  length=2*R-w*(b-a)
  if length<=0:return []
  x=(-R-w*a)%L;y=x+length-1
  arcs=[(x,y)] if y<L else [(x,L-1),(0,y-L)]
  cur=[(max(l,c),min(h,d)) for l,h in cur for c,d in arcs if max(l,c)<=min(h,d)]
  if not cur:return []
 return cur
def recover(v,s,tau):
 for k in range(1,180):
  r=tau*(1-F(1,2**k));ok,iv,_=check_cover_exact(v,s,r)
  if ok:return raw(v,s,r,'exact-open-threshold-frozen-completion')
 raise AssertionError('strict cover extraction nonconvergent')
def job(c,seed,mode):
 v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];n=c['n']+mode;tau=F(1,n+1);L,R,iv=open_intervals(v,s,tau);cap=12000;rows=[];results=[]
 for i in [-1] if mode else range(n):
  G=closed_gaps(iv,L,i);maxwidth=G[0][1]-G[0][0] if G else 0
  bound=(2*R-1)//maxwidth if maxwidth else None;limit=min(cap,bound) if bound is not None else cap
  fixed=set(v) if mode else set(v)-{v[i]};tested=0;feasible=[]
  for w in range(1,limit+1):
   if w in fixed:continue
   tested+=1;A=open_arcs(G,L,R,w)
   if not A:continue
   a,b=max(A,key=lambda z:z[1]-z[0]);z=F(a+b+1,2*L)
   vv=v+[w] if mode else v.copy();ss=s+[z] if mode else s.copy()
   if not mode:vv[i]=w;ss[i]=z
   cc=recover(vv,ss,tau);feasible.append(w)
   results.append(dict(removed_speed=None if mode else v[i],added_speed=w,added_shift=str(z),certificate=cc))
  rows.append(dict(removed_speed=None if mode else v[i],gap_count=len(G),singleton_contacts=sum(a==b for a,b in G),max_gap_width=str(F(maxwidth,L)),strict_max_speed_bound=bound,cap_truncated=bound is None or bound>cap,speed_tests=tested,feasible_speeds=feasible))
 return dict(n=n,source_n=c['n'],seed=seed,mode=mode,source_certificate=c,stats=rows,results=results)
def fixture():
 # Intervals touching at 1/2 leave a point; endpoints covered from outside.
 assert closed_gaps([(-1,5,0),(5,11,1)],10,-1)==[(5,5)]
 assert closed_gaps([(-1,6,0),(5,11,1)],10,-1)==[]
 assert closed_gaps([(0,11,0)],10,-1)==[(0,0)]
 for w in range(1,10):
  for a in range(10):
   for b in range(a,11):
    A=open_arcs([(a,b)],10,1,w)
    for x in range(10):
     phase=F(2*x+1,2)
     expect=any(-1<w*a+phase-10*k and w*b+phase-10*k<1 for k in range(-2,15))
     assert any(l<=x<=h for l,h in A)==expect,(w,a,b,A,x)
if __name__=='__main__':
 fixture();print('open complement / arc fixtures PASS',flush=True)
 E=P['exact_equality_witnesses'];B=[x['certificate'] for x in P['global_best_numerical_diagnostics']]
 D={phase_id(c):c for c in E+B};remaining=set(V['remaining_target_dimensions']);Q={phase_id(c):c for c in E+[x['raw'] for x in V['audit_records'] if x['status']=='PASS-exact'] if c['n']+1 in remaining}
 jobs=[(c,260175000+i,0) for i,c in enumerate(D.values())]+[(c,260176000+i,1) for i,c in enumerate(Q.values())];print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=4) as p:
  fs={p.submit(job,*x):x[1] for x in jobs}
  for f in as_completed(fs):
   try:
    a=f.result();print(a['n'],a['seed'],a['mode'],sum(x['speed_tests'] for x in a['stats']),sum(x['cap_truncated'] for x in a['stats']),len(a['results']),flush=True)
    with open(here/'open_exact_results.jsonl','a') as o:o.write(json.dumps(a)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
