"""Exact lower bound on number of modified runners needed to beat an equality seed.
Every attaining time must be hit by a modified runner strictly below tau. Enumerate ALL open phase
coverage masks at these exact rational times for every positive speed <= cap. Rational feasible dual
of a finite set cover yields a lower bound, independent of retained interval topology.
"""
from pair_cegar import *
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
def attainment(v,s,r):
 D=math.lcm(r.denominator,*(z.denominator for z in s));L=D*math.lcm(*v);R=int(r*D);iv=[]
 for w,z in zip(v,s):
  f=L//(D*w);p=int(z*D)
  for k in range(math.ceil(z-r),math.floor(z+w+r)+1):
   a=(D*k-p-R)*f;b=(D*k-p+R)*f
   if a<=L and b>=0:iv.append((a,b))
 iv.sort();end=0;T=[]
 for a,b in iv:
  if b<=end:continue
  if a>=end:assert a==end;T.append(F(end,L))
  end=b
  if end>L:break
 if end==L:T.append(F(1))
 T=sorted(set(t%1 for t in T));assert T
 for t in T:
  z=[(q+w*t)%1 for w,q in zip(v,s)];assert min(min(x,1-x) for x in z)==r
 return T
def open_masks(w,T,r,D):
 rad=int(r*D);ev=collections.defaultdict(lambda:[0,0]);act=0
 for i,t in enumerate(T):
  x=(-w*int(t*D))%D;a=(x-rad)%D;b=(x+rad)%D;bit=1<<i
  ev[a][0]|=bit;ev[b][1]|=bit
  if a>b:act|=bit
 masks=set()
 # For points immediately to the right of each endpoint: remove ends, then add starts.
 # At endpoints themselves membership can only be a subset of one of the adjacent open cells.
 for x,(a,b) in sorted(ev.items()):
  act&=~b;act|=a;masks.add(act)
 return masks
def indices(m):
 while m:
  k=m&-m;yield k.bit_length()-1;m^=k
def job(c,cap):
 n=c['n'];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(1,n+1);T=attainment(v,s,r);D=math.lcm(r.denominator,*(t.denominator for t in T));M=set();maxhits=0;maxspeed=0
 for w in range(1,cap+1):
  masks=open_masks(w,T,r,D);M.update(masks);k=max(z.bit_count() for z in masks)
  if k>maxhits:maxhits=k;maxspeed=w
 M.discard(0);L=sorted(M,key=lambda z:(-z.bit_count(),z));N=len(T);I=[];J=[]
 for i,m in enumerate(L):
  ix=list(indices(m));I.extend([i]*len(ix));J.extend(ix)
 A=coo_matrix((np.ones(len(I)),(I,J)),shape=(len(L),N)).tocsr()
 res=linprog(-np.ones(N),A_ub=A,b_ub=np.ones(len(L)),bounds=(0,1),method='highs')
 assert res.success
 # Exact rational certification, safe even if the LP solved with a numerical tolerance.
 Q=10**8;weights=[max(0,int(math.floor(float(x)*Q))) for x in res.x];den=max(Q,max(sum(weights[j] for j in indices(m)) for m in L))
 assert all(sum(weights[j] for j in indices(m))<=den for m in L)
 val=F(sum(weights),den);lb=math.ceil(val)
 # uniform weight bound independently exact.
 uniform=F(N,maxhits)
 return dict(n=n,cap=cap,certificate=c,attaining_times=[str(t) for t in T],number_attainment_times=N,unique_open_phase_masks=len(L),max_hit_count=maxhits,max_hit_speed=maxspeed,uniform_fraction=str(uniform),weighted_rational_bound=str(val),minimum_changed_runners=lb,dual_weights_num=weights,dual_weights_den=den,dual_constraints_checked=len(L),lp_status=int(res.status),lp_message=res.message)
if __name__=='__main__':
 jobs=[(c,8*c['n']) for c in P['best_exact_gamma_diagnostics']]
 print('jobs',len(jobs),flush=True)
 with ProcessPoolExecutor(max_workers=2) as ex:
  fs={ex.submit(job,*j):j[0]['n'] for j in jobs}
  for f in as_completed(fs):
   try:
    x=f.result();print(x['n'],x['number_attainment_times'],x['unique_open_phase_masks'],x['max_hit_count'],x['weighted_rational_bound'],x['minimum_changed_runners'],flush=True)
    with open(here/'attainment_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
   except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
