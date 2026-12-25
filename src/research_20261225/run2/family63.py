from replace_exact import *
from slp_polish import slp_polish_worker,exact_peaks_fast
from exact_verifier import exact_gamma
x=next(c for line in open(root/'run2/replace_results.jsonl') for c in json.loads(line)['certificates'] if c['n']==63)
v,s=parse(x)
# Shared structural parameters. For each gamma approximation, exact-check best small-denominator candidates.
idxA=[i for i,a in enumerate(s) if a==F(65,128)]
idxB=[i for i,a in enumerate(s) if a==F(63,64)]
print('parameter indices',idxA,idxB,flush=True)
scores=[]
for d in range(54,81):
 for e in range(54,81):
  ss=s.copy()
  for i in idxA:ss[i]=F(1,2)+F(1,2*d)
  for i in idxB:ss[i]=1-F(1,e)
  # phase menu around 1/66, minimize target via interval arcs
  r=F(1,64)-F(1,10000000)
  ph=exact_phase(exact_gaps(v[:-1],ss[:-1],r),v[-1],r)
  if ph is None:continue
  for den in range(58,75):
   ss[-1]=F(1,den)
   ok,ivs,_=check_cover_exact(v,ss,r)
   if ok:scores.append((d,e,den,ss.copy()))
print('strict clean phase combinations',len(scores),flush=True)
best=[]
for d,e,den,ss in scores:
 g=exact_peaks_fast(np.array(v,dtype=float),np.array([float(a) for a in ss]))[0]
 best.append((g,d,e,den,ss))
best.sort(key=lambda x:x[0])
out=[]
for g,d,e,den,ss in best[:5]:
 r,t=exact_gamma(v,ss);ok,ivs,_=check_cover_exact(v,ss,r);dist=min(min((a+b*t)%1,1-(a+b*t)%1) for b,a in zip(v,ss));assert ok and dist==r and r<F(1,64)
 c=dict(n=63,disproves_up_to=math.ceil(1/r)-2,v=v,s_num=[a.numerator for a in ss],s_den=[a.denominator for a in ss],delta_num=r.numerator,delta_den=r.denominator,speed_family='clean-structural-parameters',max_v=max(v),num_intervals=len(ivs),exact_gamma_witness_t=str(t),parameters=[d,e,den]);out.append(c)
 print('strict',d,e,den,r, float(r), 'margin',F(1,64)-r,flush=True)
(root/'run2/clean63.json').write_text(json.dumps(out,indent=2))
