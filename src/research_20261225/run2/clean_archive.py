from replace_exact import *
x=next(c for line in open(root/'run2/replace_results.jsonl') for c in json.loads(line)['certificates'] if c['n']==63)
v,s=parse(x);idxA=[i for i,a in enumerate(s) if a==F(65,128)];idxB=[i for i,a in enumerate(s) if a==F(63,64)]
r=F(1,64)-F(1,10000000);out=[]
for d in range(54,81):
 for e in range(54,81):
  ss=s.copy()
  for i in idxA:ss[i]=F(1,2)+F(1,2*d)
  for i in idxB:ss[i]=1-F(1,e)
  a,b=float_intervals(v[:-1],ss[:-1],float(r));lo,hi=float_gaps(a,b,-1)
  for den in range(58,75):
   if len(lo):
    ll=(1/den+128*lo)%1;uu=ll+128*(hi-lo)
    # gap's endpoints must be within one integer-centered arc. Accept near roundoff.
    if not np.all(((ll<=float(r)+1e-10)&(uu<=float(r)+1e-10))|((ll>=1-float(r)-1e-10)&(uu<=1+float(r)+1e-10))):continue
   ss[-1]=F(1,den);ok,ivs,_=check_cover_exact(v,ss,r)
   if ok:out.append(dict(n=63,disproves_up_to=63,v=v,s_num=[a.numerator for a in ss],s_den=[a.denominator for a in ss],delta_num=r.numerator,delta_den=r.denominator,speed_family='clean-structural-parameters',max_v=max(v),num_intervals=len(ivs),parameters=[d,e,den]))
print('archived',len(out),flush=True)
(root/'run2/clean_archive.json').write_text(json.dumps(out,indent=2))
