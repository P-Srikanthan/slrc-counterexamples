from replace_exact import *
from polish_mutation import exact_result
from slp_polish import slp_polish_worker
from exact_verifier import exact_gamma
x=next(c for line in open(root/'run2/replace_results.jsonl') for c in json.loads(line)['certificates'] if c['n']==63)
v,s=parse(x)
lo=F(0);hi=F(x['delta_num'],x['delta_den']);best=s[-1]
for _ in range(42):
    mid=(lo+hi)/2; ph=exact_phase(exact_gaps(v[:-1],s[:-1],mid),v[-1],mid)
    if ph is not None:hi=mid;best=ph
    else:lo=mid
# Rational phase rounding to denominator 10^10, then exact maximizer.
s[-1]=F(round(best*10**10),10**10)
g,t=exact_gamma(v,s)
ok,ivs,_=check_cover_exact(v,s,g); z=min(min((a+b*t)%1,1-(a+b*t)%1) for b,a in zip(v,s))
assert ok and z==g
print('fixed phase optimized',g,t,float(g), 'margin',F(1,64)-g, 'cover',len(ivs),flush=True)
def cert(v,s,g,method,t=None):
    ok,ivs,_=check_cover_exact(v,s,g);assert ok
    n=len(v);m=math.ceil(1/g)-2
    return dict(n=n,disproves_up_to=m,v=v,s_num=[a.numerator for a in s],s_den=[a.denominator for a in s],delta_num=g.numerator,delta_den=g.denominator,speed_family=method,max_v=max(v),num_intervals=len(ivs),exact_gamma_witness_t=str(t) if t is not None else None)
fixed=cert(v,s,g,'fixed-phase-minimax-exact',t)
out=[fixed]
g1,ss=slp_polish_worker((v,np.array([float(a) for a in s]),45));sr=[F(round(float(a)*10**10),10**10)%1 for a in ss]
g2,t2=exact_gamma(v,sr);ok,ivs,_=check_cover_exact(v,sr,g2);z=min(min((a+b*t2)%1,1-(a+b*t2)%1) for b,a in zip(v,sr));assert ok and z==g2
print('SLP optimized',g2,t2,float(g2),'margin',F(1,64)-g2,'cover',len(ivs),flush=True)
out.append(cert(v,sr,g2,'SLP-exact-gamma',t2))
(root/'run2/tight63.json').write_text(json.dumps(out,indent=2))
