from replace_exact import *
from exact_verifier import exact_gamma
from concurrent.futures import ProcessPoolExecutor,as_completed
def run(c):
 n=c['n'];v,s=parse(c);r=F(1,n+1)-F(1,10**8)
 f=np.array([float(a) for a in s]);hits=[]
 for D in list(range(50,1501))+[1800,2000,2500,3000,4000,5000,10000]:
    z=np.rint(f*D).astype(int)%D
    a,b=float_intervals(v,z/D,float(r));lo,hi=float_gaps(a,b,-1)
    if len(lo):continue
    sr=[F(int(a),D) for a in z];ok,ivs,_=check_cover_exact(v,sr,r)
    if ok:
        g,t=exact_gamma(v,sr)
        ok,ivs,_=check_cover_exact(v,sr,g);dist=min(min((a+b*t)%1,1-(a+b*t)%1) for b,a in zip(v,sr))
        assert ok and dist==g and g<F(1,n+1)
        return dict(n=n,disproves_up_to=math.ceil(1/g)-2,v=v,s_num=[a.numerator for a in sr],s_den=[a.denominator for a in sr],delta_num=g.numerator,delta_den=g.denominator,speed_family='compact-common-denominator-snap',max_v=max(v),num_intervals=len(ivs),exact_gamma_witness_t=str(t),common_denominator=D)
 return None
if __name__=='__main__':
 a=json.load(open(root/'run2/lean_build/data/certificates_18_to_41.json'))
 with ProcessPoolExecutor(max_workers=2) as p:
    out=[]
    for x in p.map(run,a):
        if x:print(x['n'],x['common_denominator'],F(x['delta_num'],x['delta_den']),flush=True);out.append(x)
 (root/'run2/compact.json').write_text(json.dumps(out,indent=2))
