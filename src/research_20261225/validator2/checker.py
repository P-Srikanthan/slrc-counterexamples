"""Independent validator: exact sorted closed interval union and a separate scaled integer sweep."""
from fractions import Fraction as F
from math import ceil,floor,lcm
from collections import defaultdict
from hashlib import sha256
import json

def parse(c):
    n,v,num,den,p,q=(c[k] for k in ('n','v','s_num','s_den','delta_num','delta_den'))
    if type(n)!=int or n<=0 or not (len(v)==len(num)==len(den)==n):
        raise ValueError('dimension/vector length mismatch')
    if any(type(x)!=int for x in [*v,*num,*den,p,q]):
        raise ValueError('non-integer raw input')
    if min(v)<=0 or len(set(v))!=n: raise ValueError('speeds must be distinct positive integers')
    if min(den)<=0 or q<=0: raise ValueError('nonpositive denominator')
    s=[F(a,b)%1 for a,b in zip(num,den)];r=F(p,q)
    if not 0<=r<=F(1,2):raise ValueError('radius outside [0,1/2]')
    return n,v,s,r

def raw(n,v,s,r):
    return dict(n=n,v=v,s_num=[x.numerator for x in s],s_den=[x.denominator for x in s],delta_num=r.numerator,delta_den=r.denominator)

def id_of(n,v,s,r):
    return sha256(json.dumps([n,[(a,str(b)) for a,b in sorted(zip(v,s))],str(r)],separators=(',',':')).encode()).hexdigest()

def distance(v,s,t):
    z=[(a+b*t)%1 for a,b in zip(s,v)]
    return min(min(x,1-x) for x in z)

def union(v,s,r,keep_proof=False):
    # From |s_i+v_i t-k| <= r solve both inequalities, with feasible k by t∈[0,1].
    iv=[]
    for i,(vi,si) in enumerate(zip(v,s)):
        for k in range(ceil(si-r),floor(si+vi+r)+1):
            a=max(F(0),(k-si-r)/vi);b=min(F(1),(k-si+r)/vi)
            assert a<=b
            iv.append((a,b,i,k))
    iv.sort(key=lambda x:(x[0],-x[1],x[2],x[3]))
    frontier=F(0);gaps=[];proof=[]
    for a,b,i,k in iv:
        if a>frontier:gaps.append((frontier,a));frontier=a
        if b>frontier:
            frontier=b
            if keep_proof:proof.append([str(a),str(b),i,k])
    if frontier<1:gaps.append((frontier,F(1)))
    result={'covered':not gaps,'interval_count':len(iv),'gap_count':len(gaps),'endpoint_distances':[str(distance(v,s,F(0))),str(distance(v,s,F(1)))]}
    if gaps:
        shortest=min(gaps,key=lambda x:x[1]-x[0]);longest=max(gaps,key=lambda x:x[1]-x[0])
        for key,(a,b) in [('smallest_gap',shortest),('largest_gap',longest),('first_gap',gaps[0])]:
            t=(a+b)/2;d=distance(v,s,t);assert d>r
            result[key]={'open_interval':[str(a),str(b)],'width':str(b-a),'witness_t':str(t),'point_distance':str(d)}
    elif keep_proof:
        # Each extending interval touches/overlaps current; finite union cert stored as a chain.
        assert proof and F(proof[0][0])==0 and F(proof[-1][1])==1
        assert all(F(b[0])<=F(a[1]) for a,b in zip(proof,proof[1:]))
        result['independent_cover_chain']=proof
    return result

def sweep(v,s,r):
    # Separately enumerate integer-scaled intervals with conservative k=-1,...,v+1.
    D=lcm(r.denominator,*(a.denominator for a in s));V=lcm(*v);L=D*V
    rad=(r*D).numerator;ev=defaultdict(int);ev[0]=ev[L]=0
    for vi,si in zip(v,s):
        phase=(si*D).numerator;scale=V//vi
        for k in range(-1,vi+2):
            a=max(0,(D*k-phase-rad)*scale);b=min(L,(D*k-phase+rad)*scale)
            if a<=b:ev[a]+=1;ev[b]-=1
    active=0;prev=0;all_covered=True
    for x,d in sorted(ev.items()):
        if x>prev and active<=0:all_covered=False
        active+=d;prev=x
        assert active>=0
    assert active==0 and prev==L
    return all_covered and distance(v,s,F(0))<=r and distance(v,s,F(1))<=r

def examine(c,proof=False):
    n,v,s,r=parse(c)
    result=union(v,s,r,proof)
    assert result['covered']==sweep(v,s,r)
    result['integer_sweep_agrees']=True
    result['integer_speeds_period_one']=True
    threshold=F(1,n+1);valid=r<threshold and result['covered']
    return dict(id=id_of(n,v,s,r),raw=raw(n,v,s,r),strict_margin=str(threshold-r),strict_bound=r<threshold,coverage=result,status='PASS-exact' if valid else 'REJECT')

def strictly_open_cover(v,s,r):
    """Check open arcs at threshold; equality point if closed cover but open arcs fail."""
    iv=[]
    for vi,si in zip(v,s):
        for k in range(ceil(si-r),floor(si+vi+r)+1):
            iv.append(((k-si-r)/vi,(k-si+r)/vi))
    iv.sort(key=lambda x:(x[0],-x[1]))
    frontier=F(0)
    for a,b in iv:
        if a>=frontier:return False,frontier
        if b>frontier:frontier=b
        if frontier>1:return True,None
    return False,frontier
