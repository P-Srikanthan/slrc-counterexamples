"""One-runner replacement via feasible phase arc intersection, with exact final reconstruction."""
from fractions import Fraction as F
import numpy as np, json, sys, math, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'run/solver_src'))
from exact_verifier import check_cover_exact
prior=json.load(open(root/'SLRC_SOLVER_CHECKPOINT_20261225T0110IST_01.json'))
structure={x['n']:x for x in prior['methods']['truncated_pol_public_rules_search']['best']}
polish={x['n']:x['certificate'] for x in prior['methods']['structural_polish']}
smooth=[x['certificate'] for k in ['smooth_search','speed_swap_search'] for x in prior['methods'][k]]
def parse(c): return c['v'],[F(a,b) for a,b in zip(c['s_num'],c['s_den'])]
def float_intervals(v,s,r):
    a=[];b=[]
    for vi,si in zip(v,s):
        k=np.arange(-1,vi+2);l=(k-float(si)-r)/vi;u=(k-float(si)+r)/vi
        m=(l<=1)&(u>=0);a.append(np.maximum(l[m],0));b.append(np.minimum(u[m],1))
    return a,b
def float_gaps(a,b,drop):
    aa=np.concatenate([x for i,x in enumerate(a) if i!=drop]);bb=np.concatenate([x for i,x in enumerate(b) if i!=drop]);idx=aa.argsort();aa=aa[idx];bb=bb[idx];u=np.maximum.accumulate(bb)
    st=np.r_[0,u];en=np.r_[aa,1];m=en>st+1e-13;return st[m],en[m]
def exact_gaps(v,s,r):
    intervals=[]
    for vi,si in zip(v,s):
        for k in range(math.ceil(si-r),math.floor(si+vi+r)+1):
            intervals.append((max(F(0),(k-si-r)/vi),min(F(1),(k-si+r)/vi)))
    intervals.sort();end=F(0);g=[]
    for a,b in intervals:
        if a>end:g.append((end,a))
        end=max(end,b)
    if end<1:g.append((end,F(1)))
    return g
def exact_phase(gaps,v,r):
    if not gaps:return F(0)
    gap=max(gaps,key=lambda x:x[1]-x[0]);a,b=gap
    L=-r-v*a;R=r-v*b
    if L>R:return None
    center=(L+R)/2
    for a,b in gaps:
        l=-r-v*a;u=r-v*b
        if l>u:return None
        k=round(center-(l+u)/2)
        L=max(L,l+k);R=min(R,u+k)
        if L>R:return None
    return ((L+R)/2)%1
def job(spec):
    n,label,c=spec;vs,ss=parse(c);r=F(1,n+1)-F(1,10**9);rf=float(r);a,b=float_intervals(vs,ss,rf)
    drops=range(len(vs)) if len(vs)==n else [-1]; results=[];tested=0;closest=None;feasible=0
    for drop in drops:
        vv=[v for i,v in enumerate(vs) if i!=drop];su=[s for i,s in enumerate(ss) if i!=drop]
        lo,hi=float_gaps(a,b,drop); candidates=np.array([v for v in range(1, max(512,6*n)+1) if v not in vv and (drop==-1 or v!=vs[drop])],dtype=np.int64)
        tested+=len(candidates)
        if len(lo)==0: cand=candidates;slack=np.full(len(cand),2*rf)
        else:
            ix=np.argmax(hi-lo); center=-(hi[ix]+lo[ix])*candidates/2
            # Arc nearest to reference center, then max lower/min upper.
            mid=-(lo[:,None]+hi[:,None])*candidates[None,:]/2
            shift=np.rint(center[None,:]-mid)
            left=np.max(-rf-lo[:,None]*candidates[None,:]+shift,axis=0)
            right=np.min(rf-hi[:,None]*candidates[None,:]+shift,axis=0)
            slack=right-left;best=int(np.argmax(slack));score=float(slack[best])
            if closest is None or score>closest['phase_slack']:closest=dict(removed=vs[drop] if drop>=0 else None,added=int(candidates[best]),phase_slack=score,gaps=len(lo))
            cand=candidates[slack>=-1e-10]
        if len(cand):
            g=exact_gaps(vv,su,r)
            for v in cand:
                feasible+=1
                phase=exact_phase(g,int(v),r)
                if phase is None:continue
                vnew=vv+[int(v)];snew=su+[phase]
                ok,ivs,_=check_cover_exact(vnew,snew,r)
                if ok:
                    m=math.ceil(1/r)-2
                    results.append(dict(n=n,disproves_up_to=m,v=vnew,s_num=[z.numerator for z in snew],s_den=[z.denominator for z in snew],delta_num=r.numerator,delta_den=r.denominator,speed_family='phase-arc-one-replacement',max_v=max(vnew),num_intervals=len(ivs),removed=vs[drop] if drop>=0 else None,added=int(v)))
    return dict(n=n,seed_family=label,tested_speed_phase_families=tested,approx_feasible=feasible,closest=closest,certificates=results)
if __name__=='__main__':
    tasks=[]
    for n in range(43,95):
        tasks.append((n,'structure_same_n',structure[n]))
        if n>43: tasks.append((n,'structure_prev_n',structure[n-1]))
    for n in range(43,48):
        tasks.append((n,'polished_same_n',polish[n]))
    for n in [43,44,45,46,60,80,94]:
        cc=[x for x in smooth if x['n']==n]
        if cc:tasks.append((n,'best_smooth_same_n',min(cc,key=lambda c:F(c['delta_num'],c['delta_den']))))
    for n in [43,44]:
        cc=[x for x in smooth if x['n']==n-1]
        if cc:tasks.append((n,'best_smooth_prev_n',min(cc,key=lambda c:F(c['delta_num'],c['delta_den']))))
    with ProcessPoolExecutor(max_workers=3) as p:
        fs={p.submit(job,t):t[:2] for t in tasks}
        for f in as_completed(fs):
            try:
                x=f.result(); print(x['n'],x['seed_family'],x['tested_speed_phase_families'],len(x['certificates']),x['closest'],flush=True)
                with open(root/'run2/replace_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e:print('ERROR',fs[f],repr(e),flush=True)
