"""Explore structural family variants around the n=63 discovery; exact phase-insertion/one-replacement."""
from replace_exact import *
from polish_mutation import exact_result
from slp_polish import slp_polish_worker
rules={
'A':([8,32,192],[([12,24,48,96],2,2),([16,64],0,-4),([3,9],1,0)]),
'B':([8,32,36,40,72,180,192,240],[([12,24,48,60,96,108,120],2,2),([16,64,80],0,-4),([216],0,-8),([3,9,27],1,1),([15,45,135],3,1)]),
'C':([4,16,20,36,40,64,72,240,384,432],[([12,24,48,96,192],2,2),([60,108,120,216],2,-2),([8,128],0,-4),([80,144],0,4),([32],0,-6),([3,45,81],1,-1),([5,9],1,1),([15,27],1,0)])}
def recipe(n,N,name,scale,rparam):
    R,P=rules[name];d={v:F(0) for v in range(2,2*N+1,2)};D=F(1,rparam)
    for v in R:d.pop(scale*v,None)
    for vs,a,h in P:
        for v in vs:
            v*=scale
            if v%2 and v>2*N:continue
            if (v%2==0 and v<=2*N) or v%2:
                d[v]=(F(a,4)+F(h,4)*D)%1
    return d
def gen_tasks():
    seen=set()
    for n in range(43,95):
        # A variants of discovery: vary base count and denominator; B/C at natural size.
        for N,name,scale in [(n,'A',1),(n-1,'A',1),(n+1,'A',1),(n,'B',1),(n,'C',1),(n,'A',3),(n,'B',3),(n,'C',3),(n,'A',5)]:
            for rparam in [n,n+1,n+2]:
                d=recipe(n,N,name,scale,rparam)
                if len(d) not in [n-1,n]:continue
                key=(n,tuple(sorted(d.items())))
                if key in seen:continue
                seen.add(key); yield n,f'{name}-N{N}-scale{scale}-den{rparam}',dict(n=len(d),v=list(d),s_num=[a.numerator for a in d.values()],s_den=[a.denominator for a in d.values()])
def main():
    tasks=list(gen_tasks());print('variants',len(tasks),flush=True)
    with ProcessPoolExecutor(max_workers=4) as p:
        fs={p.submit(job,t):t[:2] for t in tasks}
        for f in as_completed(fs):
            try:
                x=f.result()
                if x['certificates']:print('STRICT',x['n'],x['seed_family'],len(x['certificates']),flush=True)
                with open(root/'run2/extend_results.jsonl','a') as o:o.write(json.dumps(x)+'\n')
            except Exception as e: print('ERROR',fs[f],repr(e),flush=True)
    print('done',flush=True)
if __name__=='__main__': main()
