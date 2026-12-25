"""Exact integer interval cover at the closed target, then open target.
Return a rational midpoint of positive gap if closed cover fails, rather than just a boundary.
"""
from fractions import Fraction as F
from math import lcm,ceil,floor
def screen(c):
 n=c['n'];v=c['v'];s=[F(a,b)%1 for a,b in zip(c['s_num'],c['s_den'])];r=F(1,n+1)
 assert n==len(v)==len(s)==len(set(v)) and min(v)>0
 D=lcm(r.denominator,*(q.denominator for q in s));V=lcm(*v);L=D*V;R=int(r*D)
 iv=[]
 for w,a in zip(v,s):
  p=int(a*D);f=V//w
  for k in range(ceil(a-r),floor(a+w+r)+1):
   x=(k*D-p-R)*f;y=(k*D-p+R)*f
   if x<=L and y>=0:iv.append((x,y))
 iv.sort();end=0;gap=None
 for x,y in iv:
  if y<end:continue
  if x>end:gap=(end,min(x,L));break
  end=max(end,y)
  if end>=L:break
 if gap is None and end<L:gap=(end,L)
 def at(t):return min(min(z,1-z) for z in [(a+w*t)%1 for w,a in zip(v,s)])
 if gap is not None:
  a,b=gap;assert a<b
  t=F(a+b,2*L);d=at(t);assert d>r
  return dict(open_target_cover=False,closed_target_cover=False,intervals=len(iv),falsification_time=str(t),distance_at_time=str(d),threshold=str(r),positive_gap_width=str(F(b-a,L)))
 end=0
 for x,y in iv:
  if y<=end:continue
  if x>=end:break
  end=y
  if end>L:return dict(open_target_cover=True,closed_target_cover=True,intervals=len(iv),threshold=str(r))
 t=F(end,L);d=at(t);assert d==r
 return dict(open_target_cover=False,closed_target_cover=True,intervals=len(iv),threshold=str(r),falsification_time=str(t),distance_at_time=str(d),exact_equality=True)
