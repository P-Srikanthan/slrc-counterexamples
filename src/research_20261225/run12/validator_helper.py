from fractions import Fraction as F
import math
def gap_contacts(v,s,r):
 iv=[]
 for i,(w,z) in enumerate(zip(v,s)):
  for k in range(math.ceil(z-r),math.floor(z+w+r)+1):
   a=max(F(0),(k-z-r)/w);b=min(F(1),(k-z+r)/w);iv.append((a,b,w,i,k))
 iv.sort(key=lambda x:(x[0],-x[1]));end=F(0);left=None;g=[]
 for a,b,w,i,k in iv:
  if a>end:g.append((end,a,left,(w,i,k)))
  if b>end:end=b;left=(w,i,k)
 if end<1:g.append((end,F(1),left,None))
 return g
