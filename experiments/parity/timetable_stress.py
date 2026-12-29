"""Builds and verifies every admissible explicit timetable in a range of m, and prints bounds up to m = 2^30."""
from timetable import *
from fractions import Fraction as Q
import math
ok=lem=rej=0
for m in list(range(20,97))+[111,128,150,173,200]:
  for K in range(1,m//6+1):
    for a in range(2,m//(2*K)+1):
      if not params(m,K,a): continue
      s=(m-1)//K; suff=Q(m-s-1,a)+5<=s-1
      g=build(m,K,a)
      if g is None: assert not suff,(m,K,a); rej+=1; continue
      check(m,g); assert len(g)<=bound(m,K,a); ok+=1; lem+=suff
print("built+verified",ok,"covered by sufficient condition",lem,"rejected",rej)
for e in range(10,31,4):
  m=2**e; r=math.isqrt(2*m); best=None
  for s in range(r, 2*r+200, max(1,r//400)):
    K=(m-1)//s
    s0=(m-1)//K; sm=s0+((m-1)%K>0); lam=max(2,lg(sm-1)); a=(s0-2*lam-1)//2
    if a<2 or Q(m-s0-1,a)+5>s0-1: continue
    b=bound(m,K,a)
    if b and (best is None or b<best[0]): best=(b,K,a)
  print(m,best,(best[0]-m)/m**.5)
