"""Builds every case (m = 12..128) that satisfies the capacity condition with constant 3 but not with 5."""
from timetable import *
from fractions import Fraction as Q
tot=ok=fail=0; bad=[]
for m in range(12,129):
  for K in range(1,m//4+1):
    for a in range(2,m//(2*K)+1):
      p=params(m,K,a)
      if not p: continue
      s=(m-1)//K
      c3=Q(m-s-1,a)+3<=s-1; c5=Q(m-s-1,a)+5<=s-1
      if not c3 or c5: continue
      tot+=1; g=build(m,K,a)
      if g is None: fail+=1; bad.append((m,K,a)); continue
      check(m,g); ok+=1
print("condition(3) true, condition(5) false:",tot,"built+verified",ok,"class assignment overflowed",fail, bad[:8])
