from fractions import Fraction as Q

t = Q(81,100)
d = Q(19,81)
q = Q(50,81)
P = 8*q**3+4*q**2-4*q-1
assert P == -Q(33641,531441) and P < 0
# Rational comparisons for the four H-corner types.
assert Q(1,2*(1+t)) > Q(21,40)**2
assert Q(1,2*(3*t-1)) > Q(59,100)**2
lower = Q(57,362)
panels = [3*(Q(100,181)-Q(1,2)),
          Q(50,81)-Q(1,2)+2*(Q(21,40)-Q(1,2)),
          2*(Q(59,100)-Q(1,2)),
          3*(Q(81,143)-Q(1,2))]
assert panels[0] == lower and all(x > lower for x in panels[1:])
x = d*d/2
assert x/(1-x) == Q(361,12761) < Q(1,32)
gain = Q(57,724)-Q(22,7)*(Q(1,896)+Q(5,224))
assert gain == Q(411,81088) > Q(1,200)
# exact incidence of angular formula: six slot cos^2 for all 16 labels, at eight
# exact t values; reference formulas independent of direct G^{-1} expression.
from itertools import product, combinations
count = 0
for tt in [Q(81,100),Q(5,6),Q(6,7),Q(7,8),Q(8,9),Q(9,10),Q(99,100),Q(1)]:
  for labels in product([0,1],repeat=4):
    ss = [tt if k else Q(1) for k in labels]
    T = sum(ss)-1
    m = sum(labels)
    for i,j in combinations(range(4),2):
      k,l = [r for r in range(4) if r not in (i,j)]
      z = ss[k]*ss[l]/((T-ss[k])*(T-ss[l]))
      u = labels[i]+labels[j]
      if u==0:
        expected=ss[k]*ss[l]/((1+ss[k])*(1+ss[l]))
        assert z<=Q(1,4)
      elif u==1:
        expected={1:1/(1+tt)**2,2:1/(2*(1+tt)),3:Q(1,4)}[m]
        assert Q(1,4)<=z<=1/(4*tt**2)
      else:
        expected={2:1/(4*tt**2),3:1/(2*(3*tt-1)),4:tt**2/(3*tt-1)**2}[m]
        assert Q(1,4)<=z<=1/(4*tt**2)
      assert z==expected
      count+=1
print("PASS exact", count, "angle panels; P", P, "deficit panels",panels,"remainder",x/(1-x),"gain",gain)
