from fractions import Fraction as F
a0,a1=F(1697711529294,10**12),F(1697711529312,10**12)
b0,b1=F(1779922463929,10**12),F(1779922463947,10**12)
assert 7*b1/8 < 31*a0/28 and 32*a1 < 31*b0
s,m=1,0
counts=[1]
for _ in range(2):
    s,m=55*s+48*m,8*s+7*m
    counts.append(s+m)
assert counts==[1,63,3905]
assert [4096-64*counts[1],64*counts[1]-counts[2],counts[2]]==[64,127,3905]
