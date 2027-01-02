"""Exact small regression for the degree-five cyclic class check and separator signs."""
from itertools import product
from fractions import Fraction as F

def can(w):
    return min(w[i:]+w[:i] for i in range(len(w)))

cls={}
for w in map(''.join,product('XY',repeat=5)):
    cls.setdefault(w.count('X'),set()).add(can(w))
assert [len(cls[i]) for i in range(6)]==[1,1,2,2,1,1]
assert cls[3]=={can('XXXYY'),can('XXYXY')}
assert cls[2]=={can('YYYXX'),can('YYXYX')}
A=((1,0),(0,0)); B=((0,1),(1,0))
def mul(A,B): return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def tr(w):
    M=((1,0),(0,1))
    for x in w: M=mul(M,A if x=='X' else B)
    return F(M[0][0]+M[1][1],2)
assert tr('XXXYY')-tr('XXYXY')==F(1,2)
for r in range(1,101):
    d=r+1
    a=lambda t:F(t*t-1,12)
    s=F(d*d-1,4)
    sixth=s*(3*s*s-3*s+1)/21
    c=(a(r)+a(d))/2
    eta=(a(d)-c)/(4*sixth)
    assert eta>0 and c>a(r) and c-a(d)+eta*2*sixth<0
print("PASS 32 degree-five words, six bidegrees, 100 exact rational spin separator target signs")
