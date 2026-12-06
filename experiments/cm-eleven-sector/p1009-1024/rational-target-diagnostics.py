"""Exact diagnostics for the unrounded rational quartic supplier.

Finite rational isolation checks are not a proof or a complete matrix replay.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import hashlib,json
B=Path(__file__).parent

def interval_sqrt(x,den):
    assert x>=0
    k=isqrt(x.numerator*den*den//x.denominator)
    lo=F(k,den)
    return lo,lo if lo*lo==x else F(k+1,den)

def supplier_interval(b,h,p):
    lo,hi=interval_sqrt(F(2*b*p*p),2**40)
    low,_=interval_sqrt((h+lo)/2,2**40)
    _,high=interval_sqrt((h+hi)/2,2**40)
    return low,high

def direct_gate(b,h,p,x):
    a,c=x.numerator,x.denominator
    z=2*a*a-h*c*c
    return a>0 and z>0 and z*z>2*b*p*p*c**4

def weak_gate(b,h,p,x):
    a,c=x.numerator,x.denominator
    z=2*a*a-h*c*c
    return a>=0 and z>=0 and z*z>=2*b*p*p*c**4

def integer_gate(b,h,p,x):
    k=-((-x.numerator)//x.denominator)-1
    d=2*k*k-h
    return k>=0 and d>=0 and d*d>=2*b*p*p

cases=eq=quantization=signreject=0
for p in range(1,8):
 for h in range(16):
  for b in range(20):
   lo,hi=supplier_interval(b,h,p)
   for c in [1,2,3,5,8,13]:
    for a in range(-2,61):
     x=F(a,c);d=2*x*x-h
     exact_equal=x>=0 and d>=0 and d*d==2*b*p*p
     # Independent nested radical isolation decides strict comparison.
     if exact_equal:
      expected=False;eq+=1
     elif hi<x:expected=True
     elif lo>x:expected=False
     else:raise AssertionError(('isolation insufficient',b,h,p,x,lo,hi))
     gate=direct_gate(b,h,p,x)
     assert gate==expected,(b,h,p,x)
     assert weak_gate(b,h,p,x)==(expected or exact_equal),(b,h,p,x)
     old=integer_gate(b,h,p,x)
     assert not old or gate
     quantization+=gate and not old
     signreject+=x>0 and d<0 and d*d>2*b*p*p
     cases+=1
# Native-compatible integer Hermitian witness: Q=[[1,1],[1,-1]], R=2I.
Q=[[1,1],[1,-1]]
def mul(a,b):return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
R=mul(Q,Q);assert R==[[2,0],[0,2]]
R2=mul(R,R);bound=max(2*sum(abs(x) for x in row) for row in R2)
assert bound==8 and direct_gate(8,0,1,F(3,2)) and not integer_gate(8,0,1,F(3,2))
# The real threshold is sqrt(2); squares compare it to 3/2 exactly.
assert F(2)<F(3,2)**2
assert weak_gate(2,0,1,F(1)) and not direct_gate(2,0,1,F(1))
assert weak_gate(0,0,1,F(0)) and not direct_gate(0,0,1,F(0))
assert eq and quantization and signreject
out=dict(status='pass',cases=cases,equality_rejections=eq,strict_improvements=quantization,
 negative_sign_rejections=signreject,weak_comparison_cases=cases,witness=dict(Q=Q,R=R,B=8,H=0,P=1,D=1,rational_threshold='3/2',integer_K=1),
 Lean_verified=False,independent_full_matrix_replay=False,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'rational-target-diagnostics.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
