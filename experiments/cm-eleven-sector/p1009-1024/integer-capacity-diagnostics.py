"""Exact integer-capacity boundary diagnostics for the fixed Schur supplier.

This is a scientific finite check of the algebraic gate, not a kernel proof,
external-command test, or independent replay of the complete matrices.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,math
B=Path(__file__).parent

def least_root(b,h,p):
    assert min(b,h)>=0 and p>0
    k=0
    while 2*k*k<h or (2*k*k-h)**2<2*b*p*p:
        k+=1
    return k

cases=equalities=negative_sign_rejections=0
for p in range(1,8):
 for h in range(0,19):
  for b in range(0,24):
   k=least_root(b,h,p)
   for raw in [F(j,3) for j in range(0,40)]:
    K=-((-raw.numerator)//raw.denominator)-1
    d=2*K*K-h
    capacity=(d*d)//(2*p*p) if K>=0 and d>=0 else None
    weak=K>=0 and d>=0 and b<=capacity
    assert weak==(F(k)<raw)
    if K>=0 and d<0 and d*d>=2*b*p*p:
     negative_sign_rejections+=1
     assert not weak
    if K>=0 and d>=0 and d*d==2*b*p*p:
     equalities+=1
     assert weak and k<raw
    cases+=1
assert equalities and negative_sign_rejections
# Weak equality with strictly positive least root: B0=2, H=0, P=1, raw=2.
assert least_root(2,0,1)==1
assert (2*1*1)**2==2*2 and F(1)<F(2)
report=dict(status='pass',diagnostic_cases=cases,weak_equality_cases=equalities,
 sign_guard_rejections=negative_sign_rejections,exact_capacity_formula='floor((2*K^2-H)^2/(2*P^2)) with K>=0 and 2*K^2-H>=0',
 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),Lean_verified=False)
(B/'integer-capacity-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
