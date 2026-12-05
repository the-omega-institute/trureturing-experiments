"""Exact finite boundary checks; theorem proof remains written and uncompiled."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import hashlib,json,random
from importlib.util import spec_from_file_location,module_from_spec
B=Path(__file__).parent
spec=spec_from_file_location('quartic',B/'r249-quartic.py');q=module_from_spec(spec);spec.loader.exec_module(q)
def rootup(x):
 k=isqrt(x.numerator//x.denominator)
 return k+(k*k<x)
cases=[(b,h,w) for b in range(17) for h in range(17) for w in range(1,10)]
rng=random.Random(2492026)
cases += [(rng.randrange(1<<42),rng.randrange(1<<44),1<<28) for _ in range(2000)]
strict=0;maximum_gain=0
for b,h,w in cases:
 k=q.least_quartic(b,h,w);ind=q.independent_nested_integer(b,h,w);assert k==ind
 r=rootup(F(b,2));old=rootup(F(2*w*r+h,2));assert k<=old
 strict+=k<old;maximum_gain=max(maximum_gain,old-k)
 if b<17:
  assert [q.admits(j,b,h,w) for j in range(old+3)]==[j>=k for j in range(old+3)]
 # (2Wr)^2 >= 2BW^2 proves old root admission without estimating true square roots.
 d=2*old*old-h;assert d>=2*w*r>=0 and d*d>=2*b*w*w
assert q.least_quartic(0,0,1)==0
# Exact scalar truncation counterexample to omitting the nonnegative branch.
D,E,W,Q,R,U,H,b,k=2,1,4,F(1,2),0,1,2,0,0
d=2*k*k-H
assert W==D*D//E and Q*Q==F(R,E)+F(U,D*D) and abs(U)<=F(H,2)
assert abs(U)<W and R*R<=F(b,2) and d*d>=2*b*W*W
assert d<0 and Q>F(k,D) and not q.admits(k,b,H,W)
report=dict(status='pass',cases=len(cases),strict_improvements=strict,maximum_integer_gain=maximum_gain,sign_condition_counterexample=dict(D=D,E=E,W=W,Q=str(Q),R=R,U=U,H=H,B=b,k=k,d=d),zero_case_checked=True,independent_nested_integer_reconstruction=True,source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),B/'r249-quartic.py']},lean_verification=False)
(B/'r249-quartic-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
