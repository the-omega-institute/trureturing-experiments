"""Independent rational checks of the analytic certificate's fixed constants.
No native invocation, numerical matrix read or Lean/kernel verification.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json
B=Path(__file__).parent
checks=0
def check(value):
 global checks
 assert value
 checks+=1
# Compare coefficient identities, not a sampled real inequality.
# On its stated interval each factored surplus is nonnegative.
a=[F(0),F(8,5),-F(96,25)]
b=[-F(15,16),F(7,2),-F(3)]
c=[-F(2091,1225),F(4876,1225),-F(2784,1225)]
check(a==[F(0),F(8,25)*5,-F(8,25)*12])
check(b==[-3*F(5,12)*F(3,4),3*(F(5,12)+F(3,4)),-F(3)])
check(c==[-4*F(3,4)*697/F(1225),4*(697+696*F(3,4))/1225,-F(4*696,1225)])
check(sum(c)==F(1,1225))
check(F(99,70)**2-2==F(1,4900))
n,E,D=5632,4096,2**20
alpha=(F(1)+(n-1)*F(99,70))/E
check(alpha==F(99*n-29,70*E)==F(557539,286720))
check(44*322*(F(200,2**25)+F(2,D))==F(58443,524288))
check(F(2057305236341,409600000000)-F(1435648021,344064000)==F(7312209438161,8601600000000)>F(17,20))
# Native maxq guard implies the larger chord numerator bound before arithmetic.
check(F(99*6*512*11,512**2*11)<2)
report=dict(status='pass',assertions=checks,scope='exact coefficient identities, Hermitian debit, whole-row error and unchanged crossing target',source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'r241-review-algebra.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
