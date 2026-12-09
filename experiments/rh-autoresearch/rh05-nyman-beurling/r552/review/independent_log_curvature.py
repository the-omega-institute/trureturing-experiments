"""Stable curvature enclosure for the original three-height logarithmic block.

No producer imports. The universal divided-difference proof is mathematical;
finite checks support algebra and the directed original-fixture enclosure.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
ctx.prec=512
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
checks=Counter()
def ck(ok,label):
 assert ok,label;checks[label]+=1
def B(z):
 z=F(z);return arb(z.numerator)/z.denominator

def curvature_enclosure(y1,y2):
 v0=F(1000,2001);v1,v2=[(1000*y+1)/(2001*y+2) for y in [y1,y2]]
 x0,x1,x2=[B(v).sqrt() for v in [v0,v1,v2]]
 b1,b2=2001*y1+2,2001*y2+2
 Theta=2*x2*x2*B(b2/b1)/(2001*(x2+x0)*(x1+x2)*(1-x0*x1))
 scale=Theta*(1-x0*x1)*(1-x0*x2)*(1-x1*x2)/(4*x0*x1*x2)
 t=x0.log().union(x1.log()).union(x2.log())
 curv=2*(t-t.cosh()*t.sinh())/(t.sinh()**3)
 ck(curv<0,'strictly_negative_curvature')
 return -curv*scale/2,scale,Theta,[x0,x1,x2]

# Exact-rational algebra control, with all x_i rational and ordered.
for n in range(1,8):
 x0=F(n,10)
 for j in range(1,6):
  x2=x0+(1-x0)*F(j,8)
  for k in range(1,6):
   x1=x2+(1-x2)*F(k,8)
   c=lambda x:(x+1/x)/2
   s,u=c(x0)-c(x1),c(x0)-c(x2)
   r=u/s;A=F(7,3)
   Theta=A*(1/x2-r/x1-(1-r)/x0)
   ck(A*u*(s-u)==Theta*(1-x0*x1)*(1-x0*x2)*(1-x1*x2)/(4*x0*x1*x2),'exact_positive_scale_identity')
   ck(c(x2)==r*c(x1)+(1-r)*c(x0),'exact_c_coordinate_affine_weight')
# Mean-value curvature enclosure checked on finite original-chart controls.
for a in range(1,8):
 for b in range(1,8):
  y1,y2=F(a,3),F(a,3)+F(b,11)
  box,scale,theta,x=curvature_enclosure(y1,y2);x0,x1,x2=x
  c=lambda x:(x+1/x)/2;f=lambda x:(1/x-x)*x.log()
  s,u=c(x0)-c(x1),c(x0)-c(x2);r=u/s
  K=2*(B((1000*y2+1)*(2001*y2+2))**3).sqrt();A=K/B(y2-y1)
  direct=A*(f(x2)-r*f(x1)-(1-r)*f(x0))
  ck(box.overlaps(direct),'finite_divided_difference_enclosure_control')
  ck((scale-A*u*(s-u)).contains(0),'finite_stable_scale_control')
src=ROOT/'r541/signed_secondary_cusp.json';d=json.loads(src.read_text());P,Q=int(d['physical_cusp_numerator']),int(d['physical_cusp_denominator'])
y1,y2=F(P,Q)+F(4,Q*Q),F(P,Q)+F(6,Q*Q)
box,scale,theta,x=curvature_enclosure(y1,y2)
ck(box>0,'positive_original_log_block')
ck(box.rad()<arb('1e-150'),'small_original_log_block_radius')
out={'kind':'independent directed curvature enclosure; no Lean or physical endpoint certificate',
 'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'precision_bits':ctx.prec,
 'D_log_curvature_enclosure':box.str(90),'internal_arithmetic_radius':box.rad().str(30),
 'positive_scale_A_u_s_minus_u':scale.str(90),'stable_Theta':theta.str(70),
 'curvature_formula':'F(C)=-2*t*sinh(t), C=cosh(t), t<0; F_second=2*(t-cosh(t)*sinh(t))/sinh(t)^3',
 'exact_scale_formula':'A*u*(s-u)=Theta*(1-x0*x1)*(1-x0*x2)*(1-x1*x2)/(4*x0*x1*x2)',
 'assertions':dict(checks),'total_assertions':sum(checks.values()),'producer_source_read':False,'producer_result_read':False}
(HERE/'independent_log_curvature.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
