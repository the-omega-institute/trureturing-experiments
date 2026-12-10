"""Directed supporting checks for one-cusp secants and finite-subtraction obstruction.

The actual physical cusp expansion is an analytic hypothesis, not verified by
these finite checks and not claimed as Lean/kernel evidence.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
ctx.prec=2304
HERE=Path(__file__).resolve().parent;COUNT=Counter()
def ck(v,k):assert v,k;COUNT[k]+=1
def a(q):q=Q(q);return arb(q.numerator)/q.denominator
def st(v):return v.str(150,more=True)
def g(d):return a(d)*(1/a(d)).log()
def deriv(d,b):return ((1/a(d)).log()-1)/b
def cusp(x,r):
 d=abs(x-r)
 return arb(0) if d==0 else g(d)/r.denominator

def main():
 samples=[]
 for i in range(5,13):
  for k in range(2,min(2**(i-2),32)+1):
   dy=Q(1,2**i);dz=k*dy
   ck(0<a(dy)<a(dz)<(-arb(1)).exp(),'right_side_increasing_cusp_domain')
   for b in range(1,10):
    sec=(g(dz)-g(dy))/a(dz-dy)/b;low=deriv(dz,b);up=deriv(dy,b)
    ck(0<low<sec<up,'strict_concave_cusp_secant_bounds')
    Ssec=-sec
    ck(-up<Ssec<-low,'forced_two_zero_smooth_secant_interval')
    # A quadratic S(d)=A*d+B*d^2 has S(0)=0 and F=C+S zero at dy,dz.
    B=(a(dz/dy)).log()/(b*a(dz-dy));A=-(1/a(dy)).log()/b-B*a(dy)
    Fy=g(dy)/b+A*a(dy)+B*a(dy)**2
    Fz=g(dz)/b+A*a(dz)+B*a(dz)**2
    ck(Fy.contains(0) and Fz.contains(0) and max(Fy.rad(),Fz.rad())<arb('1e-650'),'smooth_quadratic_actual_two_zero_control')
    actualS=A+B*a(dy+dz)
    ck(actualS.overlaps(Ssec),'direct_polynomial_secant_agrees')
    # At either weak exterior bound, Fsec has strict sign; equality suffices.
    ck(sec-low>0 and sec-up<0,'weak_exterior_sufficient_conditions')
    if (i,k,b)==(6,3,7):samples.append({'dy':str(dy),'dz':str(dz),'b':b,'Csec':st(sec),'Ssec':st(Ssec),'strict_lower_Ssec':st(-up),'strict_upper_Ssec':st(-low)})
 # One zero does not imply a zero secant, even with the correct cusp and smooth S.
 dy,dz,b=Q(1,16),Q(1,8),3
 A=-(1/a(dy)).log()/b
 Fy=g(dy)/b+A*a(dy);Fz=g(dz)/b+A*a(dz)
 ck(Fy.contains(0) and Fz<0,'one_zero_smooth_linear_remainder_control')
 Fsec=(Fz-Fy)/a(dz-dy)
 ck(Fsec<0 and (Fy*Fz).contains(0),'product_zero_does_not_supply_both_zeros')
 ck(Q(0)*Q(1)==0 and Q(1)-Q(0)!=0,'exact_product_counterexample')
 # A finite set of selected cusps is smooth at every unselected rational.
 selected=[Q(1,2),Q(2,3),Q(3,4),Q(4,5),Q(5,6),Q(7,8)]
 rational_samples=[]
 for u in [Q(8,9),Q(9,10),Q(10,11),Q(11,12),Q(12,13)]:
  ck(u not in selected,'unselected_rational_center')
  prev=None
  for m in (5,10,20,40,80,120):
   h=Q(1,10**m);ck(all(h<abs(u-r)/2 for r in selected),'no_selected_cusp_crossed')
   # Direct finite model F=sum(selected cusps)+C_u; subtract selected cusps.
   F=lambda x:sum((cusp(x,r) for r in selected+[u]),arb(0))
   R=lambda x:F(x)-sum((cusp(x,r) for r in selected),arb(0))
   right=(R(u+h)-R(u))/a(h);left=(R(u)-R(u-h))/a(h)
   exact=(1/a(h)).log()/u.denominator
   ck(right.overlaps(exact) and left.overlaps(-exact),'finite_subtraction_retains_both_unselected_cusp_slopes')
   ck(right>0 and left<0,'opposite_unbounded_slope_orientations')
   if prev is not None:ck(right>prev,'retained_cusp_slope_growth')
   prev=right
   smooth_delta=sum((cusp(u+h,r)-cusp(u,r) for r in selected),arb(0))/a(h)
   derivative_bound=arb(0)
   for r in selected:
    ds=[abs(u-h-r),abs(u+h-r)]
    derivative_bound+=max(abs(deriv(d,r.denominator)).upper() for d in ds)
   ck(abs(smooth_delta)<derivative_bound,'finite_selected_cusps_have_bounded_smooth_perturbation')
   if m==120:rational_samples.append({'u':str(u),'h':str(h),'right_residual_slope':st(right),'left_residual_slope':st(left),'finite_selected_derivative_bound':st(derivative_bound)})
 out={'scope':'independent analytic derivation plus directed finite supporting controls; actual infinite physical theorem uncompiled','program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'correct_physical_cusp':'C_r(x)=|x-r|*log(1/|x-r|)/b for reduced r=a/b','right_side_domain':'r<y<z<r+exp(-1), dy=y-r,dz=z-r','root_requirement':'F(y)=0 AND F(z)=0; product=0 is insufficient','forced_identity':'Ssec=-(dz*log(1/dz)-dy*log(1/dy))/(b*(dz-dy))','strict_forced_interval':'-(log(1/dy)-1)/b < Ssec < -(log(1/dz)-1)/b','sufficient_exclusions':['Ssec >= -(log(1/dz)-1)/b','Ssec <= -(log(1/dy)-1)/b'],'sharp_exact_exclusion':'Ssec != -Csec for an actual candidate pair; equality is necessary but root values are still required','calculus_basis':'g(d)=d*log(1/d), g_prime=log(1/d)-1, g_double_prime=-1/d<0; strict secant inequalities hold for all 0<dy<dz, with exp(-1) needed only for positivity','finite_subtraction_result':'For any finite rational cusp set and any unselected positive rational u/v, each selected cusp is differentiable at u/v. Subtracting their sum changes the physical expansion by O(|h|), leaving +(1/v)|h|log(1/|h|). Every nonempty positive open interval contains such an unselected rational; no finite two-sided Lipschitz bound or finite global signed secant bounds can hold there. Universal strictly positive or negative F secants also fail.','infinite_subtraction_boundary':'No conclusion about an infinite cusp subtraction without convergence and quantitative remainder control. A level-restricted or explicitly masked pair class remains a separate obligation.','secant_samples':samples,'product_zero_control':{'dy':str(dy),'dz':str(dz),'b':b,'F_y':st(Fy),'F_z':st(Fz),'Fsec':st(Fsec)},'finite_subtraction_controls':rational_samples,'actual_physical_cusp_expansion_assumed':True,'actual_infinite_analytic_theorem_verified':False,'Lean_verification_claimed':False,'root_existence_claimed':False,'original_pair_exclusion_claimed':False,'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
 (HERE/'cusp_secant.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps({k:out[k] for k in ('strict_forced_interval','sufficient_exclusions','total_assertions','assertions')},indent=2))
if __name__=='__main__':main()
