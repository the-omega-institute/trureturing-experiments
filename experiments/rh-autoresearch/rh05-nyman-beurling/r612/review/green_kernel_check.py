"""Independent exact finite controls for the complete BBLS physical Green kernel.

The paper functional equation, convergence, and infinite-dimensional identities
are not certified by these algebra checks. This is not Lean evidence.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json
import sympy as s
from flint import arb,ctx
HERE=Path(__file__).resolve().parent
COUNT=Counter()
def ck(v,key):
    assert v,key
    COUNT[key]+=1

def main():
    z,U,h=s.symbols('z U h',positive=True);V=U+h
    i1=-1/(z+h)+h/(2*(z+h)**2)+1/V-h/(2*V**2)
    i0=-1/(2*(z+h)**2)+1/(2*V**2)
    raw=6*U**3/z**4-2*U**2/z**3-2*h*V**2*U*(1/(z**2*(z+h)**3)-6*i1/z**4+2*i0/z**3)
    K=2*U*V/h*(U/z**3-V/(z+h)**3)
    ck(s.factor(raw-K)==0,'full_Fubini_kernel')
    ck(s.factor(s.diff(i1,z)-z/(z+h)**3)==0,'inner_weighted_integral')
    ck(s.factor(s.diff(i0,z)-1/(z+h)**3)==0,'inner_unweighted_integral')
    ck(s.factor(K.subs(z,U)-2*(1/U+1/V))==0,'correct_moving_coefficient')
    primitive=U*V/h*(-U/z**2+V/(z+h)**2)
    ck(s.factor(s.diff(primitive,z)-K)==0,'unit_mass_antiderivative')
    ck(s.factor(primitive.subs(z,U)+1)==0,'unit_mass_lower_boundary')
    S=U**2+U*V+V**2
    ck(s.factor(s.diff(K,z).subs(z,U)+6*S/(U**2*V**2))==0,'first_derivative_boundary')
    T=s.symbols('T',nonnegative=True)
    averaged=-s.diff((U+T)/(z+T)**3,T)
    ck(s.factor(s.diff(averaged,z,2)-12*(5*(U+T)-(z+T))/(z+T)**6)==0,'second_derivative_averaged_kernel')
    a=U+T;w=z+T
    base=6*a**3/w**4-2*a**2/w**3
    ck(s.factor(base/a**2-2*averaged)==0,'positive_mixture_of_base_Green_kernels')
    ck(s.factor(s.diff(base,z).subs(z,U)+18/a**2)==0,'base_boundary_norm')
    ck(s.factor(s.diff(base,z,2)-24*a**2*(5*a-w)/w**6)==0,'base_second_derivative_norm')
    q=s.symbols('q',nonnegative=True)
    B4=q**4-2*q**3+q**2-s.Rational(1,30)
    ck(s.factor(s.diff(B4,q)-4*(q**3-s.Rational(3,2)*q**2+q/2))==0,'B4_primitive')
    ck(B4.subs(q,0)==-s.Rational(1,30) and B4.subs(q,1)==-s.Rational(1,30),'B4_endpoints')
    ck(B4.subs(q,s.Rational(1,2))==s.Rational(7,240),'B4_interior_extremum')
    ck((-Q(1,30)/12+Q(7,240)/12)/2==-Q(1,5760),'Q_range_midpoint_per_zeta4')
    ck((Q(7,240)/12+Q(1,30)/12)/2==Q(1,384),'Q_centered_norm_per_zeta4')
    for b in list(range(1,17))+[1000]:
        d=2*b+1;hh=Q(1,b*d)
        for x in [Q(1,17),Q(1,2),Q(1),Q(19,3),Q(10**30)]:
            uu=x+Q(2,d);vv=x+Q(1,b)
            ck(vv==uu+hh,'literal_shift_difference')
            ck(2*(1/uu+1/vv)==-(-2*(1/(x+Q(1,b))+1/(x+Q(2,d)))),'literal_moving_coefficient')
            ck(Q(6)*(uu*uu+uu*vv+vv*vv)/(uu*uu*vv*vv)<=18/(uu*uu),'first_boundary_budget')
            ck(16*(uu*uu+uu*vv+vv*vv)/(uu*uu*vv*vv)<=48/(uu*uu),'full_second_primitive_budget')
            for ratio in [Q(1),Q(2),Q(5),Q(13,2),Q(101)]:
                zz=uu*ratio
                ii1=-1/(zz+hh)+hh/(2*(zz+hh)**2)+1/vv-hh/(2*vv**2)
                ii0=-1/(2*(zz+hh)**2)+1/(2*vv**2)
                rawq=6*uu**3/zz**4-2*uu**2/zz**3-2*hh*vv**2*uu*(1/(zz**2*(zz+hh)**3)-6*ii1/zz**4+2*ii0/zz**3)
                kk=2*uu*vv/hh*(uu/zz**3-vv/(zz+hh)**3)
                ck(rawq==kk,'exact_sample_complete_kernel')
    ctx.prec=512
    ck(arb.pi()**4/675<arb(1)/6,'simple_error_constant')
    absolute_model=Q(3,4)+Q(1,6250)
    ck(absolute_model==Q(9377,12500),'absolute_averaged_kernel_integral')
    ck(3*(6+8*absolute_model)==Q(112512,3125),'sharper_uniform_constant')
    ck((18+24*absolute_model)/384==Q(293,3125),'inherited_CI_constant_exact')
    mixture_primitive=-U*V/(3*h*z**3)
    ck(s.factor(s.diff(mixture_primitive,z)-U*V/(h*z**4))==0,'mixture_error_weight_primitive')
    ck(s.factor((mixture_primitive.subs(z,V)-mixture_primitive.subs(z,U))-S/(3*U**2*V**2))==0,'complete_shifted_CI_bound')
    rr,tt,cc=s.symbols('r t c',positive=True);ww=rr+tt
    JE=(tt**2/(2*rr*ww**2)*(s.log(tt)+cc)-(s.log(ww/rr)+rr/ww-1)/(2*rr))/s.Symbol('d',positive=True)-s.Rational(1,2)*(s.log(ww/rr)+2*rr/ww-rr**2/(2*ww**2)-s.Rational(3,2))
    expected=(tt/s.Symbol('d',positive=True)*(s.log(tt)+cc)-tt**2/2)/ww**3
    ck(s.factor(s.diff(JE,tt)-expected)==0,'literal_cusp_integral_primitive')
    bb,zz,AA,LL,LU,LR,kk,ell,qq=s.symbols('b z A L lu lr k ell qq',positive=True)
    dd=2*bb+1;rr=bb/dd;uu=(1-zz)/(bb*dd*zz);vv=1/(bb*dd*zz)
    BB=bb*vv;DD=dd*uu;tt=rr*zz/(1-zz);ww=rr/(1-zz)
    logt_plus_c=LL-LU-dd*AA+dd*(LR+kk)
    cusp=tt/dd*logt_plus_c-tt*tt/2
    integral=(tt*tt/(2*rr*ww*ww)*logt_plus_c-(ell+rr/ww-1)/(2*rr))/dd-s.Rational(1,2)*(ell+2*rr/ww-rr*rr/(2*ww*ww)-s.Rational(3,2))
    J0=(LR+1+kk)/(2*rr)-AA/rr
    direct=2*bb*dd**2*uu*vv**2*qq*AA-2*BB*DD**2*(AA+ell/2-tt*J0+cusp/(2*ww)+ww*integral)
    gx=(ell-zz)/zz**2
    target=uu*vv*(LU-LL)+uu/bb*(1+(zz-rr)*gx-AA/(1+qq)**2)
    numerator=s.fraction(s.factor(direct-target))[0]
    ck(s.factor(s.rem(numerator,qq**2-(1-zz),qq))==0,'complete_smooth_reconstruction_d_equals_2b_plus_1')
    for bb in list(range(1,17))+[1000]:
        dd=2*bb+1;rho=Q(1,4*bb*(2*bb-1))
        for xx in [Q(4),Q(7),Q(13,3),Q(10**30)]:
            iv=1/xx;zz=iv/(dd*(bb+iv));uu=xx+Q(2,dd)
            ck(0<zz< Q(bb,dd) and zz<=rho,'actual_truncation_domain')
            direct_tail=uu/bb*(Q(bb,dd)-zz)*zz**3/(5*(1-zz))
            Bscaled=Q(bb*dd)/((bb+iv)*(dd+2*iv))
            EA=iv**4/(5*bb**4*dd**3*(1-rho))
            ck(direct_tail<=EA/(Bscaled*iv**2),'existing_smooth_tail_allowance_suffices')
    ck(Q(112512,3125)<37,'sharper_rounding')
    ck(37*arb.pi()**4/32400<arb(1)/8,'sharper_error_constant')
    out={'scope':'independent symbolic and exact finite controls, no compiled infinite proof','program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'kernel':'K(v)=2UV/h*(U/v^3-V/(v+h)^3), U=x+2/d,V=x+1/b,h=1/(bd)','decomposition':'F=C-Phi(x)-2*(1/U+1/V)*P(x)+e','error_identity':'e=Kprime(U)*Q(x)+int_U^infty Ksecond(v)*Q(v-2/d)dv','primitive':'Q=(1/12)*sum B4(fract(nx))/n^4, |Q+zeta4/5760|<=zeta4/384','error_bound':'|e|<=CI*(U^2+UV+V^2)/(3U^2V^2)<=CI/U^2<CI/x^2, CI=293*zeta4/3125','smooth_identity':'C=UV(log U-lambda)+U/b*(1+(z-b/d)*g(z)-A(b/d)/(1+sqrt(1-z))^2),d=2b+1,z=h/V','smooth_tail':'for x>=4,b>=1 replacing g by 1/2+z/3+z^2/4 costs <= retained EA/(Bscaled*v^2)','assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'Lean_verification_claimed':False,'original_pair_exclusion_claimed':False}
    (HERE/'green_kernel_check.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
