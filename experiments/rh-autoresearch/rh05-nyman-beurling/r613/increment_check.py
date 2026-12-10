"""Exact kernel identities and directed physical-window increment controls.

Python >=3.12, SymPy and python-flint. Finite checks support the written
infinite-source argument; they are not Lean or kernel acceptance.
"""
from collections import Counter
from fractions import Fraction as Rat
from pathlib import Path
import hashlib
import importlib.util
import json
import sys

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNT = Counter()


def ck(value, label):
    assert value, label
    COUNT[label] += 1


def eq(left, right, label):
    ck(sp.cancel(left-right) == 0, label)


def ab(value):
    value = Rat(value)
    return arb(value.numerator)/value.denominator


def symbolic():
    u, h, v, t, a, s = sp.symbols('u h v t a s', positive=True)
    V = u+h
    K = 2*u*V/h*(u/v**3-V/(v+h)**3)
    Kv = sp.diff(K, v)
    Dkv = sp.diff(Kv, u)
    Ap, Bp = u*(u+2*V), V*(2*u+V)
    eq(Dkv, -6/h*(Ap/v**4-Bp/(v+h)**4), 'fixed_coordinate_kernel_derivative')
    eq(Kv.subs(v,u), -6*(1/u**2+1/(u*V)+1/V**2), 'endpoint_P_coefficient')
    eq(Dkv.subs(v,u), -6*(2/u**3+3/(u*u*V)+3/(u*V*V)+2/V**3),
       'partial_derivative_endpoint_not_total_derivative')
    c = u*V/(u+V)
    primitive = 6*(u+V)/h*(u+t+c)/(v+t)**4
    integrand = 6*(u+V)/h*((v+t)-4*(u+t+c))/(v+t)**5
    eq(sp.diff(primitive,t), integrand, 'root_free_maximum_mixture')
    eq(primitive.subs(t,h)-primitive.subs(t,0), Dkv, 'derivative_mixture_endpoints')
    profile = (s-4*a)/s**5
    eq(sp.diff(profile,s), 4*(5*a-s)/s**6, 'profile_increase_then_decrease')
    eq(profile.subs(s,5*a), 1/(3125*a**4), 'profile_global_maximum')
    scale = (s+1)**5*(s**4+6*s**3+13*s**2+6*s+1)/(s**3*(s+2)**3*(2*s+1)**3)
    bound = 2*(u+V)/(3125*h)*((u+c)**-3-(V+c)**-3)
    eq(bound.subs(h,u*(s-1)), 2*scale/(3125*u**3), 'dimensionless_root_free_bound')
    derivative = -(s+1)**4*(7*s**6+62*s**5+181*s**4+260*s**3+163*s**2+50*s+6)/(s**4*(s+2)**4*(2*s+1)**4)
    eq(sp.diff(scale,s), derivative, 'positive_polynomial_proves_monotonicity')
    eq(scale.subs(s,1), sp.Rational(32,27), 'maximum_at_degenerate_scale')
    eq((60+sp.Rational(64,84375))/192,
       sp.Rational(5,16)+sp.Rational(1,253125), 'centered_Q_derivative_constant')
    # Direct exact turning point: k=(B'/A')^(1/5)>1, v*=h/(k-1).
    k = sp.symbols('k', positive=True)
    abstract = -6*Ap/h*(1/v**4-k**5/(v+h)**4)
    eq(abstract.subs(v,h/(k-1)),6*Ap*(k-1)**5/h**5,
       'exact_turning_point_height')
    z, r, G, Gp, b = sp.symbols('z r G Gp b', positive=True)
    delta_prime = (z-r)*G-z*(1-z)*(G+(z-r)*Gp)
    eq(delta_prime,(z*z-r)*G+z*(1-z)*(r-z)*Gp,'smooth_tail_exact_derivative')
    Dt = z*z*(1-z)*(r-z)/(1-t*z)
    ft = (1-z)*(1-z/r)/(1-t*z)
    eq(Dt,r*z*z*ft,'smooth_integral_positive_factorization')
    eq(sp.diff(ft,z),-(1-z/r)/(1-t*z)-(1-z)*(1-r*t)/(r*(1-t*z)**2),
       'smooth_integral_decreasing_factor')
    # Every rational sample remains in the full physical domain.
    for bi in [1,2,3,7,1000]:
        di=2*bi+1
        for xi in [Rat(4),Rat(41,10),Rat(100),Rat(10)**80]:
            ui=xi+Rat(2,di);vi=xi+Rat(1,bi);hi=Rat(1,bi*di)
            zi=hi/vi;ri=Rat(bi,di)
            ck(vi-ui==hi,'literal_denominator_difference')
            ck(0<zi<=Rat(1,15) and zi/ri<=Rat(1,5),'smooth_sign_domain')
            # This lower bound proves the logarithmic derivative is positive.
            ck(2/zi-1/(1-zi)-1/(ri-zi)>0,'smooth_tail_positive_derivative')
            for ti in [Rat(0),Rat(1,7),Rat(1,2),Rat(1)]:
                ff=(1-zi)*(1-zi/ri)/(1-ti*zi)
                dd=sp.diff(Dt,z).subs({z:sp.Rational(zi.numerator,zi.denominator),
                    r:sp.Rational(ri.numerator,ri.denominator),t:sp.Rational(ti.numerator,ti.denominator)})
                ck(0<ff<=1 and 0<dd<=2*ri*zi,'signed_smooth_integrand_bound')
    x = sp.symbols('x',positive=True)
    U=x+u;W=U+h
    Xi=4*(-1/U)+4*(-1/W)+6/h*sp.log(U/W)
    eq(sp.diff(Xi,x),4/U**2+6/(U*W)+4/W**2,'P_coefficient_exact_integral')
    eq(2*(U**-2+W**-2)-6*(U**-2+(U*W)**-1+W**-2),
       -4/U**2-6/(U*W)-4/W**2,'moving_P_endpoint_cancellation')
    ck(3+Rat(4,33)+Rat(4,11*10**6)+Rat(3,10**15)<Rat(25,8),
       'analytic_smooth_centered_budget')
    ck(4*Rat(11,40)*Rat(12,11)+14*Rat(1,50)*Rat(12,11)**2/4
       +Rat(17,50)*Rat(12,11)**3/16+Rat(1,10**6)<Rat(3,2),
       'analytic_complete_tail_centered_budget')
    ck(Rat(25,8)+Rat(3,2)<5,'analytic_original_pair_secant_budget')
    # Literal pair-dependent ceiling, including equality and wrap endpoints.
    def bernoulli2(q):
        q=q-(q.numerator//q.denominator)
        return q*q-q+Rat(1,6)
    for y in [Rat(0),Rat(1,7),Rat(1,2),Rat(99,100)]:
        for gap in [Rat(1,3),Rat(1,4),Rat(2,7),Rat(1,23),Rat(2,37),Rat(1,100)]:
            inv=1/(2*gap);N=-(-inv.numerator//inv.denominator)
            ck(Rat(1,2)<=N*gap<1,'literal_ceiling_gap_relation')
            ck(1/(4*N*gap)<=Rat(1,2),'complete_infinite_tail_integral_majorant')
            for n in range(1,N+1):
                a=n*y-(n*y).numerator//(n*y).denominator
                right=n*(y+gap)
                crossing=right.numerator//right.denominator-(n*y).numerator//(n*y).denominator
                ck(crossing in (0,1),'at_most_one_actual_source_crossing')
                value=(bernoulli2(n*(y+gap))-bernoulli2(n*y))/(n*n*gap)
                formula=(2*a-1)/n+gap-2*crossing*(a+n*gap-1)/(n*n*gap)
                ck(value==formula,'exact_same_pair_finite_secant')
                ck(abs(value)<=Rat(1,n),'finite_source_lipschitz_bound')


def physical():
    ctx.prec=60000
    spec=importlib.util.spec_from_file_location('retained_parent',ROOT/'r612/green_bridge.py')
    prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
    inpfile=ROOT/'r519/input.json'
    inp=json.loads(inpfile.read_text())
    sha=hashlib.sha256(inpfile.read_bytes()).hexdigest()
    ck(sha=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_literal_input')
    b=1000;d,r,Ar,T,cp,J0,lam=prior.parent(b)
    Y=lam.exp();alpha=arb(1)/b+arb(3)/(2*d)-Ar/(4*b)
    ck(0<Ar<2 and Y>4,'actual_parent_in_analytic_strip_domain')
    ck(arb.pi()**2/36<ab(Rat(11,40)) and
       arb(3).zeta()/(36*arb(3).sqrt())<ab(Rat(1,50)) and
       arb(4).zeta()*(arb(5)/16+arb(1)/253125)<ab(Rat(17,50)),
       'directed_universal_primitive_constants')
    center=Y-alpha
    Wphys=center+arb(0,(1/Y).upper())
    ck(Wphys>4,'whole_original_physical_window')
    xc=ab(Rat(int(inp['y_num']),int(inp['y_den'])))
    ck(abs(Y*(xc-center))<1,'unchanged_anchor_in_Wphys')
    # One interval covers the complete original window, not only the anchor.
    def values(x):
        U=x+arb(2)/d;V=x+arb(1)/b;h=arb(1)/(b*d);z=h/V
        ss=(1-z).sqrt();g2=arb(1)/2+z/3+z*z/4
        R=1+(z-r)*g2-Ar/(1+ss)**2
        Rprime=g2+(z-r)*(arb(1)/3+z/2)-Ar/(ss*(1+ss)**3)
        Cprime=(U+V)*(U.log()-lam)+V+R/b-U*z*Rprime/(b*V)
        M=arb.pi()**2/36;J=arb(3).zeta()/(36*arb(3).sqrt())
        D=arb(4).zeta()*(arb(5)/16+arb(1)/253125)
        e_residual=D/U**3
        e_lipschitz=6*(U*U+U*V+V*V)/(U*U*V*V)*J+e_residual
        delta_lipschitz=2*h**3/(5*d*V**3)
        lower=-2*(1/U+1/V)*M-(4/U**2+6/(U*V)+4/V**2)*J-e_residual
        upper=(1/U+1/V)*M+(4/U**2+6/(U*V)+4/V**2)*J+e_residual+delta_lipschitz
        s0=(Ar/2-1)/b-arb(1)/d
        return {'smooth_slope_minus_Y':Cprime-Y,
                'exact_constant_s0':s0,
                'centered_scaled_smooth_slope':Y*(Cprime-Y-s0),
                'centered_scaled_Phi_secant_lower':Y*(Cprime-Y-s0+lower),
                'centered_scaled_Phi_secant_upper':Y*(Cprime-Y-s0+upper),
                'Green_derivative_residual_bound':e_residual,
                'Green_full_derivative_bound':e_lipschitz,'signed_smooth_tail_derivative_upper':delta_lipschitz,
                'complete_tail_derivative_lower':lower,'complete_tail_derivative_upper':upper,
                'original_root_Phi_secant_minus_Y_lower':Cprime-Y+lower,
                'original_root_Phi_secant_minus_Y_upper':Cprime-Y+upper}
    result=values(Wphys)
    for key in ['Green_derivative_residual_bound','Green_full_derivative_bound',
                'signed_smooth_tail_derivative_upper','complete_tail_derivative_upper']:
        ck(result[key]>0,'directed_positive_bound')
    ck(result['original_root_Phi_secant_minus_Y_lower']>arb('-0.002') and
       result['original_root_Phi_secant_minus_Y_upper']<arb('-0.001'),
       'uniform_original_pair_secant_strip')
    ck(result['centered_scaled_Phi_secant_lower']> -5 and
       result['centered_scaled_Phi_secant_upper']< 5,
       'full_window_inverse_Y_centered_secant_strip')
    M=arb.pi()**2/36
    ck(result['complete_tail_derivative_upper']<3*M/Wphys,
       'complete_tail_uniform_O_inverse_x')
    return {'input_sha256':sha,'bits':ctx.prec,'log10_Y':(Y.log()/arb(10).log()).str(65),
            'whole_Wphys':{k:v.str(80,more=True) for k,v in result.items()},
            'anchor':{k:v.str(80,more=True) for k,v in values(xc).items()}}


def main():
    symbolic()
    data=physical()
    out={'scope':'exact algebra and directed controls for written full-source joint increments; not Lean',
         'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         **data,'counts':dict(COUNT),'total_assertions':sum(COUNT.values()),
         'new_source_nodes':0,'all_existing_allowances_retained':True,
         'original_pair_exclusion_claimed':False,'Lean_acceptance_claimed':False}
    (HERE/'increment_check.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
