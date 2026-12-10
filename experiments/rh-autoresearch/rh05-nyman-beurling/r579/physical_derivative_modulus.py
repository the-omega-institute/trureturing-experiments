"""Complete Green derivative modulus: exact algebra and directed controls.

The original all-point physical realization is an inherited written premise.
These checks neither prove that premise nor acquire the original root center.
"""
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import sys

import sympy as S
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(value, name):
    assert value, name
    COUNTS[name] += 1


def aa(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def symbolic():
    y, t, a, b, s = S.symbols('y t alpha beta s', positive=True)
    L = (y+a)*(y+b)
    j = (3*y+2*s-t)/(t+s)**4
    W = 2*L*j
    Wy = 2*S.diff(L,y)*j+6*L/(t+s)**4
    Wyy = 4*j+12*S.diff(L,y)/(t+s)**4
    ck(S.factor(S.diff(W,y)-Wy)==0, 'exact_parameter_kernel_derivative')
    ck(S.factor(S.diff(Wy,y)-Wyy)==0, 'exact_second_parameter_derivative')
    ck(S.factor(Wy.subs(t,y)-(4*S.diff(L,y)/(y+s)**3+6*L/(y+s)**4))==0,
       'exact_lower_boundary_derivative')
    # All infinity-tail masses; upper kernels contain the ENTIRE improper tail.
    Jprimitive = -(y+s)/(t+s)**3+1/(2*(t+s)**2)
    ck(S.factor(S.diff(Jprimitive,t)-j)==0, 'full_signed_kernel_primitive')
    ck(S.limit(Jprimitive,t,S.oo)==0, 'full_signed_tail_endpoint_zero')
    ck(S.factor(-Jprimitive.subs(t,y)-1/(2*(y+s)**2))==0,
       'full_signed_kernel_integral')
    major = ((t+s)+3*(y+s))/(t+s)**4
    majorprimitive = -1/(2*(t+s)**2)-(y+s)/(t+s)**3
    ck(S.factor(S.diff(majorprimitive,t)-major)==0, 'absolute_tail_majorant_primitive')
    ck(S.limit(majorprimitive,t,S.oo)==0, 'absolute_tail_endpoint_zero')
    ck(S.factor(-majorprimitive.subs(t,y)-3/(2*(y+s)**2))==0,
       'complete_absolute_tail_mass')
    ck(S.factor(S.diff(-1/(3*(t+s)**3),t)-(t+s)**-4)==0,
       'complete_reciprocal_fourth_tail')
    # Constant source checks all boundary signs: integral W =1, hence O'=0.
    shift_int = (1/(y+b)-1/(y+a))/(a-b)
    mass = L*shift_int
    ck(S.factor(mass-1)==0, 'constant_source_complete_mass')
    diag = 4*L*(1/(y+b)**2-1/(y+a)**2)/(2*(a-b))
    ck(S.factor(diag-2*(1/(y+a)+1/(y+b)))==0, 'exact_diagonal_source_sign')
    ell = 1/(y+a)+1/(y+b)
    ck(S.factor(S.diff(-2*ell,y)-2*((y+a)**-2+(y+b)**-2))==0,
       'moving_diagonal_coefficient_derivative')
    Vconstant = 2*ell
    ck(S.factor(-2*ell+Vconstant)==0, 'constant_source_derivative_cancellation')
    # Smooth part contains the full L2 series, represented here by arbitrary R.
    Y, B, c = S.symbols('Y B c', positive=True)
    z = c/(y+a)
    R = S.Function('R')
    corr = (y+b)*R(z)/B
    u = S.symbols('u')
    Rp = S.Subs(S.Derivative(R(u),u),u,z)
    Rpp = S.Subs(S.Derivative(R(u),u,2),u,z)
    expect = (2*(b-a)*z*Rp+(y+b)*z*z*Rpp)/(B*(y+a)**2)
    ck(S.simplify(S.diff(corr,y,2).doit()-expect.doit())==0,
       'full_smooth_composition_second_derivative')
    E0=L*S.log((y+b)/Y)
    ck(S.factor(S.diff(E0,y,2)-(2*S.log((y+b)/Y)+3+(a-b)/(y+b)))==0,
       'exact_logarithmic_smooth_second_derivative')
    z0 = S.symbols('z0')
    g = (1+S.sqrt(1-z0))**-2
    ss = S.sqrt(1-z0)
    gp = 1/(ss*(1+ss)**3)
    gpp = 1/(2*ss**3*(1+ss)**3)+3/(2*ss**2*(1+ss)**4)
    ck(S.simplify(S.diff(g,z0)-gp)==0, 'square_root_term_first_derivative')
    ck(S.simplify(S.diff(gp,z0)-gpp)==0, 'square_root_term_second_derivative')


def universal_budgets():
    k=Q(1001,1000)
    M=Q(7,25)
    ck(M*(6+16*k+6*k*k)<8, 'complete_tail_derivative_constant_eight')
    ck(4*M+8<10, 'moving_source_total_constant_ten')
    ck(Q(6,63)+Q(10,63**2)<1, 'physical_modulus_simplification')
    ck(Q(4,63)<1, 'depth_free_logarithmic_coefficient')
    ck(5-Q(4,63)>0,'physical_modulus_increases_on_half_interval')
    # Global smooth bound uses actual tiny z, not the loose derivative domain.
    alpha,beta=Q(1,1000),Q(2,2001)
    ymin=Q(63)
    zmax=Q(1,2001*(1000*ymin+1))
    ck(0<zmax<Q(1,2), 'actual_full_series_parameter_domain')
    # Full series L2<=1,L2'<=4,L2''<=16 on [0,1/2].
    ck(1+4+2*2==9 and 2*4+16+2*10==44, 'full_smooth_R_derivative_budgets')
    corr=(2*(alpha-beta)*zmax*9 + (1+alpha/ymin)*ymin*zmax*zmax*44)/(1000*ymin*ymin)
    ck(Q(4,64)+3+(alpha-beta)/ymin+corr<4,
       'full_smooth_second_derivative_below_four')
    peak=(Q(550)+521*16*Q(7,10))/2**16
    ck(peak<Q(99,1000), 'joint_prefix_physical_oscillation_threshold')
    beta_floor=1-Q(99,1000)-2*M/Q(2**32)-Q(3,2*2**16)
    ck(beta_floor>Q(9,10), 'original_pair_gap_exponent_nine_tenths')
    # Derivatives proving the monotonic envelopes on t<=1/2.
    ck(550+521*Q(1,2)-521>0, 'joint_envelope_increases_on_half_interval')
    ck(aa(2)/arb(1).exp()<1, 'denominator_logarithm_absorption')
    return {'omega_at_two_power_minus_16_upper':str(peak),
            'beta_lower_bound':str(beta_floor),
            'smooth_second_derivative_upper':str(Q(4,64)+3+(alpha-beta)/ymin+corr)}


def directed_controls():
    rows=[]
    b,d=Q(1000),Q(2001)
    alpha,beta=1/b,2/d
    for Yq in (Q(64),Q(65),Q(1000),Q(10**40)):
        for shift in (Q(-1),Q(-1,3),Q(0),Q(1,3),Q(1)):
            yq=Yq+shift
            y,U,A,Y=aa(yq),aa(yq+beta),aa(yq+alpha),aa(Yq)
            z=aa(Q(1,d*(b*yq+1)))
            ck(abs((U/Y).log())<2/Y,'complete_height_logarithm_control')
            # Direct differentiation of the full analytic L2, including n>=3.
            # At tiny z avoid cancellation with exact coefficient/tail bounds.
            f0=f1=f2=arb(0)
            terms=24
            for n in range(terms):
                f0+=z**n/(n+2)
                if n>=1: f1+=n*z**(n-1)/(n+2)
                if n>=2: f2+=n*(n-1)*z**(n-2)/(n+2)
            # All omitted terms are bounded before any derivative test.
            L2=f0+arb(0,(z**terms/(1-z)).upper())
            L2p=f1+arb(0,(terms*z**(terms-1)/(1-z)**2).upper())
            L2pp=f2+arb(0,(terms**2*z**(terms-2)/(1-z)**3).upper())
            ck(abs(L2)<1 and abs(L2p)<4 and abs(L2pp)<16,'entire_L2_derivative_enclosures')
            root=(1-z).sqrt()
            gp=1/(root*(1+root)**3)
            gpp=1/(2*root**3*(1+root)**3)+3/(2*root**2*(1+root)**4)
            ck(0<gp<2 and 0<gpp<10,'complete_square_root_derivative_budgets')
            for T in (aa(Q(1,100)),aa(Q(1)),aa(Q(199,100))):
                D=T*(aa(b/d)).sqrt()
                Rp=L2+(z-aa(b/d))*L2p-D*gp
                Rpp=2*L2p+(z-aa(b/d))*L2pp-D*gpp
                exact=2*(U/Y).log()+3+aa(alpha-beta)/U
                exact+=(2*aa(beta-alpha)*z*Rp+U*z*z*Rpp)/(aa(b)*A*A)
                ck(abs(Rp)<9 and abs(Rpp)<44,'full_R_derivative_controls')
                ck(abs(exact)<4,'full_Ksm_curvature_controls')
                if len(rows)<3: rows.append({'Y':str(Yq),'shift':str(shift),'T':str(T),'Ksm_second':str(exact)})
    for q in (1,2,3,7,64,1000,10**10,10**100):
        qq=arb(q)
        ck(2*qq.log()/qq<1,'same_denominator_logarithm_normalization')
        for m in (1,2,4,16,32,100,1000):
            t=arb(2)**-m
            h=t/qq**2
            physical=qq*h*(5+aa(Q(4,63))*(1/h).log())
            normalized=t*(5+aa(Q(4,63))*(1+(1/t).log()))
            ck(physical<normalized,'actual_physical_scale_normalization')
            total=normalized+t*(544+520*(1/t).log())
            envelope=t*(550+521*(1/t).log())
            ck(total<envelope,'joint_finite_prefix_bound')
            if m>=16:
                ck(envelope<aa(Q(99,1000)),'small_stage_oscillation_bound')
    # Independent original input remains unchanged; no candidate root fitted.
    inp=ROOT/'r519/input.json'
    ck(hashlib.sha256(inp.read_bytes()).hexdigest()==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_original_physical_input')
    return rows


def main():
    symbolic()
    budget=universal_budgets()
    rows=directed_controls()
    result={'scope':'written conditional theorem with supporting symbolic/directed checks',
        'input_source_sha256':hashlib.sha256((ROOT/'r519/input.json').read_bytes()).hexdigest(),
        'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'counts':dict(COUNTS),'total_assertions':sum(COUNTS.values()),
        'budget':budget,'smooth_fixtures':rows,
        'physical_modulus':'h*(5+4/(Y-1)*log(1/h)), 0<h<=1/2, original complete K=F+Phi',
        'same_center_consequence':'if d0>=0 and both original same-side roots then t-s<st*exp(-9/(10*s)), t<=2^-16',
        'unresolved':['original all-point source/Green realization is uncompiled','responsible original center and d0 sign are not acquired','no original-root exclusion'],
        'lean_verified':False,'new_verified_milestones':0}
    (HERE/'physical_derivative_modulus.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'assertions':result['total_assertions'],'counts':dict(COUNTS),'budget':budget}))


if __name__=='__main__': main()
