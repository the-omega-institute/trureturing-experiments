"""Independent finite support for the complete fifth two-root return.

Python >=3.12, python-flint and SymPy are required.  Run from any cwd.
These checks do not verify infinite source realization, root existence,
the conditional analytic premises, or Lean/kernel acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNTS = Counter()


def ck(test, name):
    assert test, name
    COUNTS[name] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads((ROOT / path).read_text())


def ab(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def st(x):
    return x.str(125, more=True)


def symbolic_checks():
    R, H = s.symbols('R H', positive=True)
    V = 1 + 1/R
    W = 1 + 1/V
    v = 2 + 1/W
    d = 1 + H*v
    t = v/d
    A4 = (2+5*H)*R + (1+3*H)
    coeffs = s.symbols('P p0 gA gB gC gD I1 I2 A1 A2 B1 B2 C1 C2 D1 D2 pR')
    P,p0,gA,gB,gC,gD,I1,I2,J1,J2,B1,B2,C1,C2,D1,D2,pR = coeffs
    phiV = p0+gD+pR/R**3-6*D2+2*D1/R
    phiW = p0+gC+phiV/V**3-6*C2+2*C1/V
    phiv = p0+gB+phiW/W**3-6*B2+2*B1/W
    source = p0+gA+phiv/v**3-6*J2+2*J1/v
    Z = P-t**3*source+6*I2-2*t*I1
    K4 = (A4**3*P-(5*R+3)**3*(p0+gA)
          -(2*R+1)**3*(p0+gB)-(R+1)**3*(p0+gC)-R**3*(p0+gD)
          +6*A4**3*I2-2*(5*R+3)*A4**2*I1
          +6*(5*R+3)**3*J2-2*(2*R+1)*(5*R+3)**2*J1
          +6*(2*R+1)**3*B2-2*(R+1)*(2*R+1)**2*B1
          +6*(R+1)**3*C2-2*R*(R+1)**2*C1
          +6*R**3*D2-2*R**2*D1)
    delta = A4**3*Z-K4+pR
    for var in coeffs:
        ck(s.cancel(s.diff(delta,var)) == 0, 'independent_complete_raw_identity_coefficients')
    for var in (I1,I2,J1,J2,B1,B2,C1,C2,D1,D2):
        ck(s.diff(K4,var) != 0, 'all_ten_integrals_retained')
    for var in (gA,gB,gC,gD):
        ck(s.diff(K4,var) != 0, 'all_four_reciprocity_offsets_retained')
    ck(s.cancel(R*V*W*d-A4) == 0, 'complete_positive_multiplier')
    ck(s.cancel(t-(5*R+3)/A4) == 0, 'same_original_t_chart')
    w = v/(5*v-1)  # beta=7+1/v, so use exact inverse below.
    beta = 7+1/v
    w = beta/(5*beta-1)
    ck(s.cancel(w-(37*R+22)/(180*R+107)) == 0, 'full_native_R_chart')
    K, G, T1, T2 = [s.Function(n) for n in ('K3','g','T1','T2')]
    F = R**3*(K(V)-p0-G(1/R))+6*R**3*T2(1/R)-2*R**2*T1(1/R)
    deriv = s.diff(F,R)
    kp,gp,pv = s.symbols('kp gp pv')
    rules = {}
    for sub in deriv.atoms(s.Subs):
        rules[sub] = {K:kp,G:gp,T1:pv/R,T2:pv/R**2}[sub.expr.expr.func]
    target = (3*R**2*K(V)-R*kp-3*R**2*(p0+G(1/R))+R*gp
              +18*R**2*T2(1/R)-4*R*T1(1/R)-4*pv/R)
    ck(s.cancel(deriv.xreplace(rules)-target) == 0, 'derivative_has_no_Phi_derivative')
    ck(s.cancel(R*((1+3*H)*V+(1+2*H))-A4) == 0, 'negative_actual_variable_supplier')
    l,u = s.symbols('l u', positive=True)
    A3 = lambda z:(1+3*H)*z+(1+2*H)
    factor = u*(l+1)*(3*u+2)/(l*(u+1)*(3*l+2))
    pair = (u-1)*A3(l)/((l-1)*A3(u))
    ck(s.factor(factor-1) == (u-l)*(3*l*u+3*l+3*u+2)/(l*(u+1)*(3*l+2)), 'geometric_factor_positive_identity')
    ck(s.cancel(pair-1-(u-l)*(2+5*H)/((l-1)*A3(u))) == 0, 'paired_coefficient_positive_identity')
    eps=s.symbols('e0:5')
    c=s.symbols('c0:4')
    composed=sum((-1)**i*s.prod(c[:i])*(eps[i]+c[i]*eps[i+1]) for i in range(4))
    ck(s.expand(composed-eps[0]+s.prod(c)*eps[4]) == 0, 'four_stage_intermediate_errors_cancel')
    qret,rret,zret,p,a,b,AA,MM,E0,Gx,Gy,Gz,Gt = s.symbols('qret rret zret p a b AA MM E0 Gx Gy Gz Gt')
    S3first=rret*(qret*((p*b/a**2)*AA+p*Gx-Gy)+Gz)
    minusS4first=zret*(S3first-Gt)
    minusS4common=zret*(rret*(qret*(p*(-MM/a**2+Gx-E0)-Gy)+Gz)-Gt)
    ck(s.cancel(minusS4first.subs(AA,(-MM-a**2*E0)/b)-minusS4common) == 0,
       'both_original_root_equations_preserve_same_M')
    ck(s.diff(minusS4first,AA) == zret*rret*qret*p*b/a**2,
       'complete_coupled_lambda_coefficient')
    ck(s.diff(minusS4common,MM) == -zret*rret*qret*p/a**2,
       'complete_coupled_same_M_coefficient')
    S3,S4,GG,cc = s.symbols('S3 S4 GG cc')
    ck(s.expand((S3-GG+cc*S4).subs(S3,GG-cc*S4)) == 0,
       'new_reciprocity_negative_secant_sign')
    # Centered Volterra remainder secant independently checked on polynomial tests.
    for j in range(1,10):
        left,right = s.Rational(j,30),s.Rational(j+1,25)
        for degree in range(10):
            g=lambda z:z**degree
            J1=lambda z:z**(degree+2)/(degree+2)
            J2=lambda z:z**(degree+3)/(degree+3)
            rem=lambda z:z**3*g(z)-6*J2(z)+2*z*J1(z)
            E=(left**2+left*right+right**2)*g(right)+2*J1(left)+(-6*(J2(right)-J2(left))+2*right*(J1(right)-J1(left)))/(right-left)
            ck(s.cancel((rem(right)-rem(left))/(right-left)-left**3*(g(right)-g(left))/(right-left)-E) == 0, 'complete_centered_secant_polynomial_controls')


def main():
    symbolic_checks()
    ctx.prec = 6000
    files = ['r519/input.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r636/refined_source.json','r636/fixed_parent_level.json']
    inp,sm,phy,native,src,band = [read(p) for p in files]
    fixed = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    ck(sha(ROOT/files[0]) == fixed == src['input_sha256'], 'unchanged_original_input')
    ck(sha(ROOT/files[-2]) == band['source_sha256'] == '121a0cee4e687133179f0f6e45fabf02edd571b83d0b786745359a7c0e1b3542', 'same_complete_r636_source')
    ck(len(src['error_components']) == 15, 'all_fifteen_source_allowances')
    for val in src['error_components'].values():
        ck(arb(val)>0, 'each_source_allowance_positive')
    ck((src['K_bits'],src['B_bits'],src['left'],src['right'],src['h'],src['strip_half_width']) == (480,496,29845,588,'1/90','3*pi/8'), 'same_complete_source_parameters')
    ck(sm['smooth_floor_places'] == 4037, 'same_original_smooth_floor')
    center = native['centers'][-1]
    q,q0 = int(center['q']),int(center['qprev'])
    U0 = int(Q(*map(int,center['r']))*q)
    U1 = (U0*q0+1)//q
    B=5*q+q0
    D7=34*q+7*q0
    H=Q(D7,B)
    P3,D3=107*U0+22*U1,107*q+22*q0
    P2,D2=73*U0+15*U1,73*q+15*q0
    P4,D4=P3+P2,D3+D2
    ck(U1*q-U0*q0 == 1 and H == 7-Q(q,B), 'same_unimodular_physical_phase')
    ck(P4*D3-P3*D4 == -1, 'actual_R_chart_negative_orientation')
    L,U=Q('1.47906421196744'),Q('1.47999350242598')
    ck(ab(L)<arb(band['V_strip'][0]) and arb(band['V_strip'][1])<ab(U), 'complete_r636_outward_band')
    RL,RU=1/(U-1),1/(L-1)
    ck(2<RL<RU<3, 'single_actual_R_integer_cell')
    A3=lambda z:(1+3*H)*z+(1+2*H)
    A4=lambda z:(2+5*H)*z+(1+3*H)
    Astar=A3(U)/(U-1)
    ck(Astar == A4(RL), 'sharp_joint_coefficient_endpoint')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    C=arb.pi()**2/48
    cc=1-(2*arb.pi()).log()+arb.const_euler()
    lam0=arb(B)*(Y-2-arb(B).log())
    delta=5*arb(B)/Y
    debit=9+3*8192+63+9+1+Q(1,3)+Q(2,3)
    ck(debit == 24659 and debit < 32768, 'full_K4_derivative_budget')
    ck(ab(Astar)*lam0>32768 and ab(A3(L))*lam0>8192, 'actual_K3_increasing_K4_decreasing')
    gprime=lambda r:r.log()+1-cc-r
    ck(gprime(ab(L-1))>0 and gprime(ab(U-1))<1, 'new_gsec_strictly_between_zero_and_one')
    ck(8*C*ab(U-1)**2 < 1, 'new_full_centered_remainder_below_one')
    Wlo,Whi=1+1/U,1+1/L
    vlo,vhi=2+1/Whi,2+1/Wlo
    pmax=vhi**2/vlo
    qmax=(vhi-2)/(vlo-2)**2
    rmax=(Whi-1)/(Wlo-1)**2
    zmax=(U-1)/(L-1)**2
    finite=zmax*(rmax*(2*qmax*(pmax+1)+1)+2)
    tmax=vhi/(1+H*vhi)
    tail=1/(2*arb(B)**2*ab(Astar)**2)
    lower=ab(Astar)*(lam0-delta-8*C*ab(tmax)**2)-ab(finite)-1-tail
    derivative_lower=ab(Astar)*lam0-32769-tail
    ck(32768-ab(Astar)*(delta+8*C*ab(tmax)**2)-ab(finite)>0,
       'coupled_bound_stronger_than_supplier_only_after_shared_leading_cancellation')
    for i in range(1,19):
        for j in range(i+1,21):
            l=L+(U-L)*Q(i,22)
            u=L+(U-L)*Q(j,22)
            Wl,Wu=1+1/u,1+1/l
            vl,vu=2+1/Wu,2+1/Wl
            a,b=vl/(1+H*vl),vu/(1+H*vu)
            x,z=1/vu,1/vl
            r,ss=vl-2,vu-2
            jj,kk=Wl-1,Wu-1
            aa,bb=l-1,u-1
            pp=z/x**2
            qret=ss/r**2
            rret=kk/jj**2
            zret=bb/aa**2
            f3=rret*qret*pp*b/a**2
            f4=zret*f3
            ratio=(bb/aa)*A3(l)/A3(u)*(u*(l+1)*(3*u+2)/(l*(u+1)*(3*l+2)))**3
            ck(f4/(A3(l)/(l-1)) == ratio and ratio>1, 'sharp_fifth_lambda_factorization')
            ck(f4>A3(l)/(l-1)>Astar, 'joint_coefficient_sharp_lower_bound')
            Rm,Rp=1/bb,1/aa
            physical=lambda R:Q(P4*R+P3,D4*R+D3)
            yy,zz=physical(Rp),physical(Rm)
            gap=zz-yy
            ck(gap>0 and B*B*gap == b-a, 'same_two_original_points_and_gap')
            ck(Rp-Rm == gap*(D4*Rm+D3)*(D4*Rp+D3), 'negative_orientation_full_physical_denominators')
            ck(Rp-Rm == (b-a)/(a*b*x*z*r*ss*jj*kk*aa*bb), 'all_four_reciprocal_gap_factors')
            for R in (Rm,Rp):
                w=(37*R+22)/(180*R+107)
                ck(physical(R) == (U0+U1*w)/(q+q0*w), 'literal_native_chart')
            N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1, 'literal_original_N_not_residual_cutoff')
            e0=a*b/(4*B*B*N*gap)
            e1=x*z*e0
            e2=r*ss*e1
            e3=jj*kk*e2
            e4=aa*bb*e3
            coeff=(x*x/z)*(r*r/ss)*(jj*jj/kk)*(aa*aa/bb)
            ck(e4 == 1/(4*N*(Rp-Rm)), 'exact_final_tail_same_N')
            ck(e4<=1/(2*B*B*Astar**2), 'full_denominator_tail_bound')
            ck(e0+coeff*e4 == e0*(1+x**3*r**3*jj**3*aa**3), 'correlated_tail_after_intermediate_cancellation')
    prior=None
    for n in (10,100,1000,10000):
        l,u=U-(U-L)/n,U-(U-L)/(n+1)
        f3=(u*(l+1)*(3*u+2)/(l*(u+1)*(3*l+2)))**3*A3(l)**2/A3(u)
        err=(u-1)/(l-1)**2*f3-Astar
        ck(err>0 and (prior is None or err<prior), 'distinct_diagonal_sharp_infimum_sequence')
        prior=err
    chosen=None
    for den in range(1,200):
        num=RL.numerator*den//RL.denominator+1
        if Q(num,den)<RU:
            chosen=Q(num,den)
            break
    ck(chosen == Q(48,23), 'least_denominator_new_interior_parent')
    ctx.prec=60000
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    m,n=chosen.numerator,chosen.denominator
    pp,DD=m*P4+n*P3,m*D4+n*D3
    inv=23*D4+11*D3
    parent=Q(pp,DD)
    wn=(37*chosen+22)/(180*chosen+107)
    ck(wn == Q(2282,11101) and DD == 11101*q+2282*q0, 'actual_parent_full_physical_coordinates')
    ck(pp*inv%DD == 1 and inv == 5317*q+1093*q0, 'actual_negative_orientation_parent_inverse')
    for R in (RL,RU):
        eps=R-chosen
        xx=Q(P4*R+P3,D4*R+D3)
        scaled=DD*DD*(xx-parent)
        ck(scaled == -n*n*eps/(1+Q(n*D4,DD)*eps), 'next_parent_negative_physical_distance')
        ck(Q(inv,DD)+1/scaled == Q(11,23)-1/(529*eps), 'next_parent_exact_reciprocal_phase')
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    disp=ab(parent-yc)
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(v).upper() for v in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    transport=abs(disp)*(arb(31)/2-abs(disp).log())
    level=smooth-source+Y*disp+arb(0,green)+arb(0,transport.upper())
    ck(-1<arb(sm['original_window_coordinate'])+Y*disp<1, 'same_T0_parent_original_window')
    ck(level.contains(0), 'new_parent_same_T0_level_not_separated')
    out={'scope':'independently derived conditional ten-integral return, finite support only',
         'program_sha256':sha(Path(__file__)), 'supplier_sha256':{p:sha(ROOT/p) for p in files},
         'safe_V_band':[str(L),str(U)], 'new_R_band':[st(ab(RL)),st(ab(RU))],
         'sharp_joint_lambda_coefficient':st(ab(Astar)), 'finite_joint_debit':st(ab(finite)),
         'derivative_error_budget':str(debit), 'derivative_error_bound':32768,
         'necessary_gap_log_lower':st(lower.lower()), 'supplier_only_gap_log_lower':st(derivative_lower.lower()),
         'gain_over_r635':st(lower/arb('8.23970691203605e4088')),
         'same_N_final_tail_upper':st(tail.upper()),
         'next_parent_R':str(chosen),'next_parent_native_w':str(wn),
         'next_parent_physical_denominator_digits':len(str(DD)),
         'next_parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
         'same_T0_next_parent_level_bounds':[st(level.lower()),st(level.upper())],
         'literal_N_changed':False, 'all_fifteen_allowances_retained':True,
         'original_pair_excluded':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'independent_fifth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__ == '__main__':
    main()
