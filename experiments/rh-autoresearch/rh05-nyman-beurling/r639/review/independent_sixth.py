"""Independent finite support for a complete sixth conditional return.

The infinite Bernoulli reconstruction, rational reciprocity, actual root
existence and Lean/kernel acceptance are not verified by this program.
Requires Python >=3.12, python-flint and SymPy; run from any cwd.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as sy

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


def read(name):
    return json.loads((ROOT / name).read_text())


def ab(value):
    value = Q(value)
    return arb(value.numerator) / value.denominator


def st(value):
    return value.str(130, more=True)


def symbolic():
    S, H = sy.symbols('S H', positive=True)
    R = 2 + 1/S
    V = 1 + 1/R
    W = 1 + 1/V
    v = 2 + 1/W
    d = 1 + H*v
    t = v/d
    A = (5+13*H)*S+(2+5*H)
    nn = [13*S+5, 5*S+2, 3*S+1, 2*S+1, S]
    ratios = [nn[i+1]/nn[i] for i in range(4)] + [1/S]
    P, p0, phi = sy.symbols('P p0 phi')
    gs = sy.symbols('g0:5')
    terms = sy.symbols('I1 I2 A1 A2 B1 B2 C1 C2 D1 D2 E1 E2')
    I1, I2 = terms[:2]
    # Independent back-substitution of all five raw reciprocity identities.
    ph = phi
    for n in range(4, -1, -1):
        z = ratios[n]
        j1, j2 = terms[2+2*n:4+2*n]
        ph = p0+gs[n]+z**3*ph-6*j2+2*z*j1
    Z = P-t**3*ph+6*I2-2*t*I1
    expanded = A**3*P+6*A**3*I2-2*nn[0]*A**2*I1
    for n in range(5):
        j1, j2 = terms[2+2*n:4+2*n]
        following = nn[n+1] if n<4 else 1
        expanded += -nn[n]**3*(p0+gs[n])+6*nn[n]**3*j2-2*following*nn[n]**2*j1
    delta = A**3*Z-expanded+phi
    for var in (P, p0, phi, *gs, *terms):
        ck(sy.cancel(sy.diff(delta, var)) == 0, 'all_raw_identity_coefficients')
    for var in terms:
        ck(sy.diff(expanded, var) != 0, 'twelve_integrals_retained')
    for var in gs:
        ck(sy.diff(expanded, var) != 0, 'five_raw_offsets_retained')
    ck(sy.cancel(t-nn[0]/A) == 0, 'same_physical_t_chart')
    ck(sy.cancel(S*R*V*W*d-A) == 0, 'complete_cubic_multiplier')
    beta = 7+1/v
    ck(sy.cancel(beta/(5*beta-1)-(96*S+37)/(467*S+180)) == 0,
       'full_native_positive_chart')
    K, G, T1, T2 = [sy.Function(n) for n in ('K4', 'g', 'T1', 'T2')]
    f = S**3*(K(R)-p0-G(1/S))+6*S**3*T2(1/S)-2*S**2*T1(1/S)
    deriv = sy.diff(f, S)
    kp, gp, pv = sy.symbols('kp gp pv')
    sub = {z: {K:kp, G:gp, T1:pv/S, T2:pv/S**2}[z.expr.expr.func]
           for z in deriv.atoms(sy.Subs)}
    target = (3*S**2*K(R)-S*kp-3*S**2*(p0+G(1/S))+S*gp
              +18*S**2*T2(1/S)-4*S*T1(1/S)-4*pv/S)
    ck(sy.cancel(deriv.xreplace(sub)-target) == 0, 'complete_derivative_no_Phi_derivative')
    ck(sy.cancel(S*((2+5*H)*R+(1+3*H))-A) == 0,
       'positive_actual_variable_lambda_coefficient')
    es = sy.symbols('eps0:6')
    cs = sy.symbols('c0:5')
    total = sum((-1)**i*sy.prod(cs[:i])*(es[i]+cs[i]*es[i+1]) for i in range(5))
    ck(sy.expand(total-es[0]-sy.prod(cs)*es[5]) == 0,
       'five_returns_cancel_four_intermediate_signed_errors')
    p,q2,q3,q4,q5,a,b,Ac,M,E0 = sy.symbols('p q2 q3 q4 q5 a b Ac M E0')
    G1,G2,G3,G4,G5 = sy.symbols('G1:6')
    leading = q5*(q4*(q3*(q2*(p*b/a**2*Ac+p*G1-G2)+G3)-G4)+G5)
    sameM = q5*(q4*(q3*(q2*(p*(-M/a**2+G1-E0)-G2)+G3)-G4)+G5)
    ck(sy.cancel(leading.subs(Ac, (-M-a*a*E0)/b)-sameM) == 0,
       'both_original_equations_same_M')
    ck(sy.diff(leading,Ac) == q5*q4*q3*q2*p*b/a**2,
       'complete_correlated_lambda_coefficient')
    ck(sy.diff(sameM,M) == -q5*q4*q3*q2*p/a**2,
       'complete_correlated_fixed_level_coefficient')
    # Complete centered Volterra identity on independent polynomial controls.
    for k in range(1, 12):
        left, right = sy.Rational(k, 150), sy.Rational(k+2, 130)
        for degree in range(9):
            J1 = lambda z: z**(degree+2)/(degree+2)
            J2 = lambda z: z**(degree+3)/(degree+3)
            rem = lambda z: z**(degree+3)-6*J2(z)+2*z*J1(z)
            E = ((left**2+left*right+right**2)*right**degree+2*J1(left)
                 +(-6*(J2(right)-J2(left))+2*right*(J1(right)-J1(left)))/(right-left))
            ck(sy.cancel((rem(right)-rem(left))/(right-left)
                         -left**3*(right**degree-left**degree)/(right-left)-E) == 0,
               'complete_centered_secant_polynomial_controls')


def main():
    symbolic()
    ctx.prec = 60000
    names = ['r519/input.json','r519/smooth.json','r558/joint_supplier.json',
             'r611/native_child.json','r638/refined_source.json','r638/fixed_parent_level.json']
    inp, sm, phy, native, src, band = map(read, names)
    ck(sha(ROOT/names[0]) == src['input_sha256'] ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_physical_input')
    ck(sha(ROOT/names[-2]) == band['source_sha256'] ==
       'dfef8ceca5f9c924367885a08d087197f383b56740b4e9c21635b3cb5d3b351c',
       'native_band_bound_to_complete_source')
    ck(len(src['error_components']) == 15, 'all_fifteen_source_allowances')
    for val in src['error_components'].values():
        ck(arb(val)>0, 'source_debit_positive')
    ck((src['K_bits'],src['B_bits'],src['left'],src['right'],src['h'],src['strip_half_width'])
       == (480,496,29845,588,'1/90','3*pi/8'), 'same_source_cutoffs_and_grid')
    ck(src['reverse_conversion_explicit_radius'] == read('r630/refined_source.json')['reverse_conversion_explicit_radius'],
       'inherited_reverse_conversion_radius')
    ck(sm['smooth_floor_places'] == 4037, 'original_smooth_floor')
    c0 = native['centers'][-1]
    q,q0 = int(c0['q']),int(c0['qprev'])
    U0 = int(Q(*map(int,c0['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = Q(34*q+7*q0,B)
    P4,D4 = 180*U0+37*U1,180*q+37*q0
    P5,D5 = 467*U0+96*U1,467*q+96*q0
    ck(U1*q-U0*q0 == 1 and 6<H<7, 'unchanged_unimodular_phase')
    ck(P5*D4-P4*D5 == 1, 'positive_physical_orientation')
    A = lambda s: (5+13*H)*s+(2+5*H)
    R = lambda s: 2+1/s
    V = lambda s: 1+1/R(s)
    W = lambda s: 1+1/V(s)
    v = lambda s: 2+1/W(s)
    t = lambda s: v(s)/(1+H*v(s))
    physical = lambda s: (P5*s+P4)/(D5*s+D4)
    L,U = Q('11.52736364738718'),Q('11.90294261658792')
    storedSL = 1/(arb(band['R_strip'][1])-2)
    storedSU = 1/(arb(band['R_strip'][0])-2)
    ck(ab(L)<storedSL<storedSU<ab(U), 'outward_actual_native_S_band')
    ck(11<L<U<12, 'same_single_integer_S_cell')
    Y = arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    pi = arb.pi()
    C = pi*pi/48
    c = 1-(2*pi).log()+arb.const_euler()
    lam0 = arb(B)*(Y-2-arb(B).log())
    lip = 5*arb(B)/Y
    Astar = A(L)
    Vlo,Vhi = V(L),V(U)
    Wlo,Whi = W(U),W(L)
    vlo,vhi = v(L),v(U)
    pmax = vhi*vhi/vlo
    q2max = (vhi-2)/(vlo-2)**2
    q3max = (Whi-1)/(Wlo-1)**2
    q4max = (Vhi-1)/(Vlo-1)**2
    q5max = U*U/L
    finite4 = q4max*(q3max*(2*q2max*(pmax+1)+1)+2)
    finite5 = q5max*(finite4+3)
    # Retain all inherited signed g-secant estimates, including the newly
    # added negative small-argument g-secant in this positive return.
    gp = lambda z: ab(z).log()+1-c-ab(z)
    ck(gp(1/vhi)>-1, 'first_gsec_lower')
    ck(gp(vhi-2)<1, 'second_gsec_upper')
    ck(gp(Wlo-1)>0, 'third_gsec_positive')
    ck(gp(Vlo-1)>0 and gp(Vhi-1)<1, 'fourth_gsec_between_zero_and_one')
    ck(gp(1/U)>-2 and gp(1/L)<0, 'fifth_gsec_negative_above_minus_two')
    for upper in (1/vlo,vhi-2,Whi-1,Vhi-1,1/L):
        ck(8*C*ab(upper)**2<1, 'all_five_complete_centered_remainders_below_one')
    tmax = t(U)
    ck(c-ab(tmax).log()-1+ab(tmax)/arb(B)>0,
       'actual_original_hsec_nonnegative')
    tail = 1/(2*arb(B)**2*ab(Astar)**2)
    bound = ab(Astar)*(lam0-lip-8*C*ab(tmax)**2)-ab(finite5)-1-tail
    # Conservative derivative bounds on 11<S<12, keeping prior32768.
    deriv = Q(144)+12*32768+1008+36+Q(4,11)
    ck(deriv == Q(4338448,11) and deriv<524288, 'complete_K5_derivative_budget')
    ck(ab(Astar)*lam0>524288, 'actual_K5_increasing_between_same_roots')
    ck(arb(1)/11*(arb(12).log()+abs(c))+arb(1)/242<2,
       'new_g_uniform_bound')
    ck(gp(Q(1,12))>-3 and gp(Q(1,11))<3,
       'new_gprime_uniform_bound')
    ck(524288-ab(Astar)*(lip+8*C*ab(tmax)**2)-ab(finite5)>0,
       'joint_original_equations_stronger_than_supplier_only')
    ck(bound>arb('1.71750855319356e4089'), 'strict_necessary_gap_gain')
    for i in range(1,18):
        for j in range(i+1,20):
            l = L+(U-L)*Q(i,21)
            u = L+(U-L)*Q(j,21)
            a,b = t(l),t(u)
            x,xU = 1/v(u),1/v(l)
            r,ss = v(l)-2,v(u)-2
            jj,kk = W(u)-1,W(l)-1
            m,n = V(l)-1,V(u)-1
            rr,ss5 = R(u)-2,R(l)-2
            ps = (xU/x**2,ss/r**2,kk/jj**2,n/m**2,ss5/rr**2)
            f4 = ps[3]*ps[2]*ps[1]*ps[0]*b/a**2
            f5 = ps[4]*f4
            A3 = lambda vv: (1+3*H)*vv+(1+2*H)
            rho = lambda vv: vv*(3*vv+2)/(vv+1)
            factor = (n*A3(V(l))/(m*A3(V(u))))**2*(rho(V(u))/rho(V(l)))**3
            ck(f4/((2+5*H)*R(u)+(1+3*H)) == factor and factor>1,
               'inherited_exact_joint_factor')
            ck(f5/A(u) == u/l*factor and f5>A(u)>Astar,
               'sharp_sixth_leading_coefficient')
            ck(all(g<mx for g,mx in zip(ps,(pmax,q2max,q3max,q4max,q5max))),
               'complete_correlated_finite_debit_controls')
            yy,zz = physical(l),physical(u)
            gap = zz-yy
            ck(gap>0 and B*B*gap == b-a, 'same_original_points_positive_orientation')
            ck(u-l == gap*(D5*l+D4)*(D5*u+D4), 'full_physical_denominator_gap')
            totalgap = a*b*x*xU*r*ss*jj*kk*m*n*rr*ss5
            ck(u-l == (b-a)/totalgap, 'all_six_physical_reciprocal_gap_factors')
            N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
            ck(Q(1,2)<=N*gap<1, 'literal_original_N')
            e0 = a*b/(4*B*B*N*gap)
            e5 = e0*x*xU*r*ss*jj*kk*m*n*rr*ss5
            ck(e5 == 1/(4*N*(u-l)), 'exact_final_tail_same_N')
            ck(ab(e5)<tail, 'complete_returned_tail_bound')
            cp = x*x/xU*r*r/ss*jj*jj/kk*m*m/n*rr*rr/ss5
            ck(e0+cp*e5 == e0*(1+x**3*r**3*jj**3*m**3*rr**3),
               'complete_end_debit_after_four_intermediate_cancellations')
            for z in (l,u):
                w = (96*z+37)/(467*z+180)
                ck(physical(z) == (U0+U1*w)/(q+q0*w), 'literal_native_chart')
    previous = None
    for n in (10,100,1000,10000):
        l,u = L+(U-L)/(n+1),L+(U-L)/n
        rhoS = lambda z: z*(3*z+1)*(13*z+5)/((2*z+1)*(5*z+2))
        f5 = (rhoS(u)/rhoS(l))**3*A(l)**2/A(u)
        error = f5-Astar
        ck(error>0 and (previous is None or error<previous), 'sharp_geometric_infimum_sequence')
        previous = error
    # Independent reconstruction of the same complete affine source union.
    analytic = sum((arb(z).upper() for z in src['error_components'].values()), arb(0))
    source = (arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    decscale = arb(10)**4037
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*decscale)+arb(0,(1/(2*decscale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    yc = Q(int(inp['y_num']),int(inp['y_den']))
    def level_at(z):
        disp = ab(z-yc)
        transport = abs(disp)*(arb(31)/2-abs(disp).log())
        return smooth-source+Y*disp+arb(0,green)+arb(0,transport.upper()),transport
    alpha = Q(5*U0+U1,B)
    fa,_ = level_at(alpha)
    Q0 = 4*q+q0
    E2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlow = (-fa.upper()-2*E2)*arb(B)**2/Y
    thigh = (-fa.lower()+2*E2)*arb(B)**2/Y
    lo,hi = ab(Q(q,B))+1/thigh,ab(Q(q,B))+1/tlow
    for digit in (7,2,1,1,2):
        lo,hi = 1/(hi-digit),1/(lo-digit)
    ck(ab(L)<lo<hi<ab(U), 'independent_complete_source_native_band')
    ck(lo.overlaps(storedSL) and hi.overlaps(storedSU), 'native_source_reconstruction_matches_stored_band')
    chosen = None
    for den in range(1,40):
        num = L.numerator*den//L.denominator+1
        if Q(num,den)<U:
            chosen = Q(num,den)
            break
    ck(chosen == Q(35,3), 'least_denominator_next_parent')
    pD,DD = 35*P5+3*P4,35*D5+3*D4
    parent = Q(pD,DD)
    inv = 23*D5+2*D4
    ck(DD == 16885*q+3471*q0 and pD == 16885*U0+3471*U1,
       'actual_parent_full_coordinates')
    ck(pD*inv%DD == 1 and inv == 11101*q+2282*q0,
       'actual_parent_modular_inverse')
    wn = (96*chosen+37)/(467*chosen+180)
    ck(wn == Q(3471,16885), 'actual_parent_native_w')
    for z in (L,U,chosen-Q(1,10000),chosen+Q(1,10000)):
        eps = z-chosen
        scaled = DD*DD*(physical(z)-parent)
        ck(scaled == 9*eps/(1+Q(3*D5,DD)*eps), 'both_orientations_parent_displacement')
        ck(Q(inv,DD)+1/scaled == Q(2,3)+1/(9*eps), 'both_orientations_parent_reciprocal_phase')
    parentlevel,transport = level_at(parent)
    ck(-1<arb(sm['original_window_coordinate'])+Y*ab(parent-yc)<1,
       'same_T0_parent_original_physical_window')
    dp = 5*arb(DD)/Y
    Up = arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    Kp = -2*arb(DD).log()+c+arb(2).log()+dp+1
    window = Up+(2*arb(DD)).log()-(Up+Kp).log()
    ck(dp<arb(1)/4 and bound>2*arb(DD).log()+arb(4).log(),
       'unchanged_complete_parent_straddle_domain')
    ck(parentlevel.contains(0), 'new_parent_level_not_separated')
    out = {'scope':'independent finite support for conditional twelve-integral return',
           'program_sha256':sha(Path(__file__)), 'suppliers_sha256':{p:sha(ROOT/p) for p in names},
           'safe_S_band':[str(L),str(U)], 'actual_S_band':[st(lo),st(hi)],
           'sharp_joint_lambda_coefficient':st(ab(Astar)),
           'finite_joint_debit':st(ab(finite5)), 'prior_finite_debit_on_new_domain':st(ab(finite4)),
           'necessary_gap_log_lower':st(bound.lower()),
           'gain_over_r637_displayed':st(bound/arb('1.71750855319356e4089')),
           'derivative_error_budget':str(deriv), 'derivative_error_bound':524288,
           'new_literal_N_tail_upper':st(tail.upper()),
           'next_parent_S':str(chosen), 'next_parent_native_w':str(wn),
           'next_parent_physical_denominator_digits':len(str(DD)),
           'next_parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
           'same_T0_parent_level_bounds':[st(parentlevel.lower()),st(parentlevel.upper())],
           'same_T0_parent_level_contains_zero':parentlevel.contains(0),
           'parent_straddle_log_window_lower':st(window.lower()),
           'all_fifteen_allowances_retained':True, 'literal_N_changed':False,
           'physical_realization_verified':False,'original_pair_excluded':False,
           'Lean_acceptance_claimed':False,'intermediate_signed_errors_cancelled':4,
           'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values())}
    (HERE/'independent_sixth.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('sharp_joint_lambda_coefficient','finite_joint_debit',
          'necessary_gap_log_lower','gain_over_r637_displayed','same_T0_parent_level_bounds',
          'same_T0_parent_level_contains_zero','total_assertions')},indent=2))


if __name__ == '__main__':
    main()
