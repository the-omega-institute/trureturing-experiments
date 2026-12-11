"""Independent rational/Arb audit of the complete shift52 physical return.

This is finite supporting evidence under the inherited infinite-source,
reciprocity and actual same-two-root AC supplier premises. No Lean result.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from importlib.util import spec_from_file_location, module_from_spec
import hashlib
import json
import sys
import sympy as s
from flint import arb, ctx

sys.set_int_max_str_digits(100000)

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
CHECKS = Counter()
INPUTS = {}


def require(p, label):
    if not p:
        raise AssertionError(label)
    CHECKS[label] += 1


def read(name):
    path = BASE / name
    data = path.read_bytes()
    INPUTS[name] = hashlib.sha256(data).hexdigest()
    return json.loads(data)


def ball(x):
    if isinstance(x, F):
        return arb(x.numerator) / x.denominator
    return arb(x)


def text(x):
    return x.str(210, radius=True)


def algebra():
    u, H = s.symbols('u H', positive=True)
    digits = [2, 1, 1, 2, 11, 1, 2, 2, 9, 1, 1, 3, 52]
    ns = [u, s.Integer(1)]
    for a in reversed(digits):
        ns.insert(0, s.expand(a * ns[0] + ns[1]))
    require(len(ns) == 15, 'fifteen_raw_numerators')
    rs = [ns[j+1]/ns[j] for j in range(14)]
    A = H*ns[0]+ns[1]
    t = ns[0]/A
    require(s.cancel(s.diff(t, u)+1/A**2) == 0, 'negative_normalized_orientation')
    for j, r in enumerate(rs):
        require(s.cancel(s.diff(r, u)-(-1)**j/ns[j]**2) == 0,
                'fourteen_ratio_determinants')
    raw = s.symbols('raw0:14')
    J1 = s.symbols('j1_0:14')
    J2 = s.symbols('j2_0:14')
    phi = s.symbols('phi0:15')
    residual = sum(ns[j]**3*(phi[j]-raw[j]-rs[j]**3*phi[j+1]
                    +6*J2[j]-2*rs[j]*J1[j]) for j in range(14))
    telescope = ns[0]**3*phi[0]-phi[14] - sum(ns[j]**3*raw[j]
                    -6*ns[j]**3*J2[j]+2*ns[j+1]*ns[j]**2*J1[j]
                    for j in range(14))
    require(s.cancel(residual-telescope) == 0, 'complete_reciprocity_telescope')
    require(len(J1)+len(J2)+2 == 30 and len(raw) == 14,
            'thirty_integrals_fourteen_offsets')
    for j in range(14):
        require(ns[j] != 0 and ns[j+1] != 0, 'nonzero_raw_integral_coefficients')
    K, g, j1, j2 = [s.Function(x) for x in ('K', 'g', 'J1', 'J2')]
    p0, pv, kp, gp, c = s.symbols('p0 pv kp gp c')
    old = 52+1/u
    ret = u**3*(K(old)-p0-g(1/u))+6*u**3*j2(1/u)-2*u**2*j1(1/u)
    derivative = s.diff(ret, u)
    changes = {}
    for obj in derivative.atoms(s.Subs):
        changes[obj] = {K:kp, g:gp, j1:pv/u, j2:pv/u**2}[obj.expr.expr.func]
    expected = (3*u*u*K(old)-u*kp-3*u*u*(p0+g(1/u))+u*gp
                +18*u*u*j2(1/u)-4*u*j1(1/u)-4*pv/u)
    require(s.cancel(derivative.xreplace(changes)-expected) == 0,
            'actual_derivative_has_no_Phi_derivative')
    G = lambda r:r*(s.log(r)-c)-r*r/2
    Gp = lambda r:s.log(r)+1-c-r
    require(s.simplify(-3*u*u*G(1/u)+u*Gp(1/u)
                -(2*u*s.log(u)+(2*c+1)*u+s.Rational(1,2))) == 0,
            'smooth_reciprocal_terms_combined')
    A13 = (29675+77057*H)*old+8418+21859*H
    require(s.expand(u*A13-A) == 0, 'correct_negative_lambda_coefficient')
    d, e, r = s.symbols('d e r', positive=True)
    kernel = -6*r*r+2*e*r
    absolute = s.integrate(kernel, (r,d,e/3))-s.integrate(kernel, (r,e/3,e))
    require(s.expand(absolute-(29*e**3/27+2*d**3-e*d*d)) == 0,
            'broad_kernel_absolute_integral')
    require(s.cancel(d*d+d*e+e*e+d*d+absolute/(e-d)
                     -56*e**3/(27*(e-d))) == 0,
            'both_centered_endpoint_debits_retained')
    eps = s.symbols('eps0:15')
    coeff = s.symbols('c0:14')
    weighted = sum((-1)**i*s.prod(coeff[:i])*(eps[i]+coeff[i]*eps[i+1])
                   for i in range(14))
    require(s.expand(weighted-eps[0]+s.prod(coeff)*eps[14]) == 0,
            'thirteen_internal_cancellations_two_endpoints')
    aa, bb, M, E0, ac, p = s.symbols('a b M E0 ac p')
    require(s.cancel((p*bb/aa**2*ac-p*(-M/aa**2-E0))
                .subs(M,-bb*ac-aa*aa*E0)) == 0, 'both_equations_common_M')
    hb, ha, eb, ea, kab, rb, lam = s.symbols('hb ha eb ea kab rb lam')
    ac_value = lam+(hb-ha)/(bb-aa)+(eb-ea)/(bb-aa)-kab
    explicit_e0 = (bb*kab-rb-(aa*hb-bb*ha)/(bb-aa)
                   -(aa*eb-bb*ea)/(bb-aa))/aa**2
    require(s.cancel((bb*ac_value+M+aa**2*explicit_e0)
                      .subs(M,rb-bb*lam-hb-eb)) == 0,
            'common_M_E0_defined_from_same_endpoint')
    require(F(192,343)+F(64,7)+F(4,7)+16<49,
            'complete_common_M_E0_bound')
    return [tuple(int(s.expand(n).coeff(u,k)) for k in (1,0)) for n in ns]


def main():
    ns = algebra()
    ctx.prec = 62000
    original = read('r519/input.json')
    smooth_data = read('r519/smooth.json')
    supplier = read('r558/joint_supplier.json')
    native = read('r611/native_child.json')
    source_data = read('r680/refined_source.json')
    previous = read('r678/refined_source.json')
    band = read('r680/fixed_parent_level.json')
    old_supplier = read('r664/twenty_eight_integral_return.json')
    require(INPUTS['r519/input.json'] ==
        'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
        'fixed_original_input')
    require(INPUTS['r680/refined_source.json'] ==
        'c91f59fa63b90b26574e6a4092490991d99a59e5cd5f3d9614f1745f8837e4ae'
        == band['new_complete_source_sha256'], 'fixed_R680_source')
    require(old_supplier['K13_derivative_error_bound'] == 2**42,
            'actual_inherited_supplier_bound')
    errors = source_data['error_components']
    require(len(errors) == 20, 'all_twenty_allowances')
    for name, val in errors.items():
        require(arb(val) > 0, 'positive_allowance')
        require(name == 'omitted_r606_cutoff_increment' or
                val == previous['error_components'][name], 'other_nineteen_preserved')
    for name in ('reverse_conversion_explicit_radius','reconstructed_R630_parts','reconstruction_stages'):
        require(source_data[name] == previous[name], 'finite_leaves_reverse_conversion_preserved')
    require((source_data['K_bits'],source_data['B_bits'],source_data['h'],
             source_data['strip_half_width']) == (496,512,'1/360','3*pi/8'),
            'unchanged_complete_grid')
    require(source_data['full_infinite_source_tail_retained'] and
            not source_data['literal_N_changed'] and not source_data['fixed_T0_changed'],
            'unchanged_original_scope')
    last = native['centers'][-1]
    q, q0 = int(last['q']), int(last['qprev'])
    U0 = int(F(*map(int,last['r']))*q)
    U1 = (U0*q0+1)//q
    B = 5*q+q0
    H = F(34*q+7*q0,B)
    require(U1*q-U0*q0 == 1 and 6<H<7, 'original_unimodular_chart')
    D13 = 2768313*q+569074*q0
    P13 = 2768313*U0+569074*U1
    D52 = 144737572*q+29753279*q0
    P52 = 144737572*U0+29753279*U1
    require(P52*D13-P13*D52 == -1, 'negative_full_physical_orientation')
    YC = F(int(original['y_num']),int(original['y_den']))
    require(F(int(original['A']),int(original['S'])) == YC%1, 'original_phase')
    require(F(int(original['a_num']),int(original['a_den'])) ==
        -2*(1/(YC+F(1,1000))+1/(YC+F(2,2001))), 'full_original_aphys_denominators')
    Y = arb(supplier['physical']['fresh_Y_ball_absolute_precision_retained'])
    require(smooth_data['smooth_floor_places'] == 4037, 'absolute_smooth_precision')
    unit = arb(10)**(-4037)
    smooth = (int(smooth_data['smooth_floor'])+arb(1)/2)*unit+arb(0,(unit/2).upper())
    saved_green = arb(smooth_data['complete_Green_error']).upper()
    component_green = sum((arb(x).upper() for x in smooth_data['Green_error_components']),arb(0)).upper()
    green = max(saved_green,component_green)
    radius = sum((arb(x).upper() for x in errors.values()),arb(0))
    source = (arb(source_data['finite_grid'])+arb(0,radius.upper())).union(arb(source_data['complete_source']))
    def level(x):
        displacement = ball(x-YC)
        require(-1 < arb(smooth_data['original_window_coordinate'])+Y*displacement < 1,
                'original_window')
        transport = abs(displacement)*(arb(31)/2-abs(displacement).log())
        return smooth-source+Y*displacement+arb(0,green)+arb(0,transport.upper())
    alpha = F(5*U0+U1,B)
    alpha_level = level(alpha)
    Q0 = 4*q+q0
    e2 = 2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlow = (-alpha_level.upper()-2*e2)*arb(B)**2/Y
    thigh = (-alpha_level.lower()+2*e2)*arb(B)**2/Y
    aa, bb = 1551518+4028823*H, 29675+77057*H
    inv = lambda t:(77057-ball(bb)*t)/(ball(aa)*t-4028823)
    for t in (tlow,thigh):
        require(ball(aa)*t-4028823 > 0, 'both_inverse_denominators_positive')
    ulo,uhi = inv(thigh),inv(tlow)
    saved = [arb(z) for z in band['licensed_next_shift52_band']]
    for direct, old in zip((ulo,uhi),saved):
        require(abs(direct-old)<arb('1e-174'), 'saved_direct_endpoint_rounding')
    ulo,uhi = ulo.union(saved[0]),uhi.union(saved[1])
    L,U = F('.04199112077047'),F('2.64122416028746')
    require(ball(L)<ulo<uhi<ball(U), 'licensed_shift52_rectangle')
    A = lambda v:aa*v+bb
    tn = lambda v:(4028823*v+77057)/A(v)
    xx = lambda v:(P52*v+P13)/(D52*v+D13)
    raw = lambda v:[a*v+b for a,b in ns]
    ratios = lambda v:[F(raw(v)[j+1],raw(v)[j]) for j in range(14)]
    def pairs(l,h):
        rl,rh = ratios(l),ratios(h)
        return [(min(a,b),max(a,b)) for a,b in zip(rl,rh)]
    def xi(v):
        z = F(1)
        for r in ratios(v)[::2]: z *= r
        return z
    rb = pairs(L,U)
    C = arb.pi()**2/48
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    require(abs(c)<1 and abs(ball(F(1,24)).log())<4 and abs(ball(F(53,20)).log())<4,
            'simple_log_bounds')
    require(F(1,24)<L<U<F(53,20), 'simple_rational_rectangle')
    derivative = 2*F(53,20)**2+F(53,20)*2**42+11*F(53,20)+F(1,2)+96
    require(derivative<2**44, 'complete_derivative_less_than_two_pow44')
    lam = arb(B)*(Y-2-arb(B).log())
    delta = 5*arb(B)/Y
    astar = A(L)
    require(ball(astar)*lam > 2**44, 'strict_decrease_on_actual_interval')
    require(c-ball(tn(L)).log()-1+ball(tn(L))/B>0, 'positive_hsec')
    require(F(1,8)<tn(U)<tn(L)<F(1,7) and C<arb(1)/4 and B>1 and delta<1,
            'common_M_E0_numeric_domain')
    require(52+1/U>F('35.92986030148792') and 52+1/L<F('221.046919550555'),
            'only_actual_composition_inside_supplier_domain')
    debit = arb(0)
    g_bounds = []
    for j,(d,e) in enumerate(rb):
        require(0<d<e, 'positive_ordered_ratio_rectangle')
        if j<13:
            require(3*d>e,'first_thirteen_one_sign_kernel')
        else:
            require(3*d<e and ball(F(56,27)*e**3/(e-d))<8*ball(e)**2,
                    'last_reciprocal_split_bound')
        gp_d = ball(d).log()+1-c-ball(d)
        gp_e = ball(e).log()+1-c-ball(e)
        # g' is concave with sole maximum -c at 1.
        sup = max(abs(gp_d).upper(),abs(gp_e).upper(),abs(c).upper())
        integer = int(sup.ceil().unique_fmpz())+1
        require(sup<integer,'independent_integer_absolute_g_debit')
        g_bounds.append(integer)
        debit = ball(e/d**2)*(debit+integer+8*C*ball(e)**2)
    tail = 1/(2*arb(B)**2*ball(astar)**2)
    lower = ball(astar)*(lam-delta-8*C*ball(tn(L))**2)-debit-1-tail
    inherited = arb(band['necessary_gap_log_lower'])
    require(0<lower<inherited, 'retain_stronger_inherited_gap_barrier')
    for i in range(1,10):
        l = L+(U-L)*F(i,12)
        for j in range(i+1,12):
            h = L+(U-L)*F(j,12)
            a,b = tn(h),tn(l)
            pp = pairs(l,h)
            factor = b/a**2
            product,cp,dp = F(1),F(1),F(1)
            for d,e in pp:
                factor *= e/d**2
                product *= d*e
                cp *= d*d/e
                dp *= d**3
            exact = (xi(h)/xi(l))**3*A(h)**2/A(l)
            require(factor == exact and factor>astar, 'joint_coefficient_strict_bound')
            physical_gap = xx(l)-xx(h)
            require(physical_gap>0 and b-a==B*B*physical_gap, 'same_physical_gap_orientation')
            require(h-l==physical_gap*(D52*l+D13)*(D52*h+D13), 'both_full_physical_denominators')
            require(h-l==(b-a)/(a*b*product), 'all_fourteen_reciprocal_gap_factors')
            N = (physical_gap.denominator+2*physical_gap.numerator-1)//(2*physical_gap.numerator)
            require(F(1,2)<=N*physical_gap<1, 'literal_physical_N')
            t0=a*b/(4*B*B*N*physical_gap)
            t14=t0*product
            require(t14 == 1/(4*N*(h-l)) and ball(t14)<tail, 'complete_N_tail')
            require(t0+cp*t14==a*b*(1+dp)/(4*B*B*N*physical_gap), 'both_weighted_endpoint_tails')
    parent = xx(F(1))
    DD, PP = D52+D13,P52+P13
    w = F(30322353,147505885)
    require(parent==F(PP,DD)==(U0+U1*w)/(q+q0*w), 'literal_physical_parent')
    require(PP*D52%DD==1, 'negative_chart_modular_inverse')
    value=level(parent)
    dp=5*arb(DD)/Y
    up=arb(DD)*(Y-2-5/Y-arb(DD).log())+2*arb(DD).log()-c-1
    kp=-2*arb(DD).log()+c+arb(2).log()+dp+1
    window=up+(2*arb(DD)).log()-(up+kp).log()
    require(dp<arb(1)/4 and up+kp>1,'complete_straddle_domain')
    require(value.contains(0) and value.mid()<0,'unresolved_next_parent')
    stages = read('r653/refined_source.json')['stages']
    key = 'omitted_new_cutoff_increment'
    stage = stages[key]
    require((stage['old_bits'],stage['new_bits'],stage['last_j']) == (408,416,-25018),
            'current_candidate_stage_endpoint')
    budget_path = BASE/'r563/denominator_discrepancy.py'
    INPUTS['r563/denominator_discrepancy.py'] = hashlib.sha256(budget_path.read_bytes()).hexdigest()
    spec = spec_from_file_location('inherited_prefix_budget_r681_independent',budget_path)
    prefix_module = module_from_spec(spec)
    spec.loader.exec_module(prefix_module)
    budget = prefix_module.budget(F(int(original['A']),int(original['S'])),2**416)
    require(str(budget['C2']) == stage['C2'] and str(budget['C3']) == stage['C3'],
            'actual_all_prefix_budgets_recomputed')
    n0 = arb(2**408+1)
    rational_mean = F(2**416-2**408,12*int(original['S'])**2)
    actual_a = ball(F(int(original['a_num']),int(original['a_den'])))
    stage_constant = ball(budget['C2'])+ball(rational_mean)+abs(actual_a)*ball(budget['C3'])/(3*n0)
    def remainder(j):
        tt = (arb(j)/90).exp()
        require(n0*tt>3,'candidate_complete_half_line_monotonicity')
        return stage_constant*(-n0*tt).exp()*(tt*tt+2*tt/n0+2/n0**2)/4
    old_tail,new_tail = remainder(-25018),remainder(-25017)
    require(arb(errors[key]).contains(old_tail),'current_candidate_tail_reproduced')
    saving = old_tail-new_tail
    require(saving>value.upper()>0,'one_candidate_node_unsigned_saving_suffices')
    candidate = {'component':key,'old_bits':408,'new_bits':416,'first_j':-25017,
                 'last_j':-25017,'nodes':1,'coordinate':str(F(-25017,90)),
                 'weight':'1/360','old_complete_tail':text(old_tail),
                 'new_complete_tail':text(new_tail),'unsigned_radius_saving':text(saving),
                 'unsigned_margin_over_parent_upper':text(saving-value.upper()),
                 'C2':str(budget['C2']),'C3':str(budget['C3']),
                 'actual_signed_node_acquired':False,'parent_sign_proved':False}
    for v in (L,F(1),U):
        require(B*A(v)==D52*v+D13 and xx(v)==alpha+tn(v)/B**2,
                'complete_original_normalized_chart')
        require(1000*xx(v)+1>0 and 2001*xx(v)+2>0,'positive_original_F_prefactor')
    result = {
        'scope':'independent finite support for conditional complete shift52; no source identification or Lean acceptance',
        'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'fixed_main_input':'054ed5803a2c8a75a6722ee644ddaba59e24be6f',
        'input_sha256':INPUTS, 'numerator_chain':ns,'shift_from_V14':52,
        'safe_band':[str(L),str(U)],'actual_band':[text(ulo.lower()),text(uhi.upper())],
        'sharp_joint_coefficient':text(ball(astar)), 'absolute_integer_g_bounds':g_bounds,
        'coarse_joint_debit':text(debit),'necessary_gap_log_lower':text(lower.lower()),
        'retained_necessary_gap_log_lower':band['necessary_gap_log_lower'],
        'ratio_to_inherited':text(lower/inherited),'literal_N_tail_upper':text(tail.upper()),
        'derivative_error_rational':str(derivative),'K52_derivative_error_bound':2**44,
        'parent_native_w':str(w),'parent_level_bounds':[text(value.lower()),text(value.upper())],
        'parent_contains_zero':value.contains(0),'parent_straddle_log_window_lower':text(window.lower()),
        'parent_physical_denominator_digits':len(str(DD)),
        'parent_original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'single_radius_saving_threshold':text(value.upper()),'analytic_radius':text(radius),
        'next_one_node_candidate':candidate,
        'finite_radius':text(arb(source_data['finite_grid']).rad()),
        'all_twenty_allowances_retained':True,'integral_terms':30,'raw_offsets':14,
        'both_original_equations_retained':True,'literal_N_changed':False,'fixed_T0_changed':False,
        'actual_interval_only':True,'physical_realization_verified':False,
        'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(CHECKS),'total_assertions':sum(CHECKS.values())}
    (HERE/'independent_shift52.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('program_sha256','numerator_chain','sharp_joint_coefficient',
        'coarse_joint_debit','necessary_gap_log_lower','derivative_error_rational','parent_level_bounds',
        'parent_contains_zero','parent_straddle_log_window_lower','total_assertions')},indent=2))


if __name__=='__main__':
    main()
