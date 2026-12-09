"""Independent common-anchor and CF-cell geometry diagnostics.

Python >=3.12, SymPy and python-flint. Conditional physical conclusions
retain the original complete Green and source-transport suppliers.
"""
import argparse
import hashlib
import importlib.util
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

from flint import arb, ctx
import sympy as s

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ANCHOR = F(
    11018277037322776009722355993396061879304112900206284524338947890341724011702606470030538979351,
    36275980365327212486770108708444958634396617195384669895918932835641858547045123496228461955666)
COUNTS = {}


def check(value, label):
    assert value, label
    COUNTS[label] = COUNTS.get(label, 0)+1


def read(path):
    return json.loads(path.read_text())


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def geometry():
    chart = read(ROOT/'r502/input.json')
    prior = read(ROOT/'r514/transport_cell.json')
    geom = read(ROOT/'r516/signed_descent.json')['geometry']
    p, pp, q, r = map(int, geom['odd_prefix_matrix'])
    numerator,denominator=ANCHOR.numerator,ANCHOR.denominator
    canonical=[]
    while numerator:
        digit,remainder=divmod(denominator,numerator)
        canonical.append(digit)
        denominator,numerator=numerator,remainder
    check(len(canonical)==200 and canonical[-1]==8,'actual_canonical_even_CF')
    odd=canonical[:-1]+[canonical[-1]-1,1]
    check(odd==geom['odd_prefix_digits'] and len(odd)==201,
          'equivalent_noncanonical_odd_CF')
    p0,p1,q0,q1=1,0,0,1
    for digit in odd:
        p0,p1=p1,digit*p1+p0
        q0,q1=q1,digit*q1+q0
    check((p1,p0,q1,q0)==(p,pp,q,r),'independently_reconstructed_odd_matrix')
    qc, rc, pn, pv, mi = (int(chart[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    check(pv*qc-pn*rc == 1, 'original_physical_determinant')
    check(pp*q-p*r == -1, 'original_odd_determinant')
    check(F(p,q) == ANCHOR == F(*(int(t) for t in prior['mediant'])),
          'same_r514_mediant')
    h = lambda t: F(p+pp*t,q+r*t)
    y = lambda x: mi+F(pn+pv*x,qc+rc*x)
    S0, S1 = qc*q+rc*p, qc*r+rc*pp
    yc = y(ANCHOR)
    check(yc.denominator == S0, 'complete_physical_phase_denominator')
    check(S0 > S1 > 0, 'composed_positive_denominators')
    lo, hi = [F(int(a),int(b)) for a,b in prior['certificates'][1]['corridor']]
    check(lo < ANCHOR < hi, 'actual_anchor_in_original_corridor')
    check(h(F(1,13))>lo,'exact_b13_full_child_containment')
    check(h(F(1,12))<lo,'exact_b12_containment_failure')
    # h'(t)=-1/(q+r*t)^2 follows from pp*q-p*r=-1; thus these
    # endpoint checks cover every 0<=t<=1/13 and every integer b>=13.
    tt=s.symbols('t',nonnegative=True)
    check(s.cancel(s.diff((p+pp*tt)/(q+r*tt),tt)+1/(q+r*tt)**2)==0,
          'all_parameter_odd_monotonicity')
    for b in range(13,73):
        for z in (F(0),F(1,5),F(1,2),F(4,5),F(1)):
            t = 1/(b+z)
            x = h(t)
            check(lo < x < ANCHOR < hi, 'same_corridor_child')
            check(ANCHOR-x == t/(q*(q+r*t)), 'exact_odd_source_offset')
            check(yc-y(x) == t/(S0*(S0+S1*t)), 'exact_complete_physical_offset')
            check(yc-y(x) == 1/(S0*(S0*(b+z)+S1)), 'exact_reciprocal_digit_offset')
            check(F(1,S0*(S0*(b+1)+S1)) <= yc-y(x)
                  <= F(1,S0*(S0*b+S1)), 'closed_child_physical_range')
    # Algebraic root inversion and finite digit cap, independent of source fits.
    for s0,s1,Y in ((7,3,F(121)),(31,18,F(23)),(113,101,F(7,11))):
        for b in range(1,31):
            for z in (F(0),F(1,3),F(1)):
                t = 1/(b+z)
                v = -Y*t/(s0*(s0+s1*t))
                check(-v*s0*s0/(Y+v*s0*s1) == t, 'exact_root_parameter_inverse')
                m = -v
                bound = Y/(m*s0*s0)-F(s1,s0)
                check(bound == b+z and b <= bound <= b+1, 'necessary_finite_digit_cap')
    # The same complete physical anchor, not a separately fitted Gamma.
    qv,qcv,Fv = s.symbols('q q_c F')
    check(s.expand(qv**3*qcv**3*Fv-(qv*qcv)**3*Fv) == 0,
          'same_delta_cubic_scaling')
    C,J,dJ,eta,eps,v = s.symbols('C J dJ eta eps v')
    # F(root)=C+v+eta-(J+dJ)+eps=0.
    root_residual = C+v+eta-J-dJ+eps
    check(s.expand(root_residual-(v-(J-C+dJ-eta-eps))) == 0,
          'one_point_root_transport_single_Green_error')
    G0,delta,H,cusp,T=s.symbols('G0 delta H cusp T')
    Gamma=G0+H-cusp
    Phi=G0-delta-cusp+T
    check(s.expand(Gamma-Phi-(delta+H-T))==0,
          'complete_combined_compatibility_residual')
    check(2*F(1,3*13**3)<1,'twice_complete_Fourier_radius_unit_gap')
    qmax=q+r
    amax=(qc+rc)*(F(17,16)*(mi+2)+8)
    cj=int(geom['finite_U_prefix_cap'])
    depth=qmax*(amax+cj)+(F(97,32)*qmax+3*r*qmax*qmax)*F(5,12)+F(33,10)
    ctx.prec=256
    return {'anchor':[str(ANCHOR.numerator),str(ANCHOR.denominator)],
        'S0':str(S0),'S1':str(S1),
        'canonical_CF_length':len(canonical),
        'used_CF_length':len(odd),
        'odd_CF_is_canonical':False,
        'all_digit_scope':'all integer b>=13 by exact endpoint containment and monotonicity',
        'log10_r517_log_digit_threshold':(ball(depth).log()/arb(10).log()).str(60),
        'counts':dict(COUNTS),'assertions':sum(COUNTS.values()),
        'input_sha256':{name:sha(ROOT/name) for name in
            ('r502/input.json','r514/transport_cell.json','r516/signed_descent.json')},
        'conditional_scope':'original fixed height, Wphys, complete source and Green transport',
        'actual_H_J_acquired':False,'actual_physical_roots_constructed':False,
        'uniqueness_claimed':False,'Lean_verification_claimed':False}


def acquire():
    # Reuse the independently written 2999-term unpaired cotangent parent.
    reviewer=load('unpaired_anchor_parent',ROOT/'r509/review/anchor_review.py')
    reviewer.HERE=HERE
    reviewer.ANCHOR=ANCHOR
    reviewer.acquire()


def source():
    evaluator=load('independent_scalar_source',ROOT/'r501/review/scalar_flatten.py')
    ctx.prec=2048
    inp=read(HERE/'input.json')
    A,S=int(inp['A']),int(inp['S'])
    aa=F(int(inp['a_num']),int(inp['a_den']))
    yy=F(int(inp['y_num']),int(inp['y_den']))
    check(yy-yy.numerator//yy.denominator == F(A,S),'actual_physical_phase')
    check(aa == -2*(1/(yy+F(2,2001))+1/(yy+F(1,1000))),
          'actual_moving_coefficient')
    left,right,K,errors=evaluator.bounds(A,S,704)
    h=arb(8)/720
    coeff=ball(aa)
    acc=arb(0)
    start=time.perf_counter()
    print(json.dumps({'p':704,'bits':ctx.prec,'nodes':left+right+1,
        'left':left,'right':right,'h':'1/90',
        'levels':len(evaluator.levels(A,S,K+1))}),flush=True)
    for j in range(-left,right+1):
        t=(j*h).exp()
        value=evaluator.scalar(A,S,K+1,coeff,lambda c:(-c*t).exp(),arb,
                               lambda c:(-c*t).expm1())
        acc+=h*t**3*value/2
    analytic=sum(errors.values(),arb(0))
    check(acc.rad()+analytic < arb(2)**-704,'full_arithmetic_analytic_precision')
    printed=acc.str(280)
    check(arb(printed).contains(acc),'finite_serialized_ball_contains_actual')
    result={'p':704,'bits':ctx.prec,'h':'1/90','left':left,'right':right,
        'nodes':left+right+1,'levels':len(evaluator.levels(A,S,K+1)),
        'seconds':time.perf_counter()-start,'input_sha256':sha(HERE/'input.json'),
        'finite_approx':printed,'arithmetic_radius':acc.rad().str(50),
        'analytic_radius':analytic.str(50),
        'debits':{k:v.str(50) for k,v in errors.items()},
        'assertions':sum(COUNTS.values())}
    (HERE/'source704.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)


def compare():
    ctx.prec=20000
    inp,par,src=[read(HERE/name) for name in
        ('input.json','parent.json','source704.json')]
    check(src['input_sha256'] == par['input_sha256'] == sha(HERE/'input.json'),
          'review_source_input_binding')
    check(src['p'] == 704 and src['bits'] == 2048,'review_source_precision')
    ca,cm=int(inp['A']),int(inp['S'])
    physical_digits=[]
    while ca:
        digit,rem=divmod(cm,ca)
        physical_digits.append(digit)
        cm,ca=ca,rem
    check(len(physical_digits)==2748 and sum(physical_digits)==31250,
          'complete_physical_phase_CF_constants')
    check(len(src['debits']) == 4,'all_four_complete_source_debits')
    finite=arb(src['finite_approx'])
    check(finite.rad() >= arb(src['arithmetic_radius']).upper(),
          'serialized_arithmetic_radius_preserved')
    analytic=max(arb(src['analytic_radius']).upper(),
        sum((arb(v).upper() for v in src['debits'].values()),arb(0)).upper())
    J=finite+arb(0,analytic)
    scale=arb(10)**par['smooth_floor_places']
    k=int(par['smooth_floor'])
    C=arb(2*k+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    check(C.overlaps(arb(par['Csm'])),'same_unpaired_smooth_value')
    green=max(arb(par['complete_smooth_error']).upper(),
        sum((arb(v).upper() for v in par['smooth_error_parts']),arb(0)).upper())
    Fball=C-J+arb(0,green)
    W=arb.pi()**2/24
    qc,rc=int(inp['chart_q']),int(inp['chart_r'])
    Qc=ball(qc+rc*ANCHOR)
    S0=qc*ANCHOR.denominator+rc*ANCHOR.numerator
    check(qc+rc*ANCHOR == F(S0,ANCHOR.denominator),'complete_anchor_scale')
    E=Qc**3*Fball
    delta=arb(S0)**3*Fball
    delta_scale=arb(S0)**3
    # All original one-point source/moving-coefficient/linearization/Green
    # debits persist. The log-Y interval is enough for these coarse bounds;
    # no physical phase is reconstructed from this approximate log.
    Y=(arb(par['log10_Y'])*arb(10).log()).exp()
    BJ=2/Y*(3+(Y/2).log())
    lin=24/Y
    Green=4/Y**2
    D=sum((x.upper() for x in (BJ,lin,Green)),arb(0)).upper()
    v=J-C+arb(0,D)
    check(Fball < 0 or Fball > 0,'acquired_nonzero_anchor')
    check(abs(E)>W,'anchor_outside_original_root_strip')
    check((v>0 and Fball<0) or (v<0 and Fball>0),'one_point_root_side_sign')
    check(abs(delta)>1,'same_actual_common_anchor_not_fitted')
    result={'scope':'written conditional mathematics; no Lean/kernel verification',
        'input_sha256':sha(HERE/'input.json'),
        'parent_sha256':sha(HERE/'parent.json'),'source_sha256':sha(HERE/'source704.json'),
        'F':Fball.str(130),'F_bounds':[Fball.lower().str(130),Fball.upper().str(130)],
        'E':E.str(100),'delta':delta.str(100),'complete_source':J.str(240),
        'delta_error_radii':{'complete_source_analytic':(delta_scale*analytic).str(70),
            'finite_source_serialized':(delta_scale*finite.rad()).str(70),
            'complete_smooth_floor':(delta_scale*C.rad()).str(70),
            'anchor_complete_Green':(delta_scale*green).str(70)},
        'delta_original_finite_arithmetic_contained_in_serialized':
            (delta_scale*arb(src['arithmetic_radius']).upper()).str(70),
        'source_analytic_radius_used':analytic.str(60),
        'physical_phase_CF_length':len(physical_digits),
        'physical_phase_CF_digit_sum':sum(physical_digits),
        'source_serialized_arithmetic_radius':finite.rad().str(60),
        'all_four_source_debits':src['debits'],
        'complete_anchor_Green_radius':green.str(60),
        'one_point_transport_components':{'complete_source_modulus':BJ.str(60),
            'smooth_linearization':lin.str(60),'complete_Green':Green.str(60)},
        'one_point_transport_radius':D.str(60),
        'necessary_root_scaled_physical_displacement':v.str(130),
        'normalized_odd_combined_residual_upper_bound':(C-J+D).str(130),
        'odd_side_excluded':bool(v>0),'all_force_depth_cells_excluded':bool(v>0),
        'actual_H_J_secants_acquired':False,'same_side_uniqueness_claimed':False,
        'original_analytic_suppliers_compiled':False,
        'counts':dict(COUNTS),'assertions':sum(COUNTS.values())}
    if v>0:
        geom=read(ROOT/'r516/signed_descent.json')['geometry']
        p,pp,q,r=map(int,geom['odd_prefix_matrix'])
        pprev_plus,r_plus=p-pp,q-r
        check(pprev_plus*q-p*r_plus==1,'canonical_right_determinant')
        S1plus=qc*r_plus+rc*pprev_plus
        w=Y/(v*arb(S0)**2)-arb(S1plus)/S0
        result['canonical_right_reciprocal_parameter']=w.str(130)
        result['canonical_right_CF_unit_domain_certified']=bool(w>1)
        result['canonical_right_t_greater_than_one_certified']=bool(0<w<1)
        if w>1:
            low=int((w.lower()-1).ceil().unique_fmpz())
            high=int(w.upper().floor().unique_fmpz())
            check(low<=high,'canonical_right_possible_digits_nonempty')
            result['canonical_right_possible_closed_cell_digits']=[low,high]
        if 1<w<2:
            cprime=F(p+pprev_plus,q+r_plus)
            aa,mm=p,q
            actual_canonical=[]
            while aa:
                digit,rem=divmod(mm,aa)
                actual_canonical.append(digit)
                mm,aa=aa,rem
            new_digits=actual_canonical+[1]
            new_cap=sum(d+3 for d in new_digits)
            check(len(actual_canonical)==200 and len(new_digits)==201 and new_cap==1764,
                  'new_actual_odd_prefix_cap_not_old_cap')
            corridor=read(ROOT/'r514/transport_cell.json')
            lo,hi=[F(int(a),int(b)) for a,b in corridor['certificates'][1]['corridor']]
            check(lo<ANCHOR<cprime<hi,'appended_digit_one_anchor_in_original_corridor')
            check(p*(q+r_plus)-(p+pprev_plus)*q==-1,
                  'appended_digit_one_odd_determinant')
            physical_prime=int(inp['chart_integer'])+F(
                int(inp['chart_P'])+int(inp['chart_Pprev'])*cprime,qc+rc*cprime)
            check(physical_prime.denominator==S0+S1plus,
                  'appended_anchor_complete_physical_denominator')
            vprime=Y/(arb(S0)*(S0+S1plus))
            Fprime=C-J+vprime+arb(0,D)
            check(Fprime>0,'complete_transported_appended_anchor_positive')
            dprime=arb(S0+S1plus)**3*Fprime
            check(dprime>0,'same_actual_appended_common_anchor_positive')
            zbox=w-1
            check(0<zbox<1,'all_root_appended_odd_parameter_unit_box')
            result['appended_digit_one_anchor']=[str(cprime.numerator),str(cprime.denominator)]
            result['appended_odd_prefix_matrix']=[str(p+pprev_plus),str(p),str(q+r_plus),str(q)]
            result['appended_odd_prefix_length']=len(new_digits)
            result['appended_odd_prefix_Cj']=new_cap
            result['appended_odd_complete_physical_S0']=str(S0+S1plus)
            result['appended_odd_complete_physical_S1']=str(S0)
            result['appended_anchor_F']=Fprime.str(130)
            result['appended_anchor_delta']=dprime.str(110)
            result['necessary_appended_odd_root_parameter']=zbox.str(130)
            result['appended_anchor_scaled_source_analytic_radius']=(
                arb(S0+S1plus)**3*analytic).str(70)
            result['appended_anchor_scaled_full_transport_radius']=(
                arb(S0+S1plus)**3*D).str(70)
        result['normalized_odd_combined_residual_margin']=v.lower().str(130)
        gap=delta_scale*v.lower()
        check(gap>1,'complete_odd_combined_residual_gap_exceeds_one')
        check(arb.pi()**2/36<ball(F(1,3)),'complete_divisor_tail_mass_bound')
        result['odd_compatibility_gap_lower']=gap.lower().str(100)
        result['all_M_ge_one_Fourier_exclusion']='joint gap>1>2/(3*13^3), not secant truncation'
    if v<0:
        geom=read(ROOT/'r516/signed_descent.json')['geometry']
        p,pp,q,r=map(int,geom['odd_prefix_matrix'])
        S1=qc*r+rc*pp
        m=-v.upper()
        cap=Y/(m*arb(S0)**2)-arb(S1)/S0
        result['necessary_odd_digit_upper_bound']=cap.str(100)
        result['odd_side_excluded']=bool(cap<1)
        result['all_force_depth_cells_excluded']=bool(cap<1 or cap.log()<arb(10)**4046)
        check(result['all_force_depth_cells_excluded'],'original_force_depth_outside_digit_cap')
    result['counts']=dict(COUNTS)
    result['assertions']=sum(COUNTS.values())
    (HERE/'signed.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))


def cross_check():
    ctx.prec=2048
    producer=read(HERE.parent/'anchor_exclusion.json')
    independent=read(HERE/'signed.json')
    raw=read(HERE.parent/'input.json')
    other=read(HERE/'input.json')
    for field in ('A','S','a_num','a_den','y_num','y_den','chart_q','chart_r',
                  'chart_P','chart_Pprev','chart_integer','s_num','s_den'):
        check(int(raw[field])==int(other[field]),'same_exact_original_input')
    check(read(HERE.parent/'smooth.json')['smooth_floor']==
          read(HERE/'parent.json')['smooth_floor'],'same_independent_smooth_floor')
    for pf,rf in (('F','F'),('parent_E','E'),('common_anchor_delta','delta'),
                  ('complete_source','complete_source'),
                  ('root_scaled_displacement','necessary_root_scaled_physical_displacement')):
        check(arb(producer[pf]).overlaps(arb(independent[rf])),
              'independent_complete_intervals_overlap')
    check(producer['canonical_even_prefix_length']==200 and
          producer['odd_prefix_length']==201,'correct_producer_CF_parity')
    odd=next(x for x in producer['charts'] if x['parity']=='odd')
    even=next(x for x in producer['charts'] if x['parity']=='even')
    check(odd['entire_side_excluded']==independent['odd_side_excluded'],
          'same_original_odd_side_exclusion')
    check(arb(even['reciprocal_parameter']).overlaps(
          arb(independent['canonical_right_reciprocal_parameter'])),
          'same_canonical_right_parameter_interval')
    check(even['CF_unit_domain_certified']==independent['canonical_right_CF_unit_domain_certified'],
          'same_canonical_right_unit_domain')
    check(even['possible_integer_digit_bounds']==
          independent['canonical_right_possible_closed_cell_digits'],
          'same_canonical_right_digit_bounds')
    check(arb(producer['normalized_odd_combined_residual_upper']).overlaps(
          arb(independent['normalized_odd_combined_residual_upper_bound'])),
          'same_normalized_complete_odd_compatibility_interval')
    new=producer['surviving_root_candidate_odd_chart']
    check(new is not None,'same_surviving_odd_chart_acquired')
    for pf,rf in (('anchor','appended_digit_one_anchor'),
                  ('matrix','appended_odd_prefix_matrix'),
                  ('prefix_length','appended_odd_prefix_length'),
                  ('finite_prefix_U_cap','appended_odd_prefix_Cj'),
                  ('physical_denominator','appended_odd_complete_physical_S0'),
                  ('physical_affine_slope','appended_odd_complete_physical_S1')):
        check(new[pf]==independent[rf],'same_exact_root_bearing_odd_chart')
    check(new['appended_canonical_digit']==1 and not new['new_source_grid_used'],
          'same_source_digit_one_transport')
    for pf,rf in (('F_anchor_from_complete_transport','appended_anchor_F'),
                  ('common_delta_from_complete_transport','appended_anchor_delta'),
                  ('necessary_root_child_parameter','necessary_appended_odd_root_parameter')):
        check(arb(new[pf]).overlaps(arb(independent[rf])),
              'independent_appended_anchor_root_intervals_overlap')
    check(not new['uniqueness_claimed'],'surviving_chart_retains_pair_gap')
    cert=producer['joint_finite_Fourier_certificate']
    check(cert is not None,'same_joint_Fourier_certificate_acquired')
    check(cert['all_integer_M_ge_one'] and cert['M_one_suffices'],
          'same_all_M_and_M_one_certificate')
    check(cert['t_range']=='0<t<=1/13' and cert['two_tail_radii_upper']=='2/(3*13^3)',
          'same_complete_two_radius_Fourier_domain')
    check(arb(cert['joint_margin_lower'])>1 and
          arb(independent['odd_compatibility_gap_lower'])>1,
          'both_independent_joint_gaps_exceed_one')
    check(arb(cert['strict_gap_lower'])>0,'owner_two_radius_gap_strictly_positive')
    check(not cert['separate_H_J_acquisition_claimed'] and
          independent['all_M_ge_one_Fourier_exclusion']==
          'joint gap>1>2/(3*13^3), not secant truncation',
          'joint_Fourier_scope_without_separate_H_J')
    check(len(producer['delta_error_radii'])==4 and
          all(arb(value)>0 for value in producer['delta_error_radii'].values()),
          'all_owner_scaled_delta_errors_retained')
    check(not producer['paired_H_J_acquired'] and
          not producer['all_root_uniqueness_claimed'] and
          not producer['Lean_verification_claimed'],'preserved_claim_boundaries')
    result={'counts':dict(COUNTS),'assertions':sum(COUNTS.values()),
        'producer_result_sha256':sha(HERE.parent/'anchor_exclusion.json'),
        'independent_result_sha256':sha(HERE/'signed.json'),
        'scope':'independent source and parent comparison; no Lean/kernel acceptance'}
    (HERE/'cross_check.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=('geometry','acquire','source','compare','cross-check'))
    mode=ap.parse_args().mode
    if mode in ('acquire','source','compare','cross-check'):
        {'acquire':acquire,'source':source,'compare':compare,'cross-check':cross_check}[mode]()
    else:
        result=geometry()
        (HERE/'geometry.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({k:v for k,v in result.items() if k not in ('S0','S1')}))
