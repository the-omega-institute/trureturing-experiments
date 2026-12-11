"""Independent two signed K464-to-K472 nodes and complete original-parent test.

Only predecessor inputs are consumed. Literal infinite physical realization,
full reciprocity, mixed-grid quadrature and the same-two-root AC suppliers
remain premises. Finite checks are not Lean acceptance or root exclusion.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import math
import sys
import time
from flint import arb, ctx
import sympy as sy

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
CHECKS = Counter()
PIN = {
    'r519/input.json': 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
    'r672/refined_source.json': '653842186bb457a10b8d5704293dc287fc32f1e24e3c2eedb2bb92c10ad43668',
}

def ck(ok, label):
    assert ok, label
    CHECKS[label] += 1

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def aa(q):
    q = F(q)
    return arb(q.numerator)/q.denominator
def st(x, digits=180): return x.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def tight(x):
    mid = x.mid().str(1100, radius=False, more=True)
    need = x.rad()+abs(x.mid()-arb(mid))
    radius = (need.upper()+arb('1e-700')).str(100, radius=False, more=True)
    out = '['+mid+' +/- '+radius+']'
    ck(arb(out).contains(x), 'full_ball_outward_serialization')
    return out
def bern(q, order):
    x = q-math.floor(q)
    return x*x-x+F(1, 6) if order == 2 else x**3-F(3, 2)*x*x+x/2

def small_controls(jet, prefix):
    ctx.prec = 2048
    for den in range(5, 14):
        for num in (1, den//2, den-1):
            if math.gcd(num, den) != 1:
                continue
            phase = F(num, den)
            old, new = max(1, den//4), den-1
            c2, c3 = prefix.budget(phase, new)
            mean = F(new-old, 12*den*den)
            for coefficient in (F(-1), F(-1, 7)):
                a = aa(coefficient)
                ev = {n:jet.Evaluator(n+1, num, den) for n in (old, new)}
                for k in (1, 2, 3):
                    t = arb(k)/2
                    direct = sum(((-n*t).exp()*aa(n*bern(n*phase, 2)
                        -coefficient*bern(n*phase, 3)/3)
                        for n in range(old+1, new+1)), arb(0))*t**3/720
                    nested = (jet.extract(ev[new].nested(t), a)
                        -jet.extract(ev[old].nested(t), a))*t**3/720
                    ck(nested.overlaps(direct), 'small_nested_jet_matches_literal_B2_B3_difference')
                n0 = old+1
                T = arb(8)/3
                envelope = (aa(c2)+aa(mean)+abs(a)*aa(c3)/(3*n0)) * \
                    (-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)/4
                partial = arb(0)
                for k in range(9, 17):
                    t = (arb(k)/3).exp()
                    direct = sum(((-n*t).exp()*aa(n*bern(n*phase, 2)
                        -coefficient*bern(n*phase, 3)/3)
                        for n in range(old+1, new+1)), arb(0))*t**3/24
                    partial += abs(direct)
                ck(n0*T>3 and partial<envelope, 'small_complete_quarter_density_tail_controls')
    t,n = sy.symbols('t n', positive=True)
    kernel = sy.exp(-n*t)*(t*t+2*t/n+2/n**2)
    ck(sy.simplify(sy.diff(kernel,t)+n*t*t*sy.exp(-n*t)) == 0,
       'exact_complete_integral_antiderivative')

def main():
    started = time.perf_counter()
    jet = load('r674_independent_nested', 'r501/flattened_laplace.py')
    prefix = load('r674_independent_prefix', 'r632/review/independent_source.py')
    small_controls(jet, prefix)
    ctx.prec = 8192
    paths = ('r519/input.json', 'r672/refined_source.json', 'r651/refined_source.json',
        'r519/smooth.json', 'r558/joint_supplier.json', 'r611/native_child.json',
        'r664/twenty_eight_integral_return.json', 'r673/shift48_return.json',
        'r632/review/independent_source.py', 'r501/flattened_laplace.py')
    before = {p:sha(ROOT/p) for p in paths}
    for p,h in PIN.items(): ck(before[p]==h, 'pinned_original_input')
    inp, old, origin = map(read, paths[:3])
    key = 'omitted_r611_cutoff_increment'
    stage = origin['stages'][key]
    ck((stage['old_bits'], stage['new_bits'], stage['last_j'], stage['remaining_indices']) ==
        (464,472,-28605,'j>-28605'), 'literal_current_historical_boundary')
    ck(old['error_components'][key] == origin['error_components'][key], 'same_actual_inherited_allowance')
    ck((old['K_bits'],old['B_bits'],old['h'],old['strip_half_width']) ==
        (496,512,'1/360','3*pi/8'), 'complete_source_geometry_retained')
    ck(old['full_infinite_source_tail_retained'] and not old['old_coarse_complete_source_unioned_into_fine'],
        'literal_source_not_obsolete_coarse_surrogate')
    A,S = int(inp['A']),int(inp['S'])
    y = F(int(inp['y_num']),int(inp['y_den']))
    aq = F(int(inp['a_num']),int(inp['a_den']))
    ck(F(A,S)==y%1, 'literal_original_phase')
    ck(aq == -2*(1/(y+F(1,1000))+1/(y+F(2,2001))), 'both_full_moving_physical_denominators')
    c2,c3 = prefix.budget(F(A,S),2**472)
    ck(str(c2)==stage['C2'] and str(c3)==stage['C3'], 'independently_recomputed_exact_all_prefix_budgets')
    n0 = 2**464+1
    mean = F(2**472-2**464,12*S*S)
    ck(mean>0, 'complete_positive_rational_mean_retained')
    a = aa(aq)
    coefficient = aa(c2)+aa(mean)+abs(a)*aa(c3)/(3*n0)
    def tail(j):
        T = aa(F(j,90)).exp()
        ck(n0*T>3, 'entire_strict_halfline_monotone_domain')
        return coefficient*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)/4
    oldtail,newtail = tail(-28605),tail(-28603)
    ck(arb(old['error_components'][key]).contains(oldtail), 'complete_old_tail_reproduced')
    ck(newtail < arb('3.41090998335400e-295'), 'complete_new_tail_outward_bound')
    js=[-28604,-28603]
    evlo,evhi = jet.Evaluator(2**464+1,A,S),jet.Evaluator(2**472+1,A,S)
    nodes=[]
    correction=arb(0)
    for j in js:
        T=aa(F(j,90)).exp()
        node=(jet.extract(evhi.nested(T),a)-jet.extract(evlo.nested(T),a))*T**3/720
        ck(node.is_finite() and node.rad()<arb('1e-1000'), 'actual_signed_nested_finite_node')
        ck(F(j,90)==F(4*j,360) and F(1,360)/F(1,90)==F(1,4), 'literal_coordinate_and_quarter_density_weight')
        correction+=node
        nodes.append({'j':j,'coordinate':str(F(j,90)),'weight':'1/360','weighted_value':tight(node)})
    ck(abs(correction)+newtail<oldtail, 'actual_nodes_and_complete_remaining_tail_inside_old_allowance')
    encoded_correction=tight(correction)
    errors=dict(old['error_components'])
    errors[key]=st(newtail)
    ck(arb(errors[key]).contains(newtail), 'new_complete_allowance_serialization')
    for k,v in errors.items():
        ck(arb(v)>0, 'every_analytic_allowance_positive')
        if k!=key:ck(v==old['error_components'][k], 'other_nineteen_strings_byte_exact')
    ck(len(errors)==20 and errors['source']==old['error_components']['source'], 'all_twenty_and_K496_B512_source_tail_retained')

    ctx.prec=60000
    finite_live=arb(old['finite_grid'])+arb(encoded_correction)
    finite_string=tight(finite_live)
    finite=arb(finite_string)
    ck(finite.rad()>=arb(old['finite_grid']).rad(), 'entire_inherited_serialized_finite_radius_retained')
    ck('baseline_reverse_conversion_allowance' in old['reconstructed_R630_parts'] and
        arb(old['reverse_conversion_explicit_radius'])>0, 'actual_reverse_conversion_uncertainty_retained')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    raw_source=finite+arb(0,analytic.upper())
    source_string=tight(raw_source)
    source=raw_source.union(arb(source_string))
    ck(arb(old['complete_source']).contains(source), 'complete_new_source_nested_in_actual_previous_source')
    sm,phy,native,barrier,prev=map(read,paths[3:8])
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(F(*map(int,cc['r']))*q);U1=(U0*q0+1)//q
    ck(U1*q-U0*q0==1, 'original_unimodular_chart')
    B=5*q+q0;H=F(34*q+7*q0,B)
    D13,P13=2768313*q+569074*q0,2768313*U0+569074*U1
    D48,P48=133664320*q+27476983*q0,133664320*U0+27476983*U1
    D,p=D48+D13,P48+P13
    parent=F(p,D);nw=F(28046057,136432633)
    ck(parent==(U0+U1*nw)/(q+q0*nw), 'literal_original_X_not_native_w')
    ck(p*D48%D==1 and P48*D13-P13*D48==-1, 'negative_chart_and_full_parent_modular_inverse')
    ck(len(str(D))==1464 and len(str(((1000*parent+1)/(2001*parent+2)).denominator))==4098,
        'both_complete_physical_denominator_sizes')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037, 'unchanged_absolute_smooth_floor_precision')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    def level(x,supplier=source):
        dx=aa(x-y)
        ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1, 'same_fixed_T0_physical_transport_window')
        transport=abs(dx)*(arb(31)/2-abs(dx).log())
        return smooth-supplier+Y*dx+arb(0,green)+arb(0,transport.upper())
    value=level(parent)
    oldanalytic=sum((arb(v).upper() for v in old['error_components'].values()),arb(0))
    oldsource=(arb(old['finite_grid'])+arb(0,oldanalytic.upper())).union(arb(old['complete_source']))
    oldvalue=level(parent,oldsource)
    ck(oldvalue.contains(0), 'actual_predecessor_parent_contains_zero')
    ck(oldvalue.contains(value), 'actual_complete_parent_enclosure_nested')
    c=1-(2*arb.pi()).log()+arb.const_euler()
    delta=5*arb(D)/Y
    up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp=-2*arb(D).log()+c+arb(2).log()+delta+1
    ck(delta<arb(1)/4 and up+kp>1, 'full_parent_straddle_domain')
    window=up+(2*arb(D)).log()-(up+kp).log()
    signed=bool(value>0 or value<0)
    magnitude=-(abs(value)/2).log() if signed else None
    straddle=bool(signed and magnitude<window)
    alpha=F(5*U0+U1,B);fa=level(alpha);Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    aA,bA=1432818+3720595*H,29675+77057*H
    inverse=lambda t:(77057-aa(bA)*t)/(aa(aA)*t-3720595)
    vl,vu=inverse(thi),inverse(tlo)
    ck(0<tlo<thi and aa(aA)*tlo-3720595>0 and aa(aA)*thi-3720595>0,
        'same_original_t_inverse_no_pole')
    ck(arb('.02548165855415')<vl<vu<arb('81.218411690004'), 'same_original_root_band_inside_predecessor_rectangle')
    lam0=arb(B)*(Y-2-arb(B).log())
    ck(aa(aA*F('.02548165855415')+bA)*lam0>2**49, 'actual_supplier_negative_monotonicity_between_same_roots')
    for i in range(1,12):
        eps=F(i,100)
        for sgn in (-1,1):
            v=1+sgn*eps
            x=F(P48*v+P13,D48*v+D13)
            displacement=D*D*(x-parent)
            ck(displacement==-sgn*eps/(1+F(D48,D)*sgn*eps), 'literal_negative_physical_parent_displacement')
            ck(F(D48,D)+1/displacement==-1/(sgn*eps), 'full_negative_parent_phase_identity')
    physical=lambda v:F(P48*v+P13,D48*v+D13)
    for i in range(1,12):
        l,u=F(i,10),F(i+2,10)
        gap=physical(l)-physical(u)
        ck(gap>0 and u-l==gap*(D48*l+D13)*(D48*u+D13), 'complete_same_original_physical_gap')
        N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(F(1,2)<=N*gap<1, 'literal_N_ceil_of_original_physical_gap')
        ck(1/(4*N*(u-l))==1/(4*N*gap*(D48*l+D13)*(D48*u+D13)), 'literal_N_tail_retains_both_full_denominators')
    ck(arb(barrier['necessary_gap_log_lower'])>arb('3.57218044054884e4094'), 'stronger_inherited_original_gap_barrier_retained')
    side=1 if vl>1 else -1 if vu<1 else 0
    if side == -1:
        next_lower,next_upper=vl/(1-vl),vu/(1-vu)
    elif side == 1:
        next_lower,next_upper=1/(vu-1),1/(vl-1)
    else:
        next_lower=next_upper=arb(0)
    D49,P49=D48+D13,P48+P13
    a49,b49=1462493+3797652*H,29675+77057*H
    ck(P49*D13-P13*D49==-1, 'next_shift49_negative_physical_orientation')
    ck(3797652*b49-77057*a49==-1, 'next_shift49_exact_t_derivative')
    for z in (F(1,44),F(1,5),F(1),F(2),F(10),F(100)):
        old_coordinate=z/(1+z)
        ck(physical(old_coordinate)==F(P49*z+P13,D49*z+D13), 'next_shift49_exact_same_physical_chart')
        ck((3720595*old_coordinate+77057)/(aA*old_coordinate+bA)==
           (3797652*z+77057)/(a49*z+b49), 'next_shift49_exact_same_supplier_argument')
    ck(all(sha(ROOT/p)==h for p,h in before.items()), 'all_predecessor_inputs_unchanged')
    out={'scope':'independent two signed finite nodes and all-uncertainty conditional physical test; infinite bridge remains unproved',
        'program_sha256':sha(Path(__file__)), 'dependency_sha256':before,
        'owner_r674_outputs_read':False,'node_arithmetic_bits':8192,'parent_arithmetic_bits':60000,
        'key':key,'grid_js':js,'nodes':nodes,'weight':'1/360','old_bits':464,'new_bits':472,
        'internal_n0':str(n0),'C2':str(c2),'C3':str(c3),'rational_mean':str(mean),
        'correction':encoded_correction,'old_tail':st(oldtail),'new_tail':st(newtail),
        'remaining_historical_indices':'j>-28603','error_components':errors,
        'finite_grid':finite_string,'serialized_finite_radius':st(finite.rad()),
        'analytic_radius':st(analytic),'complete_source':source_string,
        'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius'],
        'parent_return_v':'1','parent_native_w':str(nw),'physical_denominator_digits':len(str(D)),
        'original_H_denominator_digits':len(str(((1000*parent+1)/(2001*parent+2)).denominator)),
        'old_parent_bounds':[st(oldvalue.lower()),st(oldvalue.upper())],
        'parent_level_bounds':[st(value.lower()),st(value.upper())],
        'parent_sign':1 if value>0 else -1 if value<0 else 0,'parent_contains_zero':value.contains(0),
        'parent_straddle_excluded':straddle,'parent_straddle_log_window_lower':st(window.lower()),
        'parent_straddle_log_magnitude_upper':st(magnitude.upper()) if magnitude is not None else None,
        'same_original_t_band':[st(tlo.lower()),st(thi.upper())],
        'same_original_v_band':[st(vl.lower()),st(vu.upper())],
        'same_original_side_of_parent':1 if vl>1 else -1 if vu<1 else 0,
        'next_shift49_root_band':[st(next_lower.lower()),st(next_upper.upper())],
        'next_shift49_A_affine':['1462493+3797652H','29675+77057H'],
        'necessary_gap_log_lower':barrier['necessary_gap_log_lower'],
        'all_twenty_allowances_retained':True,'other_nineteen_strings_byte_exact':True,
        'complete_K496_B512_source_retained':True,'both_original_equations_retained':True,
        'fixed_T0_changed':False,'literal_N_changed':False,'physical_realization_verified':False,
        'original_pair_excluded':False,'Lean_acceptance_claimed':False,'verified_metric_delta':0,
        'assertions':dict(CHECKS),'total_assertions':sum(CHECKS.values()),'seconds':time.perf_counter()-started}
    (HERE/'independent_two_difference.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('program_sha256','correction','new_tail','analytic_radius',
        'parent_level_bounds','same_original_v_band','parent_sign','parent_straddle_excluded','total_assertions','seconds')},indent=2))

if __name__=='__main__':main()
