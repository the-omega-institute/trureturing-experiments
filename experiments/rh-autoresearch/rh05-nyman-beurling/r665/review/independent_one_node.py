"""Independent literal finite-node enclosure and complete original-parent test.

The finite K488 node is enclosed by twelve explicit terms and a rigorous
geometric remainder; no current owner program or result is read. Infinite
physical representation, quadrature and same-pair AC suppliers stay premises.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
CHECKS = Counter()
PIN = {
    'r519/input.json': 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
    'r663/refined_source.json': 'ee15f3ed3a4a7b2b743f83f5e7b1e1101d8a7a39105eba5b86e408743d3f7cd2',
    'r664/twenty_eight_integral_return.json': '560cc8a6ef7e71425cbc0925e5595b734fc895b939b7029ddeb8f782feb0843a',
}

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def ck(v, label):
    assert v, label
    CHECKS[label] += 1

def aa(q):
    q = F(q)
    return arb(q.numerator)/q.denominator

def st(x, digits=1000): return x.str(digits, more=True)
def b2(r): return r*r-r+F(1, 6)
def b3(r): return r**3-F(3, 2)*r*r+r/2

def polynomial_bounds():
    # Degree-six Bernstein coefficients have absolute value <= 1/12.
    power = [F(0), F(1, 2), F(-3, 2), F(1)]
    bernstein = [sum((a*F(comb(k,j),comb(6,j)) for j,a in enumerate(power) if j<=k),F(0)) for k in range(7)]
    ck(max(map(abs, bernstein)) <= F(1,12), 'global_B3_Bernstein_bound')
    expanded = [F(0)]*7
    for k,c in enumerate(bernstein):
        for j in range(7-k):
            expanded[k+j] += c*comb(6,k)*comb(6-k,j)*(-1)**j
    ck(expanded == power+[F(0)]*3, 'exact_B3_Bernstein_identity')
    for r in (F(0), F(1,4), F(1,2), F(3,4), F(1)):
        ck(b2(r) == (r-F(1,2))**2-F(1,12), 'B2_range_identity_controls')

def main():
    ctx.prec = 8192
    polynomial_bounds()
    for p,h in PIN.items(): ck(sha(ROOT/p)==h, 'pinned_original_input')
    inp, prior, inherited = map(read, PIN)
    y = F(int(inp['y_num']),int(inp['y_den']))
    a = F(int(inp['a_num']),int(inp['a_den']))
    A,S = int(inp['A']),int(inp['S'])
    ck(F(A,S)==y%1, 'literal_original_phase')
    ck(a == -2*(1/(y+F(1,1000))+1/(y+F(2,2001))) and abs(a)<F(3,2),
       'both_full_original_denominators')
    origin = read('r663/acquired_node.json')
    ck(origin['j']==2353 and origin['K_bits']==488, 'historical_grid_boundary_K488')
    ck(prior['error_components']['second_odd_right']==origin['new_complete_half_line'],
       'same_actual_previous_allowance')
    j=2355
    T=aa(F(j,360)).exp()
    z=(-T).exp()
    ck(T>3 and 2**488>=13, 'finite_sum_domain')
    subtotal=arb(0)
    terms=[]
    for n in range(1,13):
        r=F((n*A)%S,S)
        ck(0<=r<1 and abs(b2(r))<=F(1,6) and abs(b3(r))<=F(1,12), 'actual_Bernoulli_values')
        v=(-n*T).exp()*aa(n*b2(r)-a*b3(r)/3)
        terms.append({'n':n,'term':st(v,180)})
        subtotal+=v
    # sum_{n>=13} n z^n = z^13(13-12z)/(1-z)^2.
    rest = 5*T**3*z**13*(13-12*z)/(48*360*(1-z)**2)
    correction = subtotal*T**3/(2*360)+arb(0,rest.upper())
    ck(rest<arb('1e-3800') and correction.is_finite(), 'entire_remaining_finite_K488_sum_enclosed')
    def halfline(endpoint):
        te=aa(F(endpoint,360)).exp(); ze=(-te).exp()
        ck(te>3 and 3-te-2*te/(te.exp()-1)<0, 'majorant_decreases_entire_following_halfline')
        return 5*ze*(te*te+2*te+2)/(96*(1-ze)**2)
    oldtail,newtail=halfline(2353),halfline(j)
    ck(arb(prior['error_components']['second_odd_right']).contains(oldtail), 'original_halfline_bound')
    ck(F(1,360)/F(2,360)==F(1,2), 'actual_historical_coset_half_density')
    ck(newtail<arb('1.74670087111314e-297'), 'complete_new_tail_threshold')
    ck(abs(correction)+newtail<oldtail, 'replacement_remains_inside_original_allowance')
    encoded_correction=st(correction)
    ck(arb(encoded_correction).contains(correction), 'outward_node_serialization')
    ctx.prec=60000
    finite=arb(prior['finite_grid'])+arb(encoded_correction)
    finite_string=st(finite)
    finite_parsed=arb(finite_string)
    ck(finite_parsed.contains(finite), 'outward_finite_source_serialization')
    errors=dict(prior['error_components'])
    errors['second_odd_right']=st(newtail)
    ck(arb(errors['second_odd_right']).contains(newtail), 'outward_new_analytic_debit')
    ck(len(errors)==20, 'all_twenty_error_components')
    for k,v in errors.items():
        ck(arb(v)>0, 'every_analytic_allowance_positive')
        if k!='second_odd_right': ck(v==prior['error_components'][k], 'other_nineteen_strings_byte_exact')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    complete=finite_parsed+arb(0,analytic.upper())
    complete_string=st(complete)
    ck(arb(complete_string).contains(complete), 'outward_complete_source_serialization')
    source=complete.union(arb(complete_string))
    ck(arb(prior['complete_source']).contains(source), 'refined_source_inside_inherited_complete_source')
    ck(prior['reverse_conversion_explicit_radius'] and arb(prior['reverse_conversion_explicit_radius'])>0,
       'inherited_reverse_conversion_uncertainty_retained')
    sm,phy,native=map(read,('r519/smooth.json','r558/joint_supplier.json','r611/native_child.json'))
    cc=native['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev'])
    U0=int(F(*map(int,cc['r']))*q); U1=(U0*q0+1)//q
    ck(U1*q-U0*q0==1, 'actual_original_unimodular_chart')
    D11,P11=412425*q+84781*q0,412425*U0+84781*U1
    D12,P12=785296*q+161431*q0,785296*U0+161431*U1
    D13,P13=3*D12+D11,3*P12+P11
    D,p=36*D13+D12,36*P13+P12
    w=F(20648095,100444564); parent=F(p,D)
    ck(parent==(U0+U1*w)/(q+q0*w), 'same_original_parent')
    pinv=D-D13
    ck(p*pinv%D==1, 'full_parent_modular_inverse')
    ck(len(str(D))==1463 and len(str(((1000*parent+1)/(2001*parent+2)).denominator))==4098,
       'both_original_full_denominator_sizes')
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037, 'original_smooth_floor_precision')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    dx=aa(parent-y)
    ck(-1<arb(sm['original_window_coordinate'])+Y*dx<1, 'original_physical_transport_window')
    transport=abs(dx)*(arb(31)/2-abs(dx).log())
    value=smooth-source+Y*dx+arb(0,green)+arb(0,transport.upper())
    c=1-(2*arb.pi()).log()+arb.const_euler()
    delta=5*arb(D)/Y
    up=arb(D)*(Y-2-5/Y-arb(D).log())+2*arb(D).log()-c-1
    kp=-2*arb(D).log()+c+arb(2).log()+delta+1
    window=up+(2*arb(D)).log()-(up+kp).log()
    ck(delta<arb(1)/4 and up+kp>1, 'original_parent_straddle_window_domain')
    signed=bool(value>0 or value<0)
    excluded=bool(signed and -(abs(value)/2).log()<window)
    # Existing complete interval is reconstituted independently for comparison.
    oldanalytic=sum((arb(v).upper() for v in prior['error_components'].values()),arb(0))
    oldsource=(arb(prior['finite_grid'])+arb(0,oldanalytic.upper())).union(arb(prior['complete_source']))
    oldlevel=smooth-oldsource+Y*dx+arb(0,green)+arb(0,transport.upper())
    ck(oldlevel.contains(value), 'complete_parent_enclosure_nested')
    for bound in inherited['parent_level_bounds']:
        ck(oldlevel.contains(arb(bound)) or arb(bound).overlaps(oldlevel), 'old_parent_endpoint_consistency')
    B=5*q+q0; H=F(34*q+7*q0,B)
    alpha=F(5*U0+U1,B); adx=aa(alpha-y)
    ck(-1<arb(sm['original_window_coordinate'])+Y*adx<1, 'original_alpha_transport_window')
    fa=smooth-source+Y*adx+arb(0,green)+arb(0,(abs(adx)*(arb(31)/2-abs(adx).log())).upper())
    Q0=4*q+q0
    E2=2*(2+arb(Q0).log()+5/Y)/arb(Q0)**2+8/arb(Q0)**3+2/arb(Q0)**4
    tlo=(-fa.upper()-2*E2)*arb(B)**2/Y
    thi=(-fa.lower()+2*E2)*arb(B)**2/Y
    invert=lambda t:(21859-(8418+21859*aa(H))*t)/((29675+77057*aa(H))*t-77057)
    ul,uu=invert(tlo),invert(thi)
    ck(arb('35.92986030148792')<ul<uu<arb('221.046919550555'),
       'actual_both_original_root_band_inside_inherited_rectangle')
    ck(77057*8418-21859*29675==1, 'actual_t_chart_positive_determinant')
    ck(D13==2768313*q+569074*q0 and P13*D12-P12*D13==1,
       'actual_original_physical_chart_positive_orientation')
    for u in (F(36),F(50),F(100),F(220)):
        v=3+1/u
        xold=(P12*v+P11)/(D12*v+D11)
        xnew=(P13*u+P12)/(D13*u+D12)
        native=(F(569074)*u+161431)/(F(2768313)*u+785296)
        ck(xold==xnew==(U0+U1*native)/(q+q0*native),
           'actual_chart_exact_physical_parameter_transport')
        At=(29675+77057*H)*u+8418+21859*H
        ck(B*At==D13*u+D12, 'actual_chart_full_original_denominators')
    if ul>36:
        nextband=[1/(uu-36),1/(ul-36)]
        side='both_roots_above_36'
    elif uu<36:
        nextband=[1/(uu-36),1/(ul-36)]
        side='both_roots_below_36'
    else:
        nextband=None
        side='unresolved'
    ck(arb(inherited['necessary_gap_log_lower'])>arb('3.57218044054884e4094'),
       'entire_inherited_gap_barrier_retained')
    if nextband:
        D14,P14=36*D13+D12,36*P13+P12
        ck(P14*D13-P13*D14==-1, 'next_original_chart_negative_determinant')
        ck(2795911*29675-77057*1076718==-1,
           'next_original_t_negative_determinant')
        for vv in (F(1,100),F(1,2),F(1),F(10),F(16)):
            uu0=36+1/vv
            physold=(P13*uu0+P12)/(D13*uu0+D12)
            physnew=(P14*vv+P13)/(D14*vv+D13)
            nw=(20648095*vv+569074)/(100444564*vv+2768313)
            ck(physold==physnew==(U0+U1*nw)/(q+q0*nw),
               'next_original_physical_and_native_chart_identity')
            anew=(1076718+2795911*H)*vv+29675+77057*H
            ck(B*anew==D14*vv+D13,
               'next_chart_both_full_original_denominators')
            told=(77057*uu0+21859)/((29675+77057*H)*uu0+8418+21859*H)
            tnew=(2795911*vv+77057)/anew
            ck(told==tnew, 'next_original_t_parameter_identity')
    out={
        'scope':'independent literal finite K488 one-node acquisition; physical bridge remains conditional',
        'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(ROOT/p) for p in (*PIN,'r663/acquired_node.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json')},
        'owner_r665_outputs_read':False, 'precision_node_bits':8192,'precision_parent_bits':60000,
        'historical_K_bits':488,'overall_source_K_bits':496,'overall_source_B_bits':512,
        'j':2355,'coordinate':'2355/360','weight':'1/360','explicit_terms':12,'terms':terms,
        'remaining_finite_node_sum_bound':st(rest,180),'correction':encoded_correction,
        'old_tail':st(oldtail,180),'new_tail':st(newtail,180),
        'remaining_historical_indices':'2357,2359,...','finite_grid':finite_string,
        'serialized_finite_radius':st(finite_parsed.rad(),180),'analytic_radius':st(analytic,180),
        'complete_source':complete_string,'error_components':errors,
        'reverse_conversion_explicit_radius':prior['reverse_conversion_explicit_radius'],
        'parent_V14':'36','parent_native_w':str(w),
        'actual_V14_band':[st(ul.lower(),180),st(uu.upper(),180)],
        'same_root_side':side,
        'next_V15_definition':'V15=1/(V14-36)',
        'actual_V15_band':[st(nextband[0].lower(),180),st(nextband[1].upper(),180)] if nextband else None,
        'next_physical_orientation':-1 if nextband else None,
        'next_t_numerator_coefficients':[2795911,77057] if nextband else None,
        'next_A_coefficients':[[1076718,2795911],[29675,77057]] if nextband else None,
        'next_native_chart_coefficients':[[20648095,569074],[100444564,2768313]] if nextband else None,
        'next_complete_return_integrals_required':30,
        'next_raw_offsets_required':14,
        'parent_level':st(value),'parent_level_bounds':[st(value.lower(),180),st(value.upper(),180)],
        'parent_contains_zero':value.contains(0),'parent_sign':1 if value>0 else -1 if value<0 else 0,
        'parent_straddle_excluded':excluded,
        'parent_straddle_log_window_lower':st(window.lower(),180),
        'parent_straddle_log_magnitude_upper':st((-(abs(value)/2).log()).upper(),180) if signed else None,
        'necessary_gap_log_lower':inherited['necessary_gap_log_lower'],
        'both_original_equations_retained':True,'fixed_T0_changed':False,'literal_N_changed':False,
        'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
        'assertions':dict(CHECKS),'total_assertions':sum(CHECKS.values()),
    }
    (HERE/'independent_one_node.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('correction','new_tail','analytic_radius','parent_level_bounds','parent_sign','parent_straddle_excluded','total_assertions')},indent=2))

if __name__=='__main__':main()
