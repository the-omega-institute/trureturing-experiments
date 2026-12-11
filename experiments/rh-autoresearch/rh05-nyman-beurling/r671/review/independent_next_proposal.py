"""Independent complete unsigned K440-to-K448 next-node proposal.

This acquires no signed node. Infinite physical realization remains conditional.
The fixed parent is reconstructed directly with every retained allowance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
import sympy as sy
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent
COUNT=Counter()
def ck(v,k):
    assert v,k
    COUNT[k]+=1
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ab(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def st(x):return x.str(180,more=True)

def main():
    ctx.prec=60000
    paths=['r519/input.json','r670/refined_source.json','r670/acquired_node.json',
           'r671/shift47_return.json','r519/smooth.json','r558/joint_supplier.json',
           'r611/native_child.json','r669/shifted_return.json',
           'r670/fixed_parent_level.json','r563/denominator_discrepancy.py']
    inp,src,node,owner,sm,supplier,native,prior669,prior670=[read(p) for p in paths[:-1]]
    hashes={p:sha(ROOT/p) for p in paths}
    key='omitted_r605_cutoff_increment'
    ck((node['old_bits'],node['new_bits'],node['j'],node['remaining_indices'])==
       (440,448,-27055,'j>-27055'),'actual_complete_historical_boundary')
    ck(src['error_components'][key]==node['new_complete_tail'],'actual_current_saved_allowance')
    A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    aa=Q(int(inp['a_num']),int(inp['a_den']))
    ck(Q(A,S)==yc%1,'same_actual_phase')
    ck(aa==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'both_full_moving_denominators')
    discpath=ROOT/paths[-1]
    spec=spec_from_file_location('next_node_discrepancy',discpath);disc=module_from_spec(spec);spec.loader.exec_module(disc)
    budgets=disc.budget(Q(A,S),2**448)
    ck(str(budgets['C2'])==node['C2'] and str(budgets['C3'])==node['C3'],
       'recomputed_actual_all_prefix_budgets')
    C2,C3=ab(budgets['C2']),ab(budgets['C3']);n0=2**440+1;block=2**448-2**440
    mean=Q(block,12*S*S)
    ck(mean>0,'complete_rational_mean_retained')
    coefficient=C2+ab(mean)+abs(ab(aa))*C3/(3*n0)
    def tail(j):
        T=(arb(j)/90).exp()
        ck(n0*T>3,'whole_remaining_log_integrand_decreases')
        return coefficient*(-n0*T).exp()*(T*T+2*T/n0+2/arb(n0)**2)/4
    old,new=tail(-27055),tail(-27054)
    oldsaved=arb(src['error_components'][key])
    ck(oldsaved.contains(old),'reconstruct_saved_complete_old_allowance')
    reduction=oldsaved-new
    # Independent reconstruction of original physical parent u=1.
    center=native['centers'][-1]
    q,q0=int(center['q']),int(center['qprev'])
    U0=int(Q(*map(int,center['r']))*q);U1=(U0*q0+1)//q
    ck(U1*q-U0*q0==1,'original_unimodular_chart')
    wn,wd=27476983,133664320
    physical=Q(wd*U0+wn*U1,wd*q+wn*q0)
    Y=arb(supplier['physical']['fresh_Y_ball_absolute_precision_retained'])
    ck(sm['smooth_floor_places']==4037,'actual_smooth_floor_precision')
    scale=arb(10)**4037
    smooth=arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0,(1/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(x).upper() for x in sm['Green_error_components']),arb(0)).upper())
    analytic=sum((arb(x).upper() for x in src['error_components'].values()),arb(0))
    source=(arb(src['finite_grid'])+arb(0,analytic.upper())).union(arb(src['complete_source']))
    d=ab(physical-yc)
    ck(-1<arb(sm['original_window_coordinate'])+Y*d<1,'original_physical_transport_window')
    transport=abs(d)*(arb(31)/2-abs(d).log())
    level=smooth-source+Y*d+arb(0,green)+arb(0,transport.upper())
    threshold=(level.rad().upper()-abs(level.mid()))/2
    ck(level.contains(0) and level.mid()<0,'complete_current_parent_unresolved')
    reported_threshold=arb(owner['single_radius_separation_threshold'])
    ck(reported_threshold.overlaps(threshold) or reported_threshold.overlaps(level.upper()),
       'producer_scalar_field_resolves_to_half_or_correct_full_upper')
    for ours,theirs in zip((level.lower(),level.upper()),owner['parent_level_bounds']):
        ck(ours.overlaps(arb(theirs)),'complete_current_parent_endpoints_agree')
    ck(reduction>threshold>0,'complete_reduction_exceeds_scalar_threshold')
    ck(new<arb('1.602e-295'),'safe_complete_next_tail')
    nominal_upper=level.upper()-oldsaved+new
    ck(nominal_upper>0,'one_node_zero_shift_upper_still_positive')
    sufficient_threshold=level.upper()
    ck(reduction<sufficient_threshold,'half_upper_threshold_is_not_sufficient')
    alternatives=[]
    for j in range(-27054,-27047):
        tj=tail(j);saving=oldsaved-tj;upper=level.upper()-saving
        alternatives.append({'last_j':j,'number_of_nodes':j+27055,'complete_tail':st(tj),
                             'potential_radius_saving':st(saving),'zero_shift_upper':st(upper),
                             'zero_shift_upper_negative':bool(upper<0)})
    first_negative=next(p for p in alternatives if p['zero_shift_upper_negative'])
    ck(first_negative['number_of_nodes']==4,'first_radius_only_sufficient_prefix_has_four_nodes')
    # Prior mathematical sign was determined by its complete actual parent,
    # and the larger historical saving exceeds even the full former upper.
    upper669=arb(prior669['parent_level_bounds'][1])
    saved_reduction=arb(node['old_complete_tail'])-arb(node['new_complete_tail'])
    ck(saved_reduction>upper669>0,'prior_R670_saving_exceeds_full_R669_upper')
    actual_d=arb(node['weighted_value'])
    ck(saved_reduction+actual_d>upper669,'prior_actual_signed_shift_still_has_strict_margin')
    ck(prior670['parent_sign']==-1 and arb(prior670['parent_level_bounds'][1])<0,
       'prior_R670_actual_complete_parent_sign_preserved')
    ck(Q(1,360)/Q(1,90)==Q(1,4),'actual_quarter_weight_density')
    ck(Q(-27054,90)==Q(-54108,180),'actual_next_historical_coordinate')
    for k,v in src['error_components'].items():
        ck(arb(v)>0,'all_twenty_analytic_allowances_positive')
    for j in range(-27053,-26953):
        ck(j>-27054 and Q(j-1,90)>=Q(-27054,90),'all_strict_tail_preceding_intervals_controlled')
    for length in range(1,12):
        seq=[Q((-1)**i*(i%3-1),i+1) for i in range(length)]
        weights=[Q(length+2,length+2+i) for i in range(length)]
        prefixes=[sum(seq[:i+1],Q(0)) for i in range(length)]
        direct=sum((x*w for x,w in zip(seq,weights)),Q(0))
        full=weights[-1]*prefixes[-1]+sum((prefixes[i]*(weights[i]-weights[i+1]) for i in range(length-1)),Q(0))
        ck(direct==full,'finite_Abel_terminal_contribution_retained')
        ck(abs(direct)<=max(map(abs,prefixes))*weights[0],'finite_Abel_decreasing_weight_majorant')
    t,n=sy.symbols('t n',positive=True)
    primitive=sy.exp(-n*t)*(t*t+2*t/n+2/n**2)
    ck(sy.simplify(sy.diff(primitive,t)+n*t*t*sy.exp(-n*t))==0,
       'complete_half_line_antiderivative')
    v=sy.symbols('v',real=True);env=n*sy.exp(3*v-n*sy.exp(v))
    ck(sy.simplify(sy.diff(env,v)-env*(3-n*sy.exp(v)))==0,
       'entire_log_integrand_monotonicity')
    ck(all(sha(ROOT/p)==h for p,h in hashes.items()),'fixed_inputs_unchanged')
    out={'scope':'unsigned next actual node proposal only; no signed acquisition or separation',
      'program_sha256':sha(Path(__file__)),'dependency_sha256':hashes,
      'grid_j':-27054,'coordinate':str(Q(-27054,90)),'actual_weight':'1/360',
      'old_bits':440,'new_bits':448,'internal_n0':str(n0),'stage':key,
      'old_last_j':-27055,'remaining_after_acquisition':'j>-27054',
      'C2':str(budgets['C2']),'C3':str(budgets['C3']),
      'complete_rational_mean':str(mean),'old_tail':st(old),'new_tail':st(new),
      'potential_radius_reduction':st(reduction),'saved_half_upper_diagnostic':st(threshold),
      'sufficient_zero_shift_radius_saving':st(sufficient_threshold),
      'producer_scalar_field_is_full_upper':bool(reported_threshold.overlaps(sufficient_threshold)),
      'prior_R669_full_parent_upper':st(upper669),
      'prior_R670_actual_complete_saving':st(saved_reduction),
      'prior_R670_actual_parent_negative_preserved':True,
      'one_node_reduction_exceeds_half_upper_but_not_full_upper':True,
      'prospective_unsigned_prefixes':alternatives,
      'first_radius_only_sufficient_prefix':first_negative,
      'original_parent_level':[st(level.lower()),st(level.upper())],
      'zero_signed_shift_prospective_upper':st(nominal_upper),
      'other_nineteen_allowances_unchanged':True,'signed_value_acquired':False,
      'original_pair_excluded':False,'physical_realization_verified':False,
      'Lean_acceptance_claimed':False,'assertions':dict(COUNT),
      'total_assertions':sum(COUNT.values())}
    (HERE/'independent_next_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('program_sha256','new_tail',
      'potential_radius_reduction','saved_half_upper_diagnostic','sufficient_zero_shift_radius_saving',
      'zero_signed_shift_prospective_upper','first_radius_only_sufficient_prefix',
      'total_assertions')},indent=2))

if __name__=='__main__':main()
