"""Trace finite uncertainty to a retained literal component; acquire no new nodes."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; C=Counter()
def ck(x,k):
    assert x,k
    C[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(v):return v.str(180,more=True)
def main():
    ctx.prec=60000
    src,par,rebuilt,orig=map(read,('r659/refined_source.json','r659/fixed_parent_level.json',
                                  'r655/refined_source.json','r595/refined_source.json'))
    ck(par['source_sha256']==sha(HERE/'refined_source.json'),'complete_current_parent_source')
    ck(src['input_sha256']==orig['input_sha256']==rebuilt['input_sha256'],'same_original_input')
    ck(orig['K_bits']==424 and orig['h']=='1/90','actual_historical_R595_integrand')
    ck([r['j'] for r in orig['selected_nodes']]==list(range(-26400,-26300)),
       'actual_100_node_historical_bank')
    for n in (643,645):
        ck(read(f'r{n}/refined_source.json')['old_even_weight']=='1/2','both_retained_interlacing_halvings')
    ck(Q(1,90)*Q(1,2)**2==Q(1,360),'actual_current_quarter_factor_and_weight')
    parts=rebuilt['reconstructed_R630_parts']
    ck(arb(parts['R595_correction']).contains(arb(orig['correction'])),
       'retained_R595_component_contains_actual_original_functional')
    ck(arb(parts['R596_correction']).rad()<arb('1e-790'), 'precise_R596_must_remain_precise')
    radii=sorted(((arb(v).rad().upper()/4,k) for k,v in parts.items()),reverse=True)
    ck(radii[0][1]=='R595_correction' and radii[1][1]=='R593_correction',
       'dominant_actual_component_provenance')
    threshold=arb(par['single_radius_separation_threshold'])
    e=radii[0][0]
    ck(e>threshold,'single_actual_component_can_cross_necessary_best_case_threshold')
    ck(radii[1][0]<threshold,'next_retained_component_alone_is_below_threshold')
    ck(all(arb(v)<threshold for v in src['error_components'].values()),
       'every_individual_analytic_debit_below_current_threshold')
    dependencies=('r659/refined_source.json','r659/fixed_parent_level.json',
        'r655/refined_source.json','r655/replace_component.py','r595/refined_source.json',
        'r595/refine_source.py','r630/refined_source.json','r643/refined_source.json','r645/refined_source.json')
    out={'scope':'finite-component precision proposal only; no reacquisition or sign certified',
        'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in dependencies},
        'replacement_component':'R595_correction','actual_integrand_K_bits':424,
        'first_j':-26400,'last_j':-26301,'step_j':1,'nodes':100,
        'coordinate_spacing':'1/90','original_weight':'1/90','current_weight':'1/360',
        'retained_component_factor':'1/4','interlacing_halving_rounds':[643,645],
        'current_component_radius':st(e),'single_radius_separation_threshold':st(threshold),
        'radius_above_threshold':st(e-threshold),
        'other_largest_retained_components':[[k,st(r)] for r,k in radii[1:5]],
        'rebuild_in_retained_expression_required':True,'aggregate_radius_subtraction_authorized':False,
        'precise_R596_retained':True,'all_twenty_analytic_strings_retained':src['error_components'],
        'overall_source_K_bits':496,'overall_source_B_bits':512,
        'reverse_conversion_radius_retained':True,'both_original_equations_retained':True,
        'literal_N_changed':False,'parent_separation_predicted':False,'signed_reacquisition_done':False,
        'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,
        'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'next_component_proposal.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('replacement_component','nodes','current_component_radius',
        'single_radius_separation_threshold','radius_above_threshold','other_largest_retained_components',
        'total_assertions')},indent=2))
if __name__=='__main__':main()
