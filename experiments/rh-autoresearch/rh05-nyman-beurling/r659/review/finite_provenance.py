"""Trace inherited finite uncertainty to its actual retained source component."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >=(3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent;C=Counter()
def ck(v,k):
    assert v,k
    C[k]+=1
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(x):return x.str(180,more=True)
def main():
    ctx.prec=60000
    source,old,part,own=map(read,('r655/refined_source.json','r630/refined_source.json','r595/refined_source.json','r659/review/independent_joint.json'))
    ck(own['owner_r659_outputs_read'] is False,'sealed_independent_result')
    for n in (643,645):
        ck(read(f'r{n}/refined_source.json')['old_even_weight']=='1/2','both_retained_interlacing_halves')
    ck(part['K_bits']==424 and part['h']=='1/90','actual_historical_integrand_and_coordinates')
    ck([x['j'] for x in part['selected_nodes']]==list(range(-26400,-26300)),'same_exact_100_node_functional')
    ck(part['input_sha256']==source['input_sha256']==own['source']['input_sha256'],'same_original_input')
    ck(arb(source['reconstructed_R630_parts']['R595_correction']).contains(arb(old['reconstructed_parts']['R595_correction'])), 'current_outward_R595_component_contains_old_carrier')
    ck(arb(source['reconstructed_R630_parts']['R595_correction']).contains(arb(part['correction'])),'literal_R595_source_component')
    ck(Q(1,90)*Q(1,2)**2==Q(1,360),'current_node_weight')
    rows=[(k,arb(v).rad()/4) for k,v in source['reconstructed_R630_parts'].items()]
    dominant=max(rows,key=lambda kv:kv[1])
    ck(dominant[0]=='R595_correction','actual_largest_retained_R630_component')
    lo,hi=map(arb,own['consumer']['parent_level_bounds'])
    threshold=min(-lo,hi)/2
    ck(dominant[1]>threshold,'largest_component_crosses_necessary_best_case_threshold')
    ck(arb(source['reconstructed_R630_parts']['R596_correction']).rad()/4<arb('1e-790'),'precise_R596_must_stay_retained')
    out={'scope':'independent source-provenance and scalar necessary-condition audit; no new physical acquisition', 'program_sha256':sha(Path(__file__)), 'dependency_sha256':{p:sha(ROOT/p) for p in ('r655/refined_source.json','r630/refined_source.json','r595/refined_source.json','r595/refine_source.py','r643/refined_source.json','r645/refined_source.json','r659/review/independent_joint.json')},'dominant_component':dominant[0],'dominant_current_radius':st(dominant[1]),'next_R593_current_radius':st(dict(rows)['R593_correction']),'complete_scalar_threshold':st(threshold),'actual_integrand_K_bits':424,'first_j':-26400,'last_j':-26301,'step_j':1,'nodes':100,'coordinate_spacing':'1/90','current_weight':'1/360','component_substitution_required':True,'aggregate_subtraction_invalid':True,'separation_is_not_guaranteed':True,'owner_r659_outputs_read':False,'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'finite_provenance.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
