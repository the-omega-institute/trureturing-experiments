"""Independent expression-tree substitution of one historical finite component.

Every other saved finite constituent and every current analytic debit is
retained. No subtraction of two uncertain aggregate carriers is used.
"""
from collections import Counter
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,sys
from flint import arb,ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
COUNT=Counter()
def read(p):return json.loads((ROOT/p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def st(v,n=900):return v.str(n,more=True)
def ck(p,label):
    assert p,label
    COUNT[label]+=1
def load(name,p):
    s=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(s)
    s.loader.exec_module(m)
    return m

def main():
    ctx.prec=60000
    acquisition=read('r655/review/independent_reacquisition.json')
    ck(acquisition['program_sha256']==sha(HERE/'independent_reacquire.py'),'independent_acquisition_bound')
    r630,latest=read('r630/refined_source.json'),read('r654/refined_source.json')
    saved=dict(r630['reconstructed_parts'])
    replacement=arb(acquisition['original_correction'])
    ck(arb(saved['R596_correction']).contains(replacement),'same_saved_component_contains_replacement')
    parts={k:arb(v) for k,v in saved.items()}
    parts['R596_correction']=replacement
    oldsum=sum((arb(v) for v in saved.values()),arb(0))
    newsum=sum(parts.values(),arb(0))
    previous_carrier=arb(r630['reconstructed_previous_finite_grid'])
    # Separately serialized constituent balls may be wider than the saved
    # aggregate. Retain their whole widths instead of deleting that surplus.
    ck(oldsum.contains(previous_carrier),'serialized_constituent_sum_contains_saved_aggregate')
    ck(oldsum.contains(newsum),'substitution_nests_in_original_component_sum')
    for k,v in saved.items():
        if k!='R596_correction':ck(parts[k].contains(arb(v)),'all_other_saved_components_retained')
    newsum+=arb(r630['correction'])
    ck(arb(r630['finite_grid']).contains(newsum),'r630_same_finite_functional_after_substitution')
    expr=[{'kind':'saved_components','source':'r630/refined_source.json','replaced':'R596_correction'},
          {'kind':'add','source':'r630/refined_source.json','field':'correction'}]
    chain=[]
    previous='r630/refined_source.json'
    for n in (632,634,636,638,640,641):
        path=f'r{n}/refined_source.json'
        data=read(path)
        ck(data.get('previous_source_sha256',data.get('old_source_sha256'))==sha(ROOT/previous),
           'literal_sequential_preinterlace_source_identity')
        newsum+=arb(data['correction'])
        ck(arb(data['finite_grid']).contains(newsum),'each_preinterlace_carrier_contains_rebuilt_expression')
        expr.append({'kind':'add','source':path,'field':'correction'})
        chain.append({'round':n,'radius':st(newsum.rad(),180)})
        previous=path
    current_weight=arb(1)
    for n in (643,645):
        path=f'r{n}/refined_source.json'
        data=read(path)
        ck(data['previous_source_sha256']==sha(ROOT/previous),'literal_interlace_source_identity')
        ck(data['old_even_weight']=='1/2','literal_old_even_half_weight')
        newsum=newsum/2+arb(data['odd_grid'])
        current_weight/=2
        ck(arb(data['finite_grid']).contains(newsum),'each_interlace_contains_same_source_expression')
        expr.append({'kind':'interlace','old_weight':'1/2','source':path,'new_field':'odd_grid'})
        chain.append({'round':n,'radius':st(newsum.rad(),180)})
        previous=path
    ck(current_weight==arb(1)/4,'same_R596_component_has_weight_one_quarter')
    for n in (647,648,650,651,653,654):
        path=f'r{n}/refined_source.json'
        data=read(path)
        ck(data['previous_source_sha256']==sha(ROOT/previous),'literal_postinterlace_source_identity')
        newsum+=arb(data['signed_added_block'])
        ck(arb(data['finite_grid']).contains(newsum),'each_postinterlace_carrier_contains_rebuilt_expression')
        expr.append({'kind':'add','source':path,'field':'signed_added_block'})
        chain.append({'round':n,'radius':st(newsum.rad(),180)})
        previous=path
    ck(len(latest['error_components'])==20,'all_twenty_current_analytic_debits')
    errors=dict(latest['error_components'])
    for key,value in errors.items():
        ck(arb(value)>0 and value==latest['error_components'][key],'all_analytic_debits_positive_and_byte_exact')
    finite_encoded=st(newsum)
    finite=arb(finite_encoded)
    ck(finite.contains(newsum),'fresh_finite_serialization_contains_rebuilt_expression')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    complete=finite+arb(0,analytic.upper())
    ck(arb(latest['complete_source']).contains(complete),'complete_source_nested_in_literal_previous_source')
    src={'input_sha256':latest['input_sha256'],'previous_source_sha256':sha(ROOT/'r654/refined_source.json'),
         'K_bits':488,'B_bits':504,'h':'1/360','strip_half_width':'3*pi/8',
         'finite_grid':finite_encoded,'raw_finite_radius':st(newsum.rad(),180),
         'serialized_finite_radius':st(finite.rad(),180),
         'error_components':errors,'analytic_radius':st(analytic,180),'complete_source':st(complete),
         'reverse_conversion_explicit_radius':latest['reverse_conversion_explicit_radius'],
         'full_infinite_source_tail_retained':True,'physical_realization_verified':False,
         'original_pair_excluded':False,'Lean_acceptance_claimed':False}
    consumer=load('ind655_physical','r653/review/independent_historical.py')
    consumer.COUNT=COUNT
    result=consumer.consume(src)
    paths=['r630/refined_source.json','r655/review/independent_reacquisition.json',
           'r653/review/independent_historical.py']
    paths += [e['source'] for e in expr if 'source' in e]
    out={'scope':'independent finite source reconstruction and conditional original physical consumer',
         'program_sha256':sha(Path(__file__)),
         'dependency_sha256':{p:sha(ROOT/p) for p in sorted(set(paths))},
         'expression':expr,'reconstruction_chain':chain,
         'saved_components_serialization_extra_radius':st(oldsum.rad()-previous_carrier.rad(),180),
         'saved_components_midpoint_difference':st(oldsum.mid()-previous_carrier.mid(),180),
         'other_r630_components_byte_exact':{k:v for k,v in saved.items() if k!='R596_correction'},
         'source':src,'consumer':result,'owner_r655_source_read':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'independent_source.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'finite_radius':src['serialized_finite_radius'],
        'consumer':result,'total_assertions':out['total_assertions']},indent=2),flush=True)

if __name__=='__main__':main()
