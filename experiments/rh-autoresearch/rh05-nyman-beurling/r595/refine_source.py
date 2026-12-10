"""Append a finite left-grid block to the unchanged complete-source ball.

Python >=3.12 and python-flint. Infinite-source and physical suppliers
are conditional written inputs; finite arithmetic uses directed Arb balls.
"""
from __future__ import annotations
import hashlib, importlib.util, json, sys, time
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from flint import arb, ctx

assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;COUNT=Counter()
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
    s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,k):assert x,k;COUNT[k]+=1
def ab(x):x=Q(x);return arb(x.numerator)/x.denominator
def st(x,n=460):return x.str(n,more=True)

def main():
    ctx.prec=1408;start=time.perf_counter()
    inp=read(ROOT/'r519/input.json');old=read(ROOT/'r594/refined_source.json')
    flat=load('r595_flat',ROOT/'r501/flattened_laplace.py')
    disc=load('r595_disc',ROOT/'r563/denominator_discrepancy.py')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
    ck(old['program_sha256']==sha(ROOT/'r594/refine_source.py'),'retained_program_identity')
    ck(old['discrepancy_program_sha256']==sha(ROOT/'r563/denominator_discrepancy.py'),'discrepancy_program_identity')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(424,440,26300,580,'1/90'),'unchanged_frequency_and_old_grid')
    A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    ck(abs(a)<=1,'same_moving_coefficient')
    K=2**424;h=arb(1)/90;ev=flat.Evaluator(K+1,A,S)
    rows=[];total=arb(0)
    for j in range(-26400,-26300):
        t=(j*h).exp()
        value=t**3*flat.extract(ev.flattened(t),a)/2
        ck(value.rad()<arb('1e-285'),'node_finite_arithmetic_radius')
        total+=value;rows.append({'j':j,'value':st(value)})
        if len(rows)%25==0:print(json.dumps({'nodes':len(rows),'last_index':j,'seconds':round(time.perf_counter()-start,3)}),flush=True)
    correction=h*total;finite=arb(old['finite_grid'])+correction
    ck(len(rows)==100 and rows[0]['j']==-26400 and rows[-1]['j']==-26301,'exact_added_grid_partition')
    bk=disc.budget(Q(A,S),K);tl=(-arb(26400)/90).exp();mu=arb(1)/(6*arb(S)**2)
    left=mu*tl/2+ab(bk['C2'])*tl**2/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*tl**3/18
    errors={k:arb(v) for k,v in old['error_components'].items()}
    errors['left']=left
    for k,v in old['error_components'].items():
        if k!='left':ck(errors[k].contains(arb(v)),'all_nonleft_debits_retained')
    analytic=sum((v.upper() for v in errors.values()),arb(0));complete=finite+arb(0,analytic.upper())
    ck(left<arb('1.522299e-254'),'left_tail_target')
    ck(analytic<arb('4.344575e-254'),'complete_analytic_budget_target')
    ck(finite.rad()<arb('9e-257'),'finite_arithmetic_subordinate')
    out={'scope':'same-original-source finite left-grid acquisition, conditional on written analytic suppliers; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r594/refined_source.json'),
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits':1408,'K_bits':424,'B_bits':440,'left':26400,'right':580,'h':'1/90',
        'node_counts':{'new_left':100},'selected_nodes':rows,'parts':{'new_left':st(total)},
        'correction':st(correction),'finite_grid':st(finite),'finite_grid_radius':st(finite.rad(),110),
        'raw_prefix_bounds':{k:str(bk[k]) for k in ('C2','C3')},
        'error_components':{k:st(v,120) for k,v in errors.items()},
        'replaced_left_omission':old['error_components']['left'],
        'analytic_radius':st(analytic,120),'complete_source':st(complete),'complete_radius':st(complete.rad(),110),
        'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
        'all_nonleft_debits_retained':True,'all_original_equations_and_literal_N_preserved':True,
        'original_pair_exclusion_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0,
        'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
    ck(arb(out['finite_grid']).contains(finite),'finite_serialization_contains_computation')
    ck(arb(out['complete_source']).contains(complete),'complete_serialization_contains_computation')
    out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),110)
    out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values())
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('selected_nodes','finite_grid','complete_source','parts')},indent=2),flush=True)
if __name__=='__main__':main()
