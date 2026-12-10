"""Same-phase Bernoulli source acquisition with all inherited error debits.

Directed finite arithmetic only. Infinite-source and physical identities
remain conditional written suppliers; this is not Lean verification.
"""
from __future__ import annotations
import hashlib, importlib.util, json, sys, time
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; COUNT=Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(n,p):
    s=importlib.util.spec_from_file_location(n,p)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def ck(x,k): assert x,k;COUNT[k]+=1
def ab(x): x=Q(x);return arb(x.numerator)/x.denominator
def st(x,n=440): return x.str(n,more=True)

def main():
    ctx.prec=1408;start=time.perf_counter()
    inp=read(ROOT/'r519/input.json');old=read(ROOT/'r595/refined_source.json')
    flat=load('r596_flat',ROOT/'r501/flattened_laplace.py')
    scalar=load('r596_scalar',ROOT/'r501/review/scalar_flatten.py')
    disc=load('r596_disc',ROOT/'r563/denominator_discrepancy.py')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
    ck(old['program_sha256']==sha(ROOT/'r595/refine_source.py'),'previous_program_identity')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(424,440,26400,580,'1/90'),'old_grid_parameters')
    A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    Kold,K,B=2**424,2**432,2**448;h=arb(1)/90
    ck(abs(a)<=1,'original_moving_coefficient')
    ev=flat.Evaluator(K+1,A,S)
    stages=[('new_left',-26800,-26401),('signed_cutoff_difference',-26400,-26201)]
    checkpoint=HERE/'partial.json';saved=read(checkpoint) if checkpoint.exists() else {}
    if saved:
        ck(saved['program_sha256']==sha(Path(__file__)),'checkpoint_program_identity')
        ck(saved['old_source_sha256']==sha(ROOT/'r595/refined_source.json'),'checkpoint_old_source_identity')
    rows=list(saved.get('rows',[]));parts=dict(saved.get('parts',{}));counts=dict(saved.get('counts',{}))
    for name,first,last in stages:
        if name in parts:
            ck(counts[name]==last-first+1,'resumed_complete_stage_count');continue
        total=arb(0);count=0
        if saved.get('stage')==name:
            total=arb(saved['partial_sum']);count=saved['stage_nodes']
            ck(count==saved['last_index']-first+1,'checkpoint_prefix_count')
            first=saved['last_index']+1
        for j in range(first,last+1):
            t=(j*h).exp()
            if name=='new_left': value=t**3*flat.extract(ev.flattened(t),a)/2
            else:
                def at(cut):
                    return scalar.scalar(A,S,cut+1,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
                value=t**3*(at(K)-at(Kold))/2
            ck(value.is_finite() and value.rad()<arb('1e-255'),'finite_node_radius')
            total+=value;count+=1
            rows.append({'stage':name,'j':j,'value':st(value)})
            if count%50==0:
                checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                    'old_source_sha256':sha(ROOT/'r595/refined_source.json'),
                    'stage':name,'last_index':j,'stage_nodes':count,'partial_sum':st(total),
                    'parts':parts,'counts':counts,'rows':rows},indent=2)+'\n')
                print(json.dumps({'stage':name,'nodes':count,'last_index':j,'seconds':round(time.perf_counter()-start,2)}),flush=True)
        parts[name]=st(total);counts[name]=count;saved={}
    ck(counts=={'new_left':400,'signed_cutoff_difference':200},'exact_600_node_partition')
    ck(len(rows)==600 and len({(r['stage'],r['j']) for r in rows})==600,'each_node_once')
    correction=h*sum((arb(v) for v in parts.values()),arb(0));finite=arb(old['finite_grid'])+correction
    bk=disc.budget(Q(A,S),K);bb=disc.budget(Q(A,S),B);bg=disc.budget(Q(A,S),S-1)
    mu=arb(1)/(6*arb(S)**2);tl=(-26800*h).exp();ts=(-26201*h).exp();n0=arb(Kold+1)
    left=mu*tl/2+ab(bk['C2'])*tl**2/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*tl**3/18
    source=mu/K+ab(bb['C2'])/(K+1)**2+ab(bg['C2'])/(B+1)**2
    source+=abs(a)/3*(ab(bb['C3'])/(K+1)**3+ab(bg['C3'])/(B+1)**3)
    ck(n0*ts>3,'Abel_log_grid_envelope_decreasing')
    omitted=(ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
    errors={k:arb(v) for k,v in old['error_components'].items()}
    errors.update(left=left,source=source,omitted_r596_cutoff_increment=omitted)
    for k,v in old['error_components'].items():
        if k not in ('left','source'):ck(errors[k].contains(arb(v)),'all_inherited_nontarget_debits_retained')
    analytic=sum((v.upper() for v in errors.values()),arb(0));complete=finite+arb(0,analytic.upper())
    ck(left<arb('2.145800e-258'),'left_budget_target')
    ck(source<arb('4.387642e-259'),'frequency_budget_target')
    ck(omitted<arb('9.039559e-259'),'new_omitted_difference_target')
    ck(analytic<arb('6.226233e-257'),'total_analytic_target')
    ck(finite.rad()<arb('1e-255'),'finite_radius_subordinate')
    out={'scope':'conditional same-original-source finite acquisition; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r595/refined_source.json'),
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
        'discrepancy_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits':1408,'old_K_bits':424,'K_bits':432,'B_bits':448,'h':'1/90','left':26800,'right':580,
        'cutoff_difference_last_index':-26201,'node_counts':counts,'selected_nodes':rows,
        'parts':parts,'correction':st(correction),'finite_grid':st(finite),'finite_grid_radius':st(finite.rad(),110),
        'raw_prefix_bounds':{k:str(bk[k]) for k in ('C2','C3')},
        'error_components':{k:st(v,140) for k,v in errors.items()},'analytic_radius':st(analytic,140),
        'complete_source':st(complete),'complete_radius':st(complete.rad(),110),
        'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
        'all_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0,'seconds':time.perf_counter()-start}
    ck(arb(out['finite_grid']).contains(finite),'finite_serialization_contains_raw')
    ck(arb(out['complete_source']).contains(complete),'source_serialization_contains_raw')
    out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),110)
    out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values())
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n');checkpoint.unlink(missing_ok=True)
    print(json.dumps({k:v for k,v in out.items() if k not in ('selected_nodes','parts','finite_grid','complete_source')},indent=2),flush=True)
if __name__=='__main__':main()
