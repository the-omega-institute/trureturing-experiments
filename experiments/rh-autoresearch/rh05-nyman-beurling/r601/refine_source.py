"""Recover four same-phase cutoff tails and extend the unchanged source grid.

Python >=3.12, python-flint 0.8.0. Paths derive from this source location.
Finite directed checks retain conditional analytic and physical suppliers;
they establish neither original root existence nor Lean acceptance.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; COUNT=Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(ok,key): assert ok,key; COUNT[key]+=1
def ab(x): x=Q(x); return arb(x.numerator)/x.denominator
def st(x,n=600): return x.str(n,more=True)
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module

STAGES=[('omitted_r588_cutoff_increment',400,408,-24602,-24587),
        ('omitted_new_cutoff_increment',408,416,-25125,-25105),
        ('omitted_r593_cutoff_increment',416,424,-25658,-25630),
        ('omitted_r596_cutoff_increment',424,432,-26200,-26166),
        ('new_left',None,432,-26900,-26801)]

def main():
    ctx.prec=2048; start=time.perf_counter()
    inp=read(ROOT/'r519/input.json'); old=read(ROOT/'r600/refined_source.json')
    plan=read(ROOT/'r600/recovery_plan.json')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    ck(old['program_sha256']==sha(ROOT/'r600/strip_refinement.py'),'old_source_producer')
    ck(plan['source_sha256']==sha(ROOT/'r600/refined_source.json'),'prospective_plan_input')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==
       (432,448,26800,580,'1/90'),'unchanged_baseline_parameters')
    A,S=int(inp['A']),int(inp['S']); yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
    flat=load('r601_flat',ROOT/'r501/flattened_laplace.py')
    disc=load('r601_disc',ROOT/'r563/denominator_discrepancy.py')
    ev={b:flat.Evaluator(2**b+1,A,S) for b in (400,408,416,424,432)}
    checkpoint=HERE/'partial.json'; saved=read(checkpoint) if checkpoint.exists() else {}
    if saved:
        ck(saved['program_sha256']==sha(Path(__file__)),'checkpoint_program_identity')
        ck(saved['old_source_sha256']==sha(ROOT/'r600/refined_source.json'),'checkpoint_source_identity')
    parts=dict(saved.get('parts',{}));rows=list(saved.get('rows',[]));counts=dict(saved.get('counts',{}))
    for name,ob,nb,first,last in STAGES:
        if name in parts:
            ck(counts[name]==last-first+1,'resumed_complete_stage');continue
        total=arb(0);count=0
        if saved.get('stage')==name:
            total=arb(saved['partial_sum']);count=saved['stage_nodes']
            ck(count==saved['last_index']-first+1,'checkpoint_exact_prefix');first=saved['last_index']+1
        for j in range(first,last+1):
            t=(j*h).exp()
            v=flat.extract(ev[nb].flattened(t),a)
            if ob is not None: v-=flat.extract(ev[ob].flattened(t),a)
            v*=t**3/2
            ck(v.is_finite() and v.rad()<arb('1e-300'),'directed_finite_node_radius')
            row={'stage':name,'j':j,'value':st(v)}
            ck(arb(row['value']).contains(v),'outward_node_serialization')
            total+=v;rows.append(row);count+=1
            if count%25==0:
                checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                    'old_source_sha256':sha(ROOT/'r600/refined_source.json'),'stage':name,
                    'last_index':j,'stage_nodes':count,'partial_sum':st(total),
                    'parts':parts,'counts':counts,'rows':rows},indent=2)+'\n')
                print(json.dumps({'stage':name,'nodes':count,'last_index':j,
                                  'seconds':round(time.perf_counter()-start,2)}),flush=True)
        parts[name]=st(total);counts[name]=count;saved={}
        print(json.dumps({'completed_stage':name,'nodes':count,
                          'seconds':round(time.perf_counter()-start,2)}),flush=True)
    ck(counts=={name:last-first+1 for name,_,_,first,last in STAGES},'exact_201_node_partition')
    ck(len(rows)==201 and len({(r['stage'],r['j']) for r in rows})==201,'each_new_node_once')
    correction=h*sum((arb(v) for v in parts.values()),arb(0))
    finite=arb(old['finite_grid'])+correction
    errors=dict(old['error_components']);targets={'left'};tails={}
    for key,ob,nb,first,last in STAGES[:-1]:
        b=disc.budget(Q(A,S),2**nb);n0=arb(2**ob+1)
        def envelope(j):
            t=(j*h).exp();ck(n0*t>3,'decreasing_log_grid_tail_domain')
            return (ab(b['C2'])+abs(a)*ab(b['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
        ck(arb(errors[key]).overlaps(envelope(first-1)),'old_tail_endpoint_reproduced')
        tail=envelope(last);ck(tail<arb('1e-261'),'new_cutoff_tail_target')
        errors[key]=st(tail,180);targets.add(key)
        tails[key]={'old_bits':ob,'new_bits':nb,'first':first,'last':last,
                    'remainder':errors[key],'C2':str(b['C2']),'C3':str(b['C3'])}
    bk=disc.budget(Q(A,S),2**432);mu=arb(1)/(6*arb(S)**2);tl=(-26900*h).exp()
    left=mu*tl/2+ab(bk['C2'])*tl**2/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*tl**3/18
    errors['left']=st(left,180)
    ck(len(errors)==9,'all_nine_debits_present')
    for k,v in old['error_components'].items():
        if k not in targets: ck(errors[k]==v,'untargeted_debit_string_preserved')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    complete=finite+arb(0,analytic.upper())
    ck(arb(old['complete_source']).contains(complete),'complete_source_nested_inside_previous')
    ck(finite.rad()<arb('3.381e-259'),'retained_finite_arithmetic_radius')
    ck(analytic<arb('6.748e-259'),'prospective_analytic_target_realized')
    out={'scope':'conditional same-phase finite source acquisition; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r600/refined_source.json'),
        'plan_sha256':sha(ROOT/'r600/recovery_plan.json'),
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits':2048,'K_bits':432,'B_bits':448,'left':26900,'right':580,'h':'1/90',
        'strip_half_width':old['strip_half_width'],'node_counts':counts,'selected_nodes':rows,
        'parts':parts,'correction':st(correction),'correction_radius':st(correction.rad(),180),
        'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),
        'cutoff_remainders':tails,'error_components':errors,'analytic_radius':st(analytic,180),
        'complete_source':st(complete),'raw_complete_radius':st(complete.rad(),180),
        'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
        'both_original_equations_and_literal_N_preserved':True,
        'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0}
    ck(arb(out['finite_grid']).contains(finite),'outward_finite_serialization')
    ck(arb(out['complete_source']).contains(complete),'outward_complete_serialization')
    out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),180)
    out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values())
    out['seconds']=time.perf_counter()-start
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    checkpoint.unlink(missing_ok=True)
    print(json.dumps({k:v for k,v in out.items() if k not in
                     ('selected_nodes','parts','finite_grid','complete_source','cutoff_remainders')},indent=2),flush=True)

if __name__=='__main__':main()
