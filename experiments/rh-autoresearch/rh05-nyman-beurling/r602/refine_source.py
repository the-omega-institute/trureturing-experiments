"""Repair a retained finite correction and acquire the same-phase next cutoff.

Python >=3.12, python-flint 0.8.0. All infinite analytic and physical
suppliers remain conditional; directed finite arithmetic is not Lean proof.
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
def st(x,n=650): return x.str(n,more=True)
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module

STAGES=[('repair_r588_left',None,408,-25400,-25001),
        ('repair_r588_difference',400,408,-25000,-24660),
        ('new_left',None,440,-27300,-26901),
        ('new_cutoff_difference',432,440,-26900,-26701)]

def main():
    ctx.prec=2048; start=time.perf_counter()
    inp=read(ROOT/'r519/input.json'); old=read(ROOT/'r601/refined_source.json')
    base=read(ROOT/'r587/extended_source.json')
    data={n:read(ROOT/f'r{n}/refined_source.json') for n in (588,591,593,594,595,596,597,601)}
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']==base['input_sha256']==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    ck(base['program_sha256']==sha(ROOT/'r587/extend_grid.py'),'baseline_producer_identity')
    for n,d in data.items():
        ck(d['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'retained_producer_identity')
        ck(d['input_sha256']==old['input_sha256'],'same_original_input_all_components')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==
       (432,448,26900,580,'1/90'),'previous_complete_parameters')
    ck((base['K_bits'],base['left'],base['right'],base['h'])==
       (400,25000,580,'1/90'),'reconstruction_baseline_parameters')
    A,S=int(inp['A']),int(inp['S']); yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
    flat=load('r602_flat',ROOT/'r501/flattened_laplace.py')
    disc=load('r602_disc',ROOT/'r563/denominator_discrepancy.py')
    ev={b:flat.Evaluator(2**b+1,A,S) for b in (400,408,432,440)}
    checkpoint=HERE/'partial.json'; saved=read(checkpoint) if checkpoint.exists() else {}
    if saved:
        ck(saved['program_sha256']==sha(Path(__file__)),'checkpoint_program_identity')
        ck(saved['old_source_sha256']==sha(ROOT/'r601/refined_source.json'),'checkpoint_source_identity')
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
            if ob is not None:v-=flat.extract(ev[ob].flattened(t),a)
            v*=t**3/2
            ck(v.is_finite() and v.rad()<arb('1e-300'),'directed_finite_node_radius')
            row={'stage':name,'j':j,'value':st(v)}
            ck(arb(row['value']).contains(v),'outward_node_serialization')
            total+=v;rows.append(row);count+=1
            if count%50==0:
                checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                    'old_source_sha256':sha(ROOT/'r601/refined_source.json'),'stage':name,
                    'last_index':j,'stage_nodes':count,'partial_sum':st(total),
                    'parts':parts,'counts':counts,'rows':rows},indent=2)+'\n')
                print(json.dumps({'stage':name,'nodes':count,'last_index':j,
                                  'seconds':round(time.perf_counter()-start,2)}),flush=True)
        parts[name]=st(total);counts[name]=count;saved={}
        print(json.dumps({'completed_stage':name,'nodes':count,
                          'seconds':round(time.perf_counter()-start,2)}),flush=True)
    ck(counts=={name:last-first+1 for name,_,_,first,last in STAGES},'exact_1341_node_partition')
    ck(len(rows)==1341 and len({(r['stage'],r['j']) for r in rows})==1341,'each_acquired_node_once')
    repaired=h*(arb(parts['repair_r588_left'])+arb(parts['repair_r588_difference']))
    correction=h*(arb(parts['new_left'])+arb(parts['new_cutoff_difference']))
    ck(repaired.rad()<arb('1e-300'),'repaired_r588_correction_radius')
    ck(arb(data[588]['correction']).contains(repaired),'new_r588_inside_old_correction')
    # Replace a component by rebuilding. Subtraction of its uncertain old
    # aggregate would retain the error that this acquisition repairs.
    retained=arb(base['finite_grid'])
    for n in (591,593,594,595,596):retained+=arb(data[n]['correction'])
    for v in data[597]['replacement_corrections'].values():retained+=arb(v)
    retained+=arb(data[601]['correction'])
    repaired_finite=retained+repaired
    ck(repaired_finite.rad()<arb('3.195e-261'),'reconstructed_finite_radius_before_new_acquisition')
    ck(arb(old['finite_grid']).contains(repaired_finite),'reconstructed_prior_finite_inside_saved_ball')
    finite=repaired_finite+correction
    K,B=2**440,2**456
    bk=disc.budget(Q(A,S),K);bb=disc.budget(Q(A,S),B);bg=disc.budget(Q(A,S),S-1)
    mu=arb(1)/(6*arb(S)**2);tl=(-27300*h).exp();ts=(-26701*h).exp();n0=arb(2**432+1)
    left=mu*tl/2+ab(bk['C2'])*tl**2/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*tl**3/18
    source=mu/K+ab(bb['C2'])/(K+1)**2+ab(bg['C2'])/(B+1)**2
    source+=abs(a)/3*(ab(bb['C3'])/(K+1)**3+ab(bg['C3'])/(B+1)**3)
    ck(n0*ts>3,'finite_Abel_terminal_envelope_decreasing')
    omitted=(ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*ts).exp()*(ts**2+2*ts/n0+2/n0**2)
    errors=dict(old['error_components'])
    errors.update(left=st(left,180),source=st(source,180),omitted_r602_cutoff_increment=st(omitted,180))
    ck(len(errors)==10,'all_ten_analytic_debits_present')
    for k,v in old['error_components'].items():
        if k not in ('left','source'):ck(errors[k]==v,'inherited_debit_string_preserved')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    ck(source<arb('6.835877e-264') and left<arb('3.279595e-263'),'new_frequency_and_left_targets')
    ck(omitted<arb('1.631749e-263'),'new_cutoff_omission_target')
    ck(analytic<arb('3.462488e-261'),'complete_analytic_radius_target')
    complete=finite+arb(0,analytic.upper())
    ck(arb(old['complete_source']).contains(complete),'new_complete_inside_prior_complete')
    ck(complete.rad()<arb('6.658e-261'),'raw_complete_radius_target')
    out={'scope':'conditional same-phase finite acquisition and component precision repair; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r601/refined_source.json'),
        'baseline_sha256':sha(ROOT/'r587/extended_source.json'),
        'retained_component_sha256':{str(n):sha(ROOT/f'r{n}/refined_source.json') for n in data},
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits':2048,'K_bits':440,'B_bits':456,'left':27300,'right':580,'h':'1/90',
        'strip_half_width':old['strip_half_width'],'node_counts':counts,'selected_nodes':rows,
        'parts':parts,'repaired_r588_correction':st(repaired),
        'repaired_r588_radius':st(repaired.rad(),180),
        'reconstructed_old_finite_grid':st(repaired_finite),
        'reconstructed_old_finite_radius':st(repaired_finite.rad(),180),
        'correction':st(correction),'new_correction_radius':st(correction.rad(),180),
        'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),
        'raw_prefix_bounds':{k:str(bk[k]) for k in ('C2','C3')},
        'error_components':errors,'analytic_radius':st(analytic,180),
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
                     ('selected_nodes','parts','finite_grid','complete_source','reconstructed_old_finite_grid',
                      'repaired_r588_correction','raw_prefix_bounds')},indent=2),flush=True)

if __name__=='__main__':main()
