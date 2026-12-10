"""Repair retained finite arithmetic and recover four same-phase Abel tails.

Python >=3.12, python-flint 0.8.0. Analytic-source and physical suppliers
remain conditional. Finite directed arithmetic is not a Lean proof.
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

STAGES=[('repair_r587_extension',None,400,-25000,-24601),
        ('recover_r588',400,408,-24586,-24570),
        ('recover_r591',408,416,-25104,-25085),
        ('recover_r593',416,424,-25629,-25604),
        ('recover_r596',424,432,-26165,-26128)]
DEBITS=['omitted_r588_cutoff_increment','omitted_new_cutoff_increment',
        'omitted_r593_cutoff_increment','omitted_r596_cutoff_increment']

def main():
    ctx.prec=2048;start=time.perf_counter()
    inp=read(ROOT/'r519/input.json');old=read(ROOT/'r602/refined_source.json')
    old587=read(ROOT/'r587/extended_source.json');raw=read(ROOT/'r586/precise_grid.json')
    p573=read(ROOT/'r573/incremental_source.json')
    components={n:read(ROOT/f'r{n}/refined_source.json') for n in (591,593,594,595,596,597,601,602)}
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']==raw['input_sha256']==
       old587['input_sha256']==p573['input_sha256']==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    for d,p in [(old587,ROOT/'r587/extend_grid.py'),(raw,ROOT/'r586/precise_grid.py'),
                (p573,ROOT/'r573/incremental_source.py')]:
        ck(d['program_sha256']==sha(p),'baseline_producer_identity')
    for n,d in components.items():
        ck(d['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'retained_producer_identity')
        ck(d['input_sha256']==old['input_sha256'],'same_original_input_all_components')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==
       (440,456,27300,580,'1/90'),'unchanged_complete_parameters')
    A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
    flat=load('r603_flat',ROOT/'r501/flattened_laplace.py')
    disc=load('r603_disc',ROOT/'r563/denominator_discrepancy.py')
    ev={b:flat.Evaluator(2**b+1,A,S) for b in (400,408,416,424,432)}
    checkpoint=HERE/'partial.json';saved=read(checkpoint) if checkpoint.exists() else {}
    if saved:
        ck(saved['program_sha256']==sha(Path(__file__)),'checkpoint_program_identity')
        ck(saved['old_source_sha256']==sha(ROOT/'r602/refined_source.json'),'checkpoint_source_identity')
    parts=dict(saved.get('parts',{}));rows=list(saved.get('rows',[]));counts=dict(saved.get('counts',{}))
    for name,ob,nb,first,last in STAGES:
        if name in parts:
            ck(counts[name]==last-first+1,'resumed_complete_stage');continue
        total=arb(0);count=0
        if saved.get('stage')==name:
            total=arb(saved['partial_sum']);count=saved['stage_nodes']
            ck(count==saved['last_index']-first+1,'checkpoint_exact_prefix');first=saved['last_index']+1
        for j in range(first,last+1):
            t=(j*h).exp();v=flat.extract(ev[nb].flattened(t),a)
            if ob is not None:v-=flat.extract(ev[ob].flattened(t),a)
            v*=t**3/2
            ck(v.is_finite() and v.rad()<arb('1e-300'),'directed_finite_node_radius')
            row={'stage':name,'j':j,'value':st(v)}
            ck(arb(row['value']).contains(v),'outward_node_serialization')
            total+=v;rows.append(row);count+=1
            if count%50==0:
                checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                    'old_source_sha256':sha(ROOT/'r602/refined_source.json'),'stage':name,
                    'last_index':j,'stage_nodes':count,'partial_sum':st(total),
                    'parts':parts,'counts':counts,'rows':rows},indent=2)+'\n')
                print(json.dumps({'stage':name,'nodes':count,'seconds':time.perf_counter()-start}),flush=True)
        parts[name]=st(total);counts[name]=count;saved={}
        print(json.dumps({'completed_stage':name,'nodes':count,'seconds':time.perf_counter()-start}),flush=True)
    ck(counts=={name:last-first+1 for name,_,_,first,last in STAGES},'exact_501_node_partition')
    ck(len(rows)==501 and len({(r['stage'],r['j']) for r in rows})==501,'each_acquired_node_once')
    repaired=h*arb(parts['repair_r587_extension'])
    correction=h*sum((arb(parts[n]) for n,_,_,_,_ in STAGES[1:]),arb(0))
    ck(repaired.rad()<arb('1e-300'),'repaired_r587_extension_radius')
    ck(arb(old587['extension']).contains(repaired),'new_r587_inside_old_extension')
    retained=arb(raw['finite_grid_enclosure'])+h*sum((arb(v) for v in p573['parts'].values()),arb(0))
    retained+=arb(old['repaired_r588_correction'])
    for n in (591,593,594,595,596):retained+=arb(components[n]['correction'])
    for v in components[597]['replacement_corrections'].values():retained+=arb(v)
    for n in (601,602):retained+=arb(components[n]['correction'])
    repaired_finite=retained+repaired
    ck(repaired_finite.rad()<arb('8.93e-263'),'reconstructed_finite_radius_before_new_acquisition')
    ck(arb(old['finite_grid']).contains(repaired_finite),'reconstructed_prior_finite_inside_saved_ball')
    finite=repaired_finite+correction;errors=dict(old['error_components']);tails={}
    for (name,ob,nb,first,last),key in zip(STAGES[1:],DEBITS):
        bk=disc.budget(Q(A,S),2**nb);n0=arb(2**ob+1)
        def tail(j):
            t=(j*h).exp();ck(n0*t>3,'finite_Abel_terminal_envelope_decreasing')
            return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
        ck(tail(first-1).overlaps(arb(errors[key])),'historical_old_endpoint_reproduced')
        v=tail(last);ck(v<arb('1e-266') and tail(last-1)>arb('1e-266'),'minimal_integer_recovery_endpoint')
        tails[key]=st(v,180);errors[key]=tails[key]
    ck(len(errors)==10,'all_ten_analytic_debits_present')
    for k,v in old['error_components'].items():
        if k not in DEBITS:ck(errors[k]==v,'untargeted_debit_string_preserved')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    ck(analytic<arb('5.598289e-263'),'complete_analytic_radius_target')
    complete=finite+arb(0,analytic.upper())
    ck(arb(old['complete_source']).contains(complete),'new_complete_inside_prior_complete')
    ck(complete.rad()<arb('1.453e-262'),'raw_complete_radius_target')
    out={'scope':'conditional same-phase finite acquisition and component precision repair; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r602/refined_source.json'),
        'reconstruction_dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            [ROOT/'r586/precise_grid.json',ROOT/'r573/incremental_source.json',ROOT/'r587/extended_source.json']+
            [ROOT/f'r{n}/refined_source.json' for n in components]},
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits':2048,'K_bits':440,'B_bits':456,'left':27300,'right':580,'h':'1/90',
        'strip_half_width':old['strip_half_width'],'node_counts':counts,'selected_nodes':rows,
        'parts':parts,'repaired_r587_extension':st(repaired),'repaired_r587_radius':st(repaired.rad(),180),
        'reconstructed_old_finite_grid':st(repaired_finite),
        'reconstructed_old_finite_radius':st(repaired_finite.rad(),180),
        'correction':st(correction),'new_correction_radius':st(correction.rad(),180),
        'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),
        'targeted_debit_keys':DEBITS,'error_components':errors,'analytic_radius':st(analytic,180),
        'complete_source':st(complete),'raw_complete_radius':st(complete.rad(),180),
        'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
        'both_original_equations_and_literal_N_preserved':True,
        'original_pair_exclusion_claimed':False,'root_existence_claimed':False,
        'Lean_verification_claimed':False,'verified_metric_delta':0}
    ck(arb(out['finite_grid']).contains(finite),'outward_finite_serialization')
    ck(arb(out['complete_source']).contains(complete),'outward_complete_serialization')
    out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),180)
    out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n');checkpoint.unlink(missing_ok=True)
    print(json.dumps({k:v for k,v in out.items() if k not in
        ('selected_nodes','parts','finite_grid','complete_source','reconstructed_old_finite_grid',
         'repaired_r587_extension')},indent=2),flush=True)

if __name__=='__main__':main()
