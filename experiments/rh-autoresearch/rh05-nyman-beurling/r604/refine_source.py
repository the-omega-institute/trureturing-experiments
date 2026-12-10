"""Repair two finite components and acquire the prescribed same-phase nodes.

Python >=3.12, python-flint 0.8.0. Infinite source and physical suppliers
remain conditional; directed finite arithmetic supplies no Lean theorem.
"""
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
def ck(v,k): assert v,k; COUNT[k]+=1
def ab(q): q=Q(q); return arb(q.numerator)/q.denominator
def st(v,n=650): return v.str(n,more=True)
def load(n,p):
    s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

STAGES=[('repair_r573_new_left',None,400,-24600,-22805),
        ('repair_r591_correction',400,408,-24659,-24626),
        ('new_left',None,440,-27458,-27301),
        ('recover_r602',432,440,-26700,-26654)]
DEBITS=['left','omitted_r602_cutoff_increment']

def main():
    ctx.prec=2048; start=time.perf_counter()
    inp=read(ROOT/'r519/input.json'); old=read(ROOT/'r603/refined_source.json')
    raw=read(ROOT/'r586/precise_grid.json'); p573=read(ROOT/'r573/incremental_source.json')
    components={n:read(ROOT/f'r{n}/refined_source.json') for n in (591,593,594,595,596,597,601,602,603)}
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']==raw['input_sha256']==p573['input_sha256']==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    for d,p in [(raw,ROOT/'r586/precise_grid.py'),(p573,ROOT/'r573/incremental_source.py')]:
        ck(d['program_sha256']==sha(p),'baseline_producer_identity')
    for n,d in components.items():
        ck(d['program_sha256']==sha(ROOT/f'r{n}/refine_source.py'),'retained_producer_identity')
        ck(d['input_sha256']==old['input_sha256'],'same_input_all_components')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==
       (440,456,27300,580,'1/90'),'unchanged_prior_grid')
    A,S=int(inp['A']),int(inp['S']); yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den'])); a=ab(aq);h=arb(1)/90
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
    flat=load('r604_flat',ROOT/'r501/flattened_laplace.py')
    disc=load('r604_disc',ROOT/'r563/denominator_discrepancy.py')
    ev={b:flat.Evaluator(2**b+1,A,S) for b in (400,408,432,440)}
    checkpoint=HERE/'partial.json';saved=read(checkpoint) if checkpoint.exists() else {}
    if saved:
        ck(saved['program_sha256']==sha(Path(__file__)),'checkpoint_program_identity')
        ck(saved['old_source_sha256']==sha(ROOT/'r603/refined_source.json'),'checkpoint_source_identity')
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
            ck(v.is_finite() and v.rad()<arb('1e-300'),'finite_node_radius')
            row={'stage':name,'j':j,'value':st(v)}
            ck(arb(row['value']).contains(v),'outward_node_serialization')
            total+=v;rows.append(row);count+=1
            if count%100==0:
                checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                    'old_source_sha256':sha(ROOT/'r603/refined_source.json'),'stage':name,
                    'last_index':j,'stage_nodes':count,'partial_sum':st(total),
                    'parts':parts,'counts':counts,'rows':rows},indent=2)+'\n')
                print(json.dumps({'stage':name,'nodes':count,'seconds':time.perf_counter()-start}),flush=True)
        parts[name]=st(total);counts[name]=count;saved={}
        print(json.dumps({'completed_stage':name,'nodes':count,'seconds':time.perf_counter()-start}),flush=True)
    ck(counts=={n:j1-j0+1 for n,_,_,j0,j1 in STAGES},'exact_2035_node_partition')
    ck(len(rows)==2035 and len({(r['stage'],r['j']) for r in rows})==2035,'each_node_once')
    repaired573=h*arb(parts['repair_r573_new_left'])
    repaired591=h*arb(parts['repair_r591_correction'])
    ck(repaired573.rad()<arb('1e-300') and repaired591.rad()<arb('1e-300'),'weighted_repair_radius')
    ck((h*arb(p573['parts']['new_left'])).contains(repaired573),'R573_repair_inside_old_component')
    ck(arb(components[591]['correction']).contains(repaired591),'R591_repair_inside_old_component')
    retained=arb(raw['finite_grid_enclosure'])+h*(arb(p573['parts']['overlap_difference'])+arb(p573['parts']['old_right']))
    retained+=arb(old['repaired_r587_extension'])+arb(components[602]['repaired_r588_correction'])
    for n in (593,594,595,596,601,602,603):retained+=arb(components[n]['correction'])
    for v in components[597]['replacement_corrections'].values():retained+=arb(v)
    repaired_finite=retained+repaired573+repaired591
    ck(repaired_finite.rad()<arb('5.553e-271'),'reconstructed_finite_radius')
    ck(arb(old['finite_grid']).contains(repaired_finite),'reconstructed_old_finite_nested')
    correction=h*(arb(parts['new_left'])+arb(parts['recover_r602']))
    finite=repaired_finite+correction;errors=dict(old['error_components'])
    bk=disc.budget(Q(A,S),2**440);n0=arb(2**432+1);mu=arb(1)/(6*arb(S)**2)
    def left(M):
        t=(-M*h).exp()
        return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
    def tail(J):
        t=(J*h).exp();ck(n0*t>3,'Abel_terminal_monotone_domain')
        return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
    ck(left(27300).overlaps(arb(errors['left'])),'old_left_reproduced')
    ck(tail(-26701).overlaps(arb(errors['omitted_r602_cutoff_increment'])),'old_cutoff_tail_reproduced')
    ck(left(27458)<arb('1e-264')<left(27457),'minimal_new_left_endpoint')
    ck(tail(-26654)<arb('1e-267')<tail(-26655),'minimal_new_cutoff_endpoint')
    errors['left']=st(left(27458),180);errors['omitted_r602_cutoff_increment']=st(tail(-26654),180)
    ck(len(errors)==10,'all_ten_debits_present')
    for k,v in old['error_components'].items():
        if k not in DEBITS:ck(errors[k]==v,'untargeted_debit_string_preserved')
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    ck(analytic<arb('7.849711e-264'),'complete_analytic_radius')
    complete=finite+arb(0,analytic.upper())
    ck(arb(old['complete_source']).contains(complete),'new_complete_nested')
    ck(complete.rad()<arb('7.85e-264'),'raw_complete_radius')
    out={'scope':'conditional same-phase precision repair and finite acquisition; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r603/refined_source.json'),
        'reconstruction_dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
            [ROOT/'r586/precise_grid.json',ROOT/'r573/incremental_source.json']+
            [ROOT/f'r{n}/refined_source.json' for n in components]},
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'bits':2048,'K_bits':440,'B_bits':456,'left':27458,'right':580,'h':'1/90',
        'strip_half_width':old['strip_half_width'],'node_counts':counts,'selected_nodes':rows,
        'parts':parts,'repaired_r573_new_left':st(repaired573),'repaired_r591_correction':st(repaired591),
        'repaired_component_radii':{'R573_new_left':st(repaired573.rad(),180),'R591_correction':st(repaired591.rad(),180)},
        'reconstructed_old_finite_grid':st(repaired_finite),'reconstructed_old_finite_radius':st(repaired_finite.rad(),180),
        'correction':st(correction),'new_correction_radius':st(correction.rad(),180),
        'finite_grid':st(finite),'raw_finite_radius':st(finite.rad(),180),
        'targeted_debit_keys':DEBITS,'error_components':errors,'analytic_radius':st(analytic,180),
        'complete_source':st(complete),'raw_complete_radius':st(complete.rad(),180),
        'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
        'both_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
        'root_existence_claimed':False,'Lean_verification_claimed':False,'verified_metric_delta':0}
    ck(arb(out['finite_grid']).contains(finite),'outward_finite_serialization')
    ck(arb(out['complete_source']).contains(complete),'outward_complete_serialization')
    out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),180)
    out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values());out['seconds']=time.perf_counter()-start
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n');checkpoint.unlink(missing_ok=True)
    print(json.dumps({k:v for k,v in out.items() if k not in ('selected_nodes','parts','finite_grid','complete_source',
        'repaired_r573_new_left','repaired_r591_correction','reconstructed_old_finite_grid')},indent=2),flush=True)

if __name__=='__main__':main()
