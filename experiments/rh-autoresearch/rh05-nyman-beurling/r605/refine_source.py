"""Acquire seven same-phase finite components with all analytic debits.

Python >=3.12 and python-flint 0.8.0. Infinite-source and physical
suppliers remain conditional; these finite enclosures are not Lean proofs.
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

STAGES=[('new_left',None,448,-27858,-27459),
        ('new_cutoff',440,448,-27458,-27170),
        ('recover_r588',400,408,-24569,-24556),
        ('recover_r590',408,416,-25084,-25068),
        ('recover_r593',416,424,-25603,-25583),
        ('recover_r596',424,432,-26127,-26102),
        ('recover_r602',432,440,-26653,-26626)]
HISTORY=[('omitted_r588_cutoff_increment',400,408,-24570,-24556),
         ('omitted_new_cutoff_increment',408,416,-25085,-25068),
         ('omitted_r593_cutoff_increment',416,424,-25604,-25583),
         ('omitted_r596_cutoff_increment',424,432,-26128,-26102),
         ('omitted_r602_cutoff_increment',432,440,-26654,-26626)]
DEBITS=['left','source']+[v[0] for v in HISTORY]

def main():
    ctx.prec=2048;start=time.perf_counter()
    inp=read(ROOT/'r519/input.json');old=read(ROOT/'r604/refined_source.json')
    plan=read(ROOT/'r604/next_plan.json')
    ck(old['program_sha256']==sha(ROOT/'r604/refine_source.py'),'prior_producer_identity')
    ck(plan['program_sha256']==sha(ROOT/'r604/next_plan.py') and
       plan['source_sha256']==sha(ROOT/'r604/refined_source.json'),'prescribed_plan_identity')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','literal_original_input')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==
       (440,456,27458,580,'1/90'),'prior_grid_parameters')
    A,S=int(inp['A']),int(inp['S']);yc=Q(int(inp['y_num']),int(inp['y_den']))
    aq=Q(int(inp['a_num']),int(inp['a_den']));a=ab(aq);h=arb(1)/90
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(aq)<=1,'literal_moving_coefficient')
    flat=load('r605_flat',ROOT/'r501/flattened_laplace.py')
    disc=load('r605_disc',ROOT/'r563/denominator_discrepancy.py')
    ev={b:flat.Evaluator(2**b+1,A,S) for b in (400,408,416,424,432,440,448)}
    checkpoint=HERE/'partial.json';cached=read(checkpoint) if checkpoint.exists() else {}
    accepted_checkpoint_producer='f98f4557bd90a8436dbfbc504c228a5edd606fbfd5e83b70dc4bddec75695881'
    if cached:
        ck(cached['program_sha256'] in (sha(Path(__file__)),accepted_checkpoint_producer),'checkpoint_producer_identity')
        ck(cached['old_source_sha256']==sha(ROOT/'r604/refined_source.json'),'checkpoint_parent_identity')
    cached_rows={(r['stage'],r['j']):r for r in cached.get('rows',[])}
    parts={};rows=[];counts={}

    for name,ob,nb,first,last in STAGES:
        total=arb(0)
        for j in range(first,last+1):
            if (name,j) in cached_rows:
                row=cached_rows[name,j];v=arb(row['value'])
                ck(v.is_finite() and v.rad()<arb('1e-300'),'resumed_finite_node_radius')
                total+=v;rows.append(row);continue
            t=(j*h).exp();v=flat.extract(ev[nb].flattened(t),a)
            if ob is not None:v-=flat.extract(ev[ob].flattened(t),a)
            v*=t**3/2
            ck(v.is_finite() and v.rad()<arb('1e-300'),'finite_node_radius')
            row={'stage':name,'j':j,'value':st(v)}
            ck(arb(row['value']).contains(v),'outward_node_serialization')
            total+=v;rows.append(row)
            if (j-first+1)%100==0:
                checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
                    'old_source_sha256':sha(ROOT/'r604/refined_source.json'),'stage':name,
                    'last_index':j,'partial_sum':st(total),'parts':parts,'rows':rows},indent=2)+'\n')
                print(json.dumps({'stage':name,'nodes':j-first+1,'seconds':time.perf_counter()-start}),flush=True)
        parts[name]=st(total);counts[name]=last-first+1
        checkpoint.write_text(json.dumps({'program_sha256':sha(Path(__file__)),
            'old_source_sha256':sha(ROOT/'r604/refined_source.json'),'stage':name,
            'last_index':last,'parts':parts,'rows':rows},indent=2)+'\n')
        ck((h*arb(parts[name])).rad()<arb('1e-300'),'weighted_component_radius')
        print(json.dumps({'completed_stage':name,'nodes':counts[name],'seconds':time.perf_counter()-start}),flush=True)
    ck(counts=={n:j1-j0+1 for n,_,_,j0,j1 in STAGES},'exact_seven_group_partition')
    ck(len(rows)==795 and len({(r['stage'],r['j']) for r in rows})==795,'each_795_node_once')
    correction=h*sum((arb(v) for v in parts.values()),arb(0))
    finite=arb(old['finite_grid'])+correction
    errors=dict(old['error_components']);mu=arb(1)/(6*arb(S)**2)
    def budget(b):return disc.budget(Q(A,S),2**b)
    def left(M,b):
        bk=budget(b);t=(-M*h).exp()
        return mu*t/2+ab(bk['C2'])*t*t/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*t**3/18
    def frequency(kbits,bbits):
        bk=budget(bbits);glob=disc.budget(Q(A,S),S-1);K=arb(2**kbits);B=arb(2**bbits)
        return mu/K+ab(bk['C2'])/(K+1)**2+ab(glob['C2'])/(B+1)**2+abs(a)/3*(ab(bk['C3'])/(K+1)**3+ab(glob['C3'])/(B+1)**3)
    def tail(J,ob,nb):
        bk=budget(nb);n0=arb(2**ob+1);t=(J*h).exp()
        ck(n0*t>3,'Abel_terminal_monotone_domain')
        return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
    ck(left(27458,440).overlaps(arb(errors['left'])),'prior_left_reproduced')
    ck(frequency(440,456).overlaps(arb(errors['source'])),'prior_frequency_reproduced')
    errors['left']=st(left(27858,448),180);errors['source']=st(frequency(448,464),180)
    errors['omitted_r605_cutoff_increment']=st(tail(-27170,440,448),180)
    ck(tail(-27170,440,448)<arb('1e-270')<tail(-27171,440,448),'minimal_new_cutoff_endpoint')
    for key,ob,nb,previous,end in HISTORY:
        ck(tail(previous,ob,nb).overlaps(arb(old['error_components'][key])),'prior_historical_tail_reproduced')
        ck(tail(end,ob,nb)<arb('1e-271')<tail(end-1,ob,nb),'minimal_historical_endpoint')
        errors[key]=st(tail(end,ob,nb),180)
    ck(len(errors)==11,'all_eleven_analytic_debits')
    for k,v in old['error_components'].items():
        if k not in DEBITS:ck(errors[k]==v,'untargeted_debit_string_preserved')
    for k,v in errors.items():
        ck(arb(v).overlaps(arb(plan['prospective_error_components'][k])),'prescribed_forecast_component_'+k)
    analytic=sum((arb(v).upper() for v in errors.values()),arb(0))
    complete=finite+arb(0,analytic.upper())
    ck(analytic<arb('2.677e-268'),'complete_analytic_target')
    ck(complete.rad()<arb('2.683e-268'),'raw_complete_target')
    ck(arb(old['complete_source']).contains(complete),'complete_source_nested')
    out={'scope':'conditional same-phase finite acquisition with full analytic budget; not Lean',
        'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
        'old_source_sha256':sha(ROOT/'r604/refined_source.json'),
        'prescribed_plan_sha256':sha(ROOT/'r604/next_plan.json'),
        'evaluator_sha256':sha(ROOT/'r501/flattened_laplace.py'),
        'discrepancy_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
        'resumed_node_count':len(cached_rows),'resumed_node_producer_sha256':cached.get('program_sha256'),
        'bits':2048,'K_bits':448,'B_bits':464,'left':27858,'right':580,'h':'1/90',
        'strip_half_width':old['strip_half_width'],'node_counts':counts,'selected_nodes':rows,
        'parts':parts,'weighted_component_radii':{k:st((h*arb(v)).rad(),180) for k,v in parts.items()},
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
    print(json.dumps({k:v for k,v in out.items() if k not in ('selected_nodes','parts','finite_grid','complete_source')},indent=2),flush=True)

if __name__=='__main__':main()
