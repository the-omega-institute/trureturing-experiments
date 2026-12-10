"""Recover two same-phase historical cutoff blocks of the fixed source.

Finite directed arithmetic conditional on the retained analytic suppliers.
No Lean verification or original-pair exclusion is asserted.
"""
from __future__ import annotations
import hashlib, importlib.util, json, sys, time
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from flint import arb, ctx

assert sys.version_info >= (3, 12)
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
    inp=read(ROOT/'r519/input.json');old=read(ROOT/'r593/refined_source.json')
    scalar=load('r594_scalar',ROOT/'r501/review/scalar_flatten.py')
    disc=load('r594_disc',ROOT/'r563/denominator_discrepancy.py')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','same_original_input')
    ck(old['program_sha256']==sha(ROOT/'r593/refine_source.py'),'previous_program_identity')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==(424,440,26300,580,'1/90'),'unchanged_source_parameters')
    A,S=int(inp['A']),int(inp['S']);a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    h=arb(1)/90;rows=[];parts={};errors={k:arb(v) for k,v in old['error_components'].items()}
    stages=[('omitted_r588_cutoff_increment',400,408,-24625,-24603),
            ('omitted_new_cutoff_increment',408,416,-25159,-25126)]
    envelopes={}
    for name,obits,nbits,first,last in stages:
        total=arb(0);ko,kn=2**obits,2**nbits
        for j in range(first,last+1):
            t=(j*h).exp()
            def at(k):return scalar.scalar(A,S,k+1,a,lambda c:(-c*t).exp(),arb,lambda c:(-c*t).expm1())
            value=t**3*(at(kn)-at(ko))/2
            ck(value.is_finite() and value.rad()<arb('1e-290'),'finite_scalar_difference_radius')
            total+=value
            rows.append({'stage':name,'j':j,'old_bits':obits,'new_bits':nbits,'value':st(value)})
        parts[name]=st(total)
        bk=disc.budget(Q(A,S),kn);n0=arb(ko+1)
        def envelope(j):
            t=(j*h).exp();ck(n0*t>3,'Abel_log_grid_envelope_decreasing')
            return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
        remainder=envelope(last);preceding=envelope(last-1)
        ck(remainder<arb('1e-257')<preceding,'minimal_end_index_under_retained_envelope')
        ck(remainder<errors[name],'target_omission_decreases')
        errors[name]=remainder
        envelopes[name]={'old_bits':obits,'new_bits':nbits,'first':first,'last':last,
                         'remainder':st(remainder,150),'preceding_remainder':st(preceding,150)}
        print(json.dumps({'stage':name,'nodes':last-first+1,'sum':st(total,50),'seconds':time.perf_counter()-start}),flush=True)
    ck(len(rows)==57 and len({(r['stage'],r['j']) for r in rows})==57,'exact_57_unique_difference_nodes')
    counts={name:sum(r['stage']==name for r in rows) for name,*_ in stages}
    ck(counts=={'omitted_r588_cutoff_increment':23,'omitted_new_cutoff_increment':34},'exact_prescribed_partition')
    correction=h*sum((arb(v) for v in parts.values()),arb(0))
    finite=arb(old['finite_grid'])+correction
    for k,v in old['error_components'].items():
        if k not in parts:ck(errors[k].contains(arb(v)),'every_nontarget_debit_retained')
    analytic=sum((v.upper() for v in errors.values()),arb(0));complete=finite+arb(0,analytic.upper())
    ck(analytic<arb('1.687e-253'),'total_analytic_target')
    ck(finite.rad()<arb('9e-257'),'inherited_finite_radius_preserved')
    out={'scope':'conditional same-original-source historical cutoff recovery; not Lean',
         'program_sha256':sha(Path(__file__)),'input_sha256':sha(ROOT/'r519/input.json'),
         'old_source_sha256':sha(ROOT/'r593/refined_source.json'),
         'scalar_evaluator_sha256':sha(ROOT/'r501/review/scalar_flatten.py'),
         'discrepancy_program_sha256':sha(ROOT/'r563/denominator_discrepancy.py'),
         'bits':1408,'K_bits':424,'B_bits':440,'h':'1/90','left':26300,'right':580,
         'node_counts':counts,'selected_nodes':rows,'parts':parts,'correction':st(correction),
         'finite_grid':st(finite),'finite_grid_radius':st(finite.rad(),120),
         'recovered_omission_envelopes':envelopes,
         'error_components':{k:st(v,150) for k,v in errors.items()},'analytic_radius':st(analytic,150),
         'complete_source':st(complete),'complete_radius':st(complete.rad(),120),
         'reverse_conversion_debit_already_in_baseline':old['reverse_conversion_debit_already_in_baseline'],
         'all_original_equations_and_literal_N_preserved':True,'original_pair_exclusion_claimed':False,
         'Lean_verification_claimed':False,'verified_metric_delta':0,'seconds':time.perf_counter()-start}
    ck(arb(out['finite_grid']).contains(finite),'finite_serialization_contains_raw')
    ck(arb(out['complete_source']).contains(complete),'source_serialization_contains_raw')
    out['serialized_complete_radius']=st(arb(out['complete_source']).rad(),120)
    out['assertions']=dict(COUNT);out['total_assertions']=sum(COUNT.values())
    (HERE/'refined_source.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('selected_nodes','parts','finite_grid','complete_source')},indent=2),flush=True)
if __name__=='__main__':main()
