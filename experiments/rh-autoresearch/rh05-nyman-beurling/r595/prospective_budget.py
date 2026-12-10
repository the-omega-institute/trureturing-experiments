"""Fixed-source allowance forecast for the next frequency refinement.

No future correction, child sign, root exclusion or Lean acceptance is acquired.
"""
from __future__ import annotations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib, importlib.util, json, sys
from flint import arb, ctx
assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; COUNT=Counter()
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def ck(v,k): assert v,k; COUNT[k]+=1
def ab(x): x=Q(x); return arb(x.numerator)/x.denominator
def st(x): return x.str(160,more=True)
def main():
    ctx.prec=1536
    inp=read(ROOT/'r519/input.json'); old=read(HERE/'refined_source.json')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256'],'same_fixed_input')
    spec=importlib.util.spec_from_file_location('r595_forecast_discrepancy',ROOT/'r563/denominator_discrepancy.py')
    d=importlib.util.module_from_spec(spec); spec.loader.exec_module(d)
    A,S=int(inp['A']),int(inp['S']); a=ab(Q(int(inp['a_num']),int(inp['a_den'])))
    K,B=2**432,2**448; ko=2**424; h=arb(1)/90; n0=arb(ko+1)
    bk=d.budget(Q(A,S),K); bb=d.budget(Q(A,S),B); bg=d.budget(Q(A,S),S-1)
    mu=arb(1)/(6*arb(S)**2)
    tl=(-arb(26800)/90).exp()
    left=mu*tl/2+ab(bk['C2'])*tl**2/(2*arb(1).exp())+abs(a)*ab(bk['C3'])*tl**3/18
    source=mu/K+ab(bb['C2'])/(K+1)**2+ab(bg['C2'])/(B+1)**2
    source+=abs(a)/3*(ab(bb['C3'])/(K+1)**3+ab(bg['C3'])/(B+1)**3)
    def omission(j):
        t=(j*h).exp()
        return (ab(bk['C2'])+abs(a)*ab(bk['C3'])/(3*n0))*(-n0*t).exp()*(t*t+2*t/n0+2/n0**2)
    target=arb('1e-258'); last=-26400
    while n0*(last*h).exp()<=3 or omission(last)>=target:
        last+=1
        ck(last<=-25000,'bounded_same_phase_endpoint_search')
    remainder=omission(last); preceding=omission(last-1)
    ck(n0*(last*h).exp()>3 and remainder<target<preceding,'minimal_Abel_endpoint_for_target')
    oldnodes=set(range(-26400,581)); newleft=set(range(-26800,-26400))
    differences=set(range(-26400,last+1))
    ck(len(newleft)==400 and not oldnodes&newleft,'exact_new_left_partition')
    ck(differences<=oldnodes,'same_phase_difference_only_on_existing_grid')
    er={k:arb(v) for k,v in old['error_components'].items()}
    nonleft=sum((v.upper() for k,v in er.items() if k!='left'),arb(0))
    inherited=sum((v.upper() for k,v in er.items() if k not in ('left','source')),arb(0))
    analytic=inherited+left+source+remainder
    finite_floor=arb(old['finite_grid']).rad()
    raw_forecast=analytic+finite_floor
    ck(0<left<arb('1e-257') and 0<source<arb('1e-257'),
       'separate_new_left_and_frequency_budget')
    ck(raw_forecast<arb('1.6e-256'),'forecast_excludes_future_arithmetic_and_serialization')
    out={'scope':'unacquired fixed-source allowance forecast; no future signs or Lean',
         'program_sha256':sha(Path(__file__)),'source_sha256':sha(HERE/'refined_source.json'),
         'input_sha256':sha(ROOT/'r519/input.json'),
         'proposed_parameters':{'K_bits':432,'B_bits':448,'h':'1/90','left':26800,'right':580},
         'new_left_nodes':{'first':-26800,'last':-26401,'count':400},
         'same_phase_cutoff_differences':{'first':-26400,'last':last,'count':len(differences),'old_K_bits':424,'new_K_bits':432},
         'left':st(left),'source':st(source),'new_omission':st(remainder),
         'preceding_omission':st(preceding),'target_omission':st(target),
         'current_nonleft_floor':st(nonleft),'inherited_nonleft_nonfrequency_floor':st(inherited),
         'analytic_radius_forecast':st(analytic),'inherited_finite_radius':st(finite_floor),
         'raw_radius_before_future_arithmetic_and_serialization':st(raw_forecast),
         'future_corrections_acquired':False,'future_signs_predicted':False,
         'all_inherited_debits_retained':True,'counts':dict(COUNT),'total_assertions':sum(COUNT.values())}
    (HERE/'prospective_budget.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
