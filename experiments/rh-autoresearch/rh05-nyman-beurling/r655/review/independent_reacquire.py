"""Independently reacquire the literal historical R596 finite functional.

The original coordinate is j/90 and its current source weight is 1/360.
Directed finite enclosures do not prove the infinite physical suppliers.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNT = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads((ROOT/p).read_text())
def st(x, n=1100): return x.str(n, more=True)
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def ck(p, label):
    assert p, label
    COUNT[label] += 1
def load(name, p):
    s = spec_from_file_location(name, ROOT/p)
    m = module_from_spec(s)
    s.loader.exec_module(m)
    return m

def main():
    start = time.perf_counter()
    ctx.prec = 4096
    inp, old = read('r519/input.json'), read('r596/refined_source.json')
    ck(sha(ROOT/'r519/input.json') == FIXED == old['input_sha256'], 'literal_original_input')
    ck((old['old_K_bits'], old['K_bits'], old['h'], old['node_counts']) ==
       (424,432,'1/90',{'new_left':400,'signed_cutoff_difference':200}), 'same_original_functional')
    A,S = int(inp['A']),int(inp['S'])
    aq,yc = Q(int(inp['a_num']),int(inp['a_den'])),Q(int(inp['y_num']),int(inp['y_den']))
    ck(Q(A,S) == yc%1, 'actual_original_phase')
    ck(aq == -2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))), 'both_full_physical_denominators')
    aa = ab(aq)
    scalar = load('ind655_scalar', 'r501/review/scalar_flatten.py')
    jet = load('ind655_jet', 'r501/flattened_laplace.py')
    # Literal finite sums on small denominators test the independently evaluated
    # scalar recurrence, including cutoff differences and signed B3 terms.
    for den in range(3,10):
        for num in (1,den-1):
            for nn in (3,9,17):
                for coefficient in (Q(-1), Q(-1,7)):
                    want=Q(0)
                    for k in range(1,nn):
                        u=Q((num*k)%den,den)
                        b2=u*u-u+Q(1,6)
                        b3=u**3-Q(3,2)*u*u+u/2
                        want += (k*b2-coefficient*b3/3)*Q(2,3)**k
                    got=scalar.scalar(num,den,nn,coefficient,lambda c:Q(2,3)**c,Q)
                    ck(got == want,'small_literal_B2_B3_scalar_identity')
    kn,ko=2**432,2**424
    jnew,jold=jet.Evaluator(kn+1,A,S),jet.Evaluator(ko+1,A,S)
    rows,parts=[],{}
    actual={(r['stage'],r['j']) for r in old['selected_nodes']}
    for name,indices in (('new_left',range(-26800,-26400)),
                         ('signed_cutoff_difference',range(-26400,-26200))):
        total=arb(0)
        for j in indices:
            t=(arb(j)/90).exp()
            def val(k):
                return scalar.scalar(A,S,k+1,aa,lambda c:(-c*t).exp(),arb,
                                     lambda c:(-c*t).expm1())
            v=t**3*(val(kn)-(val(ko) if name=='signed_cutoff_difference' else 0))/2
            ck(v.is_finite() and v.rad()<arb('1e-900'),'reacquired_directed_node_precision')
            ck((name,j) in actual,'same_original_stage_and_index')
            text=st(v)
            ck(arb(text).contains(v),'node_saved_outward')
            if j in (-26800,-26700,-26600,-26500,-26401,-26400,-26350,-26300,-26250,-26201):
                p=jnew.flattened(t)
                if name=='signed_cutoff_difference':p=jet.sub(p,jold.flattened(t))
                alt=t**3*jet.extract(p,aa)/2
                ck(alt.overlaps(v) and abs(alt-v)<arb('1e-850'),'separate_seven_jet_selected_comparison')
            rows.append({'stage':name,'j':j,'coordinate':str(Q(j,90)),
                         'unweighted_value':text,'current_weight':'1/360'})
            total += v
            if len(rows)%100 == 0:
                print(json.dumps({'nodes':len(rows),'seconds':time.perf_counter()-start}),flush=True)
        parts[name]=st(total)
    ck(len(rows)==600 and len({(r['stage'],r['j']) for r in rows})==600,'exact_600_distinct_functional')
    ck({(r['stage'],r['j']) for r in rows}==actual,'complete_original_functional_reacquired')
    original=sum((arb(x) for x in parts.values()),arb(0))/90
    current=sum((arb(x) for x in parts.values()),arb(0))/360
    ck(current.overlaps(original/4),'two_interlaces_give_literal_quarter_weight')
    ck(arb(old['correction']).contains(original),'old_R596_correction_contains_precise_reacquisition')
    ck(original.rad()<arb('1e-900') and current.rad()<arb('1e-900'),'complete_reacquired_correction_precision')
    out={'scope':'independent scalar finite reacquisition; physical suppliers remain conditional',
         'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
         'original_source_sha256':sha(ROOT/'r596/refined_source.json'),
         'dependency_sha256':{p:sha(ROOT/p) for p in ('r501/review/scalar_flatten.py','r501/flattened_laplace.py')},
         'bits':4096,'node_count':600,'nodes':rows,'unweighted_parts':parts,
         'original_correction':st(original),'original_correction_radius':st(original.rad(),180),
         'current_quarter_correction':st(current),'current_quarter_radius':st(current.rad(),180),
         'old_correction_radius':st(arb(old['correction']).rad(),180),
         'all_original_equations_and_literal_N_preserved':True,
         'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),
         'seconds':time.perf_counter()-start}
    (HERE/'independent_reacquisition.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('original_correction_radius','current_quarter_radius','old_correction_radius','total_assertions','seconds')},indent=2),flush=True)

if __name__=='__main__':main()
