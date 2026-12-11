"""Independent scalar acquisition of the exact historical R595 functional.

Finite directed arithmetic does not certify the infinite physical suppliers.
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
    q=Q(q)
    return arb(q.numerator)/q.denominator
def ck(p, label):
    assert p,label
    COUNT[label]+=1
def load(name,p):
    s=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(s)
    s.loader.exec_module(m)
    return m

def main():
    started=time.perf_counter()
    ctx.prec=4096
    inp,old=read('r519/input.json'),read('r595/refined_source.json')
    ck(sha(ROOT/'r519/input.json')==FIXED==old['input_sha256'],'literal_original_input')
    ck((old['K_bits'],old['h'],old['node_counts'])==(424,'1/90',{'new_left':100}),'same_original_functional')
    A,S=int(inp['A']),int(inp['S'])
    aq,yc=Q(int(inp['a_num']),int(inp['a_den'])),Q(int(inp['y_num']),int(inp['y_den']))
    ck(Q(A,S)==yc%1,'literal_phase')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'both_moving_denominators')
    aa=ab(aq)
    scalar=load('ind660_scalar','r501/review/scalar_flatten.py')
    jet=load('ind660_jet','r501/flattened_laplace.py')
    for den in range(3,11):
      for num in (1,den-1):
       for nn in (3,9,17):
        for a in (Q(-1),Q(-1,7)):
         want=Q(0)
         for k in range(1,nn):
            u=Q((num*k)%den,den)
            want+=(k*(u*u-u+Q(1,6))-a*(u**3-Q(3,2)*u*u+u/2)/3)*Q(2,3)**k
         got=scalar.scalar(num,den,nn,a,lambda c:Q(2,3)**c,Q)
         ck(got==want,'exact_small_literal_scalar_sum')
    k=2**424
    ev=jet.Evaluator(k+1,A,S)
    actual={r['j']:r for r in old['selected_nodes']}
    ck(set(actual)==set(range(-26400,-26300)) and len(actual)==100,'exact_original_node_set')
    rows=[]
    total=arb(0)
    for j in range(-26400,-26300):
        T=(arb(j)/90).exp()
        val=scalar.scalar(A,S,k+1,aa,lambda c:(-c*T).exp(),arb,lambda c:(-c*T).expm1())*T**3/2
        ck(val.is_finite() and val.rad()<arb('1e-900'),'fresh_directed_node_precision')
        ck(arb(actual[j]['value']).contains(val),'literal_original_node_contains_reacquisition')
        encoded=st(val)
        ck(arb(encoded).contains(val),'outward_node_serialization')
        if j in (-26400,-26375,-26350,-26325,-26301):
            alt=T**3*jet.extract(ev.flattened(T),aa)/2
            ck(alt.overlaps(val) and abs(alt-val)<arb('1e-850'),'selected_seven_jet_comparison')
        rows.append({'j':j,'coordinate':str(Q(j,90)),'unweighted_value':encoded,'current_weight':'1/360'})
        total+=val
    original,current=total/90,total/360
    ck(current.overlaps(original/4),'two_interlaces_quarter_weight')
    ck(arb(old['correction']).contains(original),'same_original_correction_contains_reacquisition')
    ck(original.rad()<arb('1e-900'),'complete_functional_precision')
    out={'scope':'independent scalar finite R595 reacquisition; physical realization unverified',
         'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
         'original_source_sha256':sha(ROOT/'r595/refined_source.json'),
         'dependency_sha256':{p:sha(ROOT/p) for p in ('r501/review/scalar_flatten.py','r501/flattened_laplace.py')},
         'bits':4096,'node_count':100,'nodes':rows,'unweighted_sum':st(total),
         'original_correction':st(original),'original_correction_radius':st(original.rad(),180),
         'current_quarter_correction':st(current),'current_quarter_radius':st(current.rad(),180),
         'old_correction_radius':st(arb(old['correction']).rad(),180),
         'owner_r660_outputs_read':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-started}
    (HERE/'independent_reacquisition.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('original_correction_radius','current_quarter_radius','old_correction_radius','total_assertions','seconds')},indent=2),flush=True)

if __name__=='__main__':main()
