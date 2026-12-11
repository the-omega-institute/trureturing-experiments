"""Independent directed scalar reevaluation of the original R593 functional.

No current owner outputs are read. Infinite physical identities remain premises.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib, json, sys, time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
FIXED='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
COUNT=Counter()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads((ROOT/p).read_text())
def ck(p,label):
    assert p,label
    COUNT[label]+=1
def st(x,n=1100):return x.str(n,more=True)
def ab(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator
def load(name,p):
    s=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(s);s.loader.exec_module(m)
    return m

def main():
    start=time.perf_counter();ctx.prec=4096
    inp,old=read('r519/input.json'),read('r593/refined_source.json')
    ck(sha(ROOT/'r519/input.json')==FIXED==old['input_sha256'],'literal_original_input')
    ck((old['K_bits'],old['old_K_bits'],old['h'],old['node_counts'])==
       (424,416,'1/90',{'new_left':400,'signed_cutoff_difference':242}),'same_original_R593_functional')
    A,S=int(inp['A']),int(inp['S'])
    aq=Q(int(inp['a_num']),int(inp['a_den']));yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(Q(A,S)==yc%1,'literal_phase')
    ck(aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),'both_original_moving_denominators')
    aa=ab(aq)
    scalar=load('ind661_scalar','r501/review/scalar_flatten.py')
    jet=load('ind661_jet','r501/flattened_laplace.py')
    for den in range(2,12):
        for num in (1,den-1):
            for count in (1,3,7,17,29):
                for aq0 in (Q(-1),Q(0),Q(-2,7)):
                    want=Q(0)
                    for n in range(1,count):
                        u=Q((n*num)%den,den)
                        want+=(n*(u*u-u+Q(1,6))-aq0*(u**3-Q(3,2)*u*u+u/2)/3)*Q(2,3)**n
                    got=scalar.scalar(num,den,count,aq0,lambda c:Q(2,3)**c,Q)
                    ck(got==want,'exact_small_literal_scalar_sum')
    original={(r['stage'],r['j']):r for r in old['selected_nodes']}
    desired=[('new_left',j) for j in range(-26300,-25900)]+[
             ('signed_cutoff_difference',j) for j in range(-25900,-25658)]
    ck(len(original)==642 and set(original)==set(desired),'exact_original_642_node_partition')
    E424=jet.Evaluator(2**424+1,A,S);E416=jet.Evaluator(2**416+1,A,S)
    rows=[];total=arb(0);parts={}
    for name,first,last in (('new_left',-26300,-25901),('signed_cutoff_difference',-25900,-25659)):
        subtotal=arb(0)
        for j in range(first,last+1):
            T=(arb(j)/90).exp()
            def at(k):return scalar.scalar(A,S,2**k+1,aa,lambda c:(-c*T).exp(),arb,lambda c:(-c*T).expm1())
            v=at(424)
            if name=='signed_cutoff_difference':v-=at(416)
            v*=T**3/2
            ck(v.is_finite() and v.rad()<arb('1e-900'),'fresh_directed_node_precision')
            ck(arb(original[name,j]['value']).contains(v),'original_node_contains_reacquisition')
            encoded=st(v)
            ck(arb(encoded).contains(v),'outward_node_serialization')
            if j in (first,last,(first+last)//2):
                other=jet.extract(E424.flattened(T),aa)
                if name=='signed_cutoff_difference':other-=jet.extract(E416.flattened(T),aa)
                other*=T**3/2
                ck(other.overlaps(v) and abs(other-v)<arb('1e-850'),'separate_seven_jet_control')
            rows.append({'stage':name,'j':j,'coordinate':str(Q(j,90)),
                         'unweighted_value':encoded,'current_weight':'1/360'})
            subtotal+=v
        parts[name]=st(subtotal);total+=subtotal
        print(json.dumps({'stage':name,'nodes':last-first+1,'seconds':time.perf_counter()-start}),flush=True)
    correction=total/90;current=total/360
    ck(arb(old['correction']).contains(correction),'original_functional_contains_reacquisition')
    ck(correction.rad()<arb('1e-900'),'complete_functional_precision')
    ck(arb(st(correction)).contains(correction),'outward_functional_serialization')
    ck(current.overlaps(correction/4),'two_interlaces_quarter_weight')
    out={'scope':'independent exact historical R593 scalar reevaluation',
         'program_sha256':sha(Path(__file__)),'input_sha256':FIXED,
         'original_source_sha256':sha(ROOT/'r593/refined_source.json'),
         'dependency_sha256':{p:sha(ROOT/p) for p in ('r501/review/scalar_flatten.py','r501/flattened_laplace.py')},
         'bits':4096,'K_bits':424,'old_K_bits':416,'node_count':642,'nodes':rows,'parts':parts,
         'original_correction':st(correction),'original_correction_radius':st(correction.rad(),180),
         'current_quarter_correction':st(current),'current_quarter_radius':st(current.rad(),180),
         'old_correction_radius':st(arb(old['correction']).rad(),180),
         'owner_r661_outputs_read':False,'physical_realization_verified':False,'Lean_acceptance_claimed':False,
         'assertions':dict(COUNT),'total_assertions':sum(COUNT.values()),'seconds':time.perf_counter()-start}
    (HERE/'independent_reacquisition.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('original_correction_radius','current_quarter_radius','old_correction_radius','total_assertions','seconds')},indent=2),flush=True)

if __name__=='__main__':main()
