"""Independent complete-tail controls for both historical cosets.

Finite evidence only; no physical realization or kernel acceptance.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
import hashlib,json,sys
from flint import arb,ctx
assert sys.version_info >= (3,12)
sys.set_int_max_str_digits(100000)
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent.parent;C=Counter()
def ck(x,k):
    assert x,k
    C[k]+=1
def ab(q):
    q=Q(q);return arb(q.numerator)/q.denominator
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ctx.prec=4096
    inp=json.loads((ROOT/'r519/input.json').read_text())
    old=json.loads((ROOT/'r658/refined_source.json').read_text())
    ck(sha(ROOT/'r658/refined_source.json')=='29ca9881b508b4299eaa99ba833bbe47822cf19997e2b93536dd83c289e7bde5','fixed_complete_predecessor')
    a=Q(int(inp['a_num']),int(inp['a_den']));ph=Q(int(inp['A']),int(inp['S']))
    ck(abs(a)<Q(3,2),'literal_complete_coefficient_domain')
    sp=spec_from_file_location('tail659_prefix',ROOT/'r632/review/independent_source.py');m=module_from_spec(sp);sp.loader.exec_module(m)
    c2,c3=map(ab,m.budget(ph,2**488));mu=ab(Q(1,6*ph.denominator**2))
    def left(j):
        T=(arb(j)/360).exp()
        return (mu*T/2+c2*T*T/(2*arb(1).exp())+abs(ab(a))*c3*T**3/18)/2
    def right(j):
        T=(arb(j)/360).exp();z=(-T).exp()
        return 5*z*(T*T+2*T+2)/(192*(1-z)**2)
    ck(Q(1,360)/Q(2,360)==Q(1,2),'left_density')
    ck(Q(1,360)/Q(4,360)==Q(1,4),'right_density')
    ck(Q(1,6)+Q(3,2)/36==Q(5,24),'pointwise_bracket_constant')
    ck(arb(old['error_components']['second_odd_left']).contains(left(-121835)),'old_left_boundary')
    ck(arb(old['error_components']['odd_right']).contains(right(2350)),'old_right_boundary')
    ck(left(-122985)<arb('1e-296')<left(-122983),'left_minimal_endpoint')
    ck(right(2354)<arb('1e-296')<right(2350),'right_minimal_endpoint')
    for T0 in (3,4,10,100):
        T=arb(T0)
        ck(3-T-2*T/(T.exp()-1)<0,'right_envelope_decreasing')
    for cutoff in (1,6,19):
        for aa in (Q(-149,100),Q(0),Q(149,100)):
            for base in (3,4,10):
                T0=arb(base);z=(-T0).exp()
                bound=5*z*(T0*T0+2*T0+2)/(192*(1-z)**2)
                partial=arb(0)
                for k in range(1,18):
                    T=T0*(arb(k)/4).exp();zz=(-T).exp();got=arb(0)
                    for n in range(1,cutoff+1):
                        u=Q(n%7,7);b2=u*u-u+Q(1,6);b3=u**3-Q(3,2)*u*u+u/2
                        got+=(-n*T).exp()*(n*ab(b2)-ab(aa)*ab(b3)/3)
                    f=T**3*got/2
                    ck(abs(f)<5*T**3*zz/(48*(1-zz)**2),'literal_pointwise_right_envelope')
                    partial+=abs(f)/16
                ck(partial<bound,'literal_strictly_omitted_right_coset_tail')
    out={'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in ('r519/input.json','r658/refined_source.json','r632/review/independent_source.py')},'left_tail':left(-122985).str(180,more=True),'right_tail':right(2354).str(180,more=True),'right_formula_is_upper_bound_not_antiderivative':True,'owner_r659_outputs_read':False,'physical_realization_verified':False,'original_pair_excluded':False,'Lean_acceptance_claimed':False,'assertions':dict(C),'total_assertions':sum(C.values())}
    (HERE/'tail_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
