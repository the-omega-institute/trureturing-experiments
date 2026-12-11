"""Independent second interlaced-grid derivation and literal-node checks.

No r645 owner artifact is an input. Finite checks do not verify infinite
physical reconstruction, original-pair exclusion or Lean/kernel acceptance.
Python >=3.12 and python-flint are required.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import math
import sys
import time
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNTS = Counter()
FIXED = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path): return json.loads((ROOT/path).read_text())
def ab(q):
    q = Q(q)
    return arb(q.numerator)/q.denominator
def st(x, digits=650): return x.str(digits, more=True)
def load(name, path):
    spec = spec_from_file_location(name, ROOT/path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def bern(z, degree):
    z -= math.floor(z)
    return z*z-z+Q(1,6) if degree == 2 else z**3-Q(3,2)*z*z+z/2


def direct(t, phase, K, aa):
    return t**3/2*sum(((-n*t).exp()*(n*ab(bern(n*phase,2))
        -aa*ab(bern(n*phase,3))/3) for n in range(1,K+1)), arb(0))


def left_primitive(T, mu, c2, c3, aa):
    return mu*T/2+c2*T*T/(2*arb(1).exp())+abs(aa)*c3*T**3/18


def right_primitive(T):
    return 5*(-T).exp()*(T*T+2*T+2)/(48*(1-(-T).exp())**2)


def finite_checks():
    ctx.prec=1024
    jets=load('ind645_small_jets','r501/flattened_laplace.py')
    old_review=load('ind645_prefix','r643/review/independent_half_grid.py')
    for phase,K in [(Q(1,7),6),(Q(5,13),12),(Q(11,19),18),(Q(22,37),36)]:
        aa=ab(Q(-2,7)); h=arb(1)/8; M,R=7,11
        mu=arb(1)/(6*phase.denominator**2)
        c2,c3=map(ab,old_review.prefix_budget(phase,K))
        ev=jets.Evaluator(K+1,phase.numerator,phase.denominator)
        values={}
        for j in range(-2*M,2*R+1):
            t=(j*h).exp()
            value=direct(t,phase,K,aa)
            ck(value.overlaps(jets.extract(ev.flattened(t),aa)*t**3/2),
               'small_literal_source_equals_seven_jet')
            values[j]=value
        whole=h*sum(values.values(),arb(0))
        even=2*h*sum((values[2*j] for j in range(-M,R+1)),arb(0))
        odd=h*sum((values[j] for j in range(-2*M+1,2*R,2)),arb(0))
        ck(whole.overlaps(even/2+odd),'exact_complete_even_odd_partition')
        lo,hi=-2*M+1,2*R-1
        ll,rr=arb(0),arb(0)
        for offset in range(1,25):
            t=((lo-2*offset)*h).exp()
            value=direct(t,phase,K,aa)
            majorant=mu*t/2+c2*t*t/arb(1).exp()+abs(aa)*c3*t**3/6
            ck(abs(value)<majorant,'actual_left_node_obeys_complete_prefix_majorant')
            ll += h*abs(value)
            t=((hi+2*offset)*h).exp()
            value=direct(t,phase,K,aa)
            majorant=5*t**3*(-t).exp()/(48*(1-(-t).exp())**2)
            ck(t>3 and abs(value)<majorant,'actual_right_node_obeys_complete_universal_majorant')
            rr += h*abs(value)
        ck(ll<left_primitive((lo*h).exp(),mu,c2,c3,aa)/2,
           'following_intervals_bound_complete_left_odd_tail')
        ck(rr<right_primitive((hi*h).exp())/2,
           'preceding_intervals_bound_complete_right_odd_tail')
    # Exact rational geometric tail, with the finite endpoint and full rest.
    for q in (Q(1,5),Q(4,7),Q(17,19)):
        for k in (1,9,64):
            a=Q(2,7);d=1-q
            alltail=q**(k+1)*((k+1)/(6*d)+q/(6*d*d)+a/(24*d))
            cutoff=k+23
            first=sum((q**n*(Q(n,6)+a/24) for n in range(k+1,cutoff+1)),Q(0))
            rest=q**(cutoff+1)*((cutoff+1)/(6*d)+q/(6*d*d)+a/(24*d))
            ck(first+rest==alltail and rest>0,'exact_complete_adaptive_n_tail')
    # A coarse-grid source tail lives outside both parity sums, hence weight one.
    full_source=Q(3,7); old_grid=Q(5,11);new_odd=Q(2,13)
    ck(full_source+old_grid/2+new_odd>full_source/2+old_grid/2+new_odd,
       'countermodel_forbidden_halving_of_full_source')
    # Deleting inherited odd omissions by reusing their keys loses a real debit.
    inherited_odd=Q(1,17);new_odd=Q(1,19)
    ck(inherited_odd/2+new_odd>new_odd,'countermodel_overwriting_prior_odd_omission')


def native_checks():
    ctx.prec=3072
    inp,old=read('r519/input.json'),read('r643/refined_source.json')
    ck(sha(ROOT/'r519/input.json')==old['input_sha256']==FIXED,'literal_original_input_hash')
    ck(sha(ROOT/'r643/refined_source.json')=='85856d04064637bc7363c6f37b824404a1d3676b1d02807f0370e06f77188278',
       'fixed_complete_first_interlace')
    ck((old['K_bits'],old['B_bits'],old['left'],old['right'],old['h'])==
       (488,504,60312,1176,'1/180'),'exact_old_bank_and_cutoffs')
    A,S=int(inp['A']),int(inp['S']); phase=Q(A,S)
    aq=Q(int(inp['a_num']),int(inp['a_den']));aa=ab(aq)
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(yc%1==phase and aq==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))),
       'original_phase_and_full_moving_coefficient')
    prefix=load('ind645_native_prefix','r643/review/independent_half_grid.py')
    c2,c3=map(ab,prefix.prefix_budget(phase,2**488))
    mu,h=arb(1)/(6*arb(S)**2),arb(1)/360
    lo,hi=-2*old['left']+1,2*old['right']-1
    ck((lo,hi,(hi-lo)//2+1)==(-120623,2351,61488),'complete_second_odd_bank')
    TL,TR=(lo*h).exp(),(hi*h).exp()
    secondleft=left_primitive(TL,mu,c2,c3,aa)/2
    secondright=right_primitive(TR)/2
    d=3*arb.pi()/8
    strip_norm=arb(5)/(6*d.cos()**3)
    ck(strip_norm<24,'two_actual_integrated_strip_norms_below_twentyfour')
    disc=24/((2*arb.pi()*d/h).exp()-1)
    ck(TR>3 and 3/TR-1-2/(TR.exp()-1)<0,'complete_right_envelope_decreases_at_boundary')
    transformed={}
    ck(len(old['error_components'])==18,'all_eighteen_prior_positive_obligations')
    for key,value in old['error_components'].items():
        ck(arb(value)>0,'every_prior_obligation_positive')
        transformed[key]=value if key=='source' else st(disc if key=='discretization' else arb(value)/2)
        if key not in ('source','discretization'):
            ck(arb(transformed[key]).contains(arb(value)/2),'half_every_genuine_old_grid_debit')
    transformed['second_odd_left']=st(secondleft)
    transformed['second_odd_right']=st(secondright)
    ck(transformed['source']==old['error_components']['source'],'full_infinite_source_tail_byte_exact')
    ck(set(old['error_components'])<set(transformed) and len(transformed)==20,
       'all_old_odd_debits_retained_with_two_distinct_new_ones')
    analytic=sum((arb(v).upper() for v in transformed.values()),arb(0))
    evmod=load('ind645_native_jets','r501/flattened_laplace.py')
    full=evmod.Evaluator(2**488+1,A,S)
    samples=[]
    for j in (lo,-120001,-119001,-90001,-60001,-20001,-2001,-1,1,1177,hi):
        t=(j*h).exp()
        literal=evmod.extract(full.flattened(t),aa)*t**3/720
        ck(j%2==1 and literal.is_finite() and literal.rad()<arb('1e-500'),
           'literal_full_K_second_odd_node')
        bits=0
        while bits<488 and not arb(2**bits)*t>=1024:bits+=8
        k=2**bits
        partial=literal if bits==488 else evmod.extract(evmod.Evaluator(k+1,A,S).flattened(t),aa)*t**3/720
        tail=arb(0)
        if bits<488:
            q,d0=(-t).exp(),-(-t).expm1()
            tail=t**3/720*(-(k+1)*t).exp()*((k+1)/(6*d0)+q/(6*d0*d0)+abs(aa)/(24*d0))
        ck((partial+arb(0,tail.upper())).overlaps(literal),
           'adaptive_literal_finite_n_enclosure_agrees_with_full_K')
        samples.append({'j':j,'literal_K488_weighted_value':st(literal),
                        'adaptive_bits':bits,'finite_n_tail':st(tail)})
    return {'input_sha256':FIXED,'old_source_sha256':sha(ROOT/'r643/refined_source.json'),
       'K_bits':488,'B_bits':504,'h':'1/360','first_odd_j':lo,'last_odd_j':hi,
       'new_signed_nodes':61488,'error_components':transformed,'analytic_radius':st(analytic),
       'integrated_two_boundary_norm':st(strip_norm),'selected_nodes':samples,
       'even_finite_carrier':st(arb(old['finite_grid'])/2),
       'even_finite_radius':st((arb(old['finite_grid'])/2).rad()),
       'reverse_conversion_explicit_radius':old['reverse_conversion_explicit_radius']}


def physical_chart():
    native=read('r611/native_child.json');center=native['centers'][-1]
    q,q0=int(center['q']),int(center['qprev'])
    p0=int(Q(*map(int,center['r']))*q);p1=(p0*q0+1)//q
    B=5*q+q0;H=Q(34*q+7*q0,B)
    p6,d6=5317*p0+1093*p1,5317*q+1093*q0
    p7,d7=5784*p0+1189*p1,5784*q+1189*q0
    ck(p1*q-p0*q0==1 and p7*d6-p6*d7==1,'same_positive_physical_chart')
    phys=lambda T:Q(p7*T+p6,d7*T+d6)
    tt=lambda T:Q(161*T+148,(62+161*H)*T+57+148*H)
    parentT=Q(47,19);D=47*d7+19*d6;p=47*p7+19*p6;inv=42*d7+17*d6
    ck(phys(parentT)==Q(p,D) and p*inv%D==1,'literal_parent_and_modular_inverse')
    ck(Q(p,D)==Q(372871*p0+76650*p1,372871*q+76650*q0),'actual_parent_X_76650_372871')
    ck((len(str(D)),len(str(((1000*Q(p,D)+1)/(2001*Q(p,D)+2)).denominator)))==(1461,4096),
       'both_full_original_physical_denominators')
    for eps in (Q(-1,1000),Q(-1,10000),Q(1,10000),Q(1,1000)):
        ss=D*D*(phys(parentT+eps)-Q(p,D))
        ck(ss==361*eps/(1+Q(19*d7,D)*eps),'complete_both_sides_displacement')
        ck(Q(inv,D)+1/ss==Q(17,19)+1/(361*eps),'complete_both_sides_reciprocal_phase')
    for lo,hi in [(Q(2473,1000),Q(2474,1000)),(Q(2474,1000),Q(2475,1000))]:
        gap=phys(hi)-phys(lo)
        N=(gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        ck(gap>0 and hi-lo==gap*(d7*lo+d6)*(d7*hi+d6),'same_original_gap_full_denominators')
        ck(tt(hi)-tt(lo)==B*B*gap,'same_original_t_gap')
        ck(Q(1,2)<=N*gap<1,'literal_original_N')
    return {'parent_T':str(parentT),'parent_native_w':'76650/372871',
            'positive_physical_orientation':True,'physical_denominator_digits':1461,
            'original_H_denominator_digits':4096}


if __name__=='__main__':
    started=time.perf_counter();finite_checks();out=native_checks();out['physical_chart']=physical_chart()
    out.update(program_sha256=sha(Path(__file__)),
       dependency_sha256={p:sha(ROOT/p) for p in ('r501/flattened_laplace.py','r643/review/independent_half_grid.py')},
       assertions=dict(COUNTS),total_assertions=sum(COUNTS.values()),seconds=time.perf_counter()-started,
       owner_r645_artifacts_read=False,full_odd_acquisition_complete=False,
       physical_realization_verified=False,original_pair_excluded=False,Lean_acceptance_claimed=False)
    (HERE/'second_grid_independent.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:out[k] for k in ('total_assertions','analytic_radius','integrated_two_boundary_norm','seconds')},indent=2),flush=True)
