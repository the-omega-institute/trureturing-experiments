"""Signed original-prefix global Dirichlet tail and full physical consumer.

Universal prefix, infinite physical and analytic suppliers are hypotheses.
Exact finite computations and directed enclosures do not claim Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, gcd
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()
def ck(p, key):
    assert p, key
    C[key] += 1
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p): return json.loads((ROOT/p).read_text())
def aa(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator
def st(v,n=220): return v.str(n,more=True)
def load(name,p):
    spec=spec_from_file_location(name,ROOT/p)
    m=module_from_spec(spec);spec.loader.exec_module(m)
    return m
def outward(v,n=650):
    text=st(v,n)
    if arb(text).contains(v): return text
    allowance=max(v.rad(),abs(v.mid())*arb(10)**(2-n)).upper()
    for _ in range(8):
        text=st(v+arb(0,allowance),n)
        if arb(text).contains(v): return text
        allowance*=2
    raise ArithmeticError('outward cumulative head')

mom=load('mom752','r535/centered_tail.py')
def prefixes(A,S,K):
    """Original n=1,...,K, with integer residue powers, no shifted prefix."""
    M,depth=mom.floor_moments(K,A,A,S)
    powers={0:K}
    for j in range(1,4):
        powers[j]=sum(comb(j,i)*(-S)**i*A**(j-i)
                      *sum(comb(j-i,l)*M[l,i] for l in range(j-i+1))
                      for i in range(j+1))
        ck(powers[j]>=0,'nonnegative_exact_residue_power')
    B2=Q(powers[2],S*S)-Q(powers[1],S)+Q(K,6)
    B3=Q(powers[3],S**3)-Q(3*powers[2],2*S*S)+Q(powers[1],2*S)
    return B2-Q(K,6*S*S),B3,depth

def finite_controls():
    for S in range(2,18):
      for A in range(1,S):
       if gcd(A,S)!=1: continue
       for K in [0,1,S-1,S,S+3,2*S+1]:
        X,Z,_=prefixes(A,S,K)
        b=[];c=[]
        for n in range(1,K+1):
            t=Q(n*A%S,S)
            b.append(t*t-t+Q(1,6)-Q(1,6*S*S))
            c.append(t**3-Q(3,2)*t*t+t/2)
        ck(X==sum(b,Q(0)) and Z==sum(c,Q(0)),
           'original_B2_B3_prefixes_bruteforce')
        for seq in [b,c]:
            pref=[Q(0)]
            for v in seq: pref.append(pref[-1]+v)
            for k in sorted(set([0,K//2,max(0,K-1)])):
             for p in [2,3]:
              if k>=K: continue
              lhs=sum((seq[n-1]/n**p for n in range(k+1,K+1)),Q(0))
              rhs=pref[K]/K**p-pref[k]/(k+1)**p
              rhs+=sum((pref[n]*(Q(1,n**p)-Q(1,(n+1)**p))
                        for n in range(k+1,K)),Q(0))
              ck(lhs==rhs,'finite_Abel_both_original_endpoints')

def main():
    finite_controls()
    ctx.prec=60000
    inp,old=rd('r519/input.json'),rd('r751/right128.json')
    ck(sha(ROOT/'r519/input.json')==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'literal_original_input')
    ck(sha(ROOT/'r751/right128.py')==old['program_sha256'],
       'inherited_RIGHT128_program_identity')
    for p,hsh in old['dependency_sha256'].items():
        ck(sha(ROOT/p)==hsh,'inherited_direct_mathematical_input_identity')
    A,S,K,B=int(inp['A']),int(inp['S']),2**496,2**512
    theta=Q(A,S);mu=Q(1,6*S*S)
    a=Q(int(inp['a_num']),int(inp['a_den']))
    yc=Q(int(inp['y_num']),int(inp['y_den']))
    ck(gcd(A,S)==1 and yc%1==theta and K<B<S,
       'original_phase_cutoffs_and_rational_mean')
    ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,
       'literal_full_physical_coefficient')
    X,Z,depth=prefixes(A,S,K)
    disc=load('disc752','r563/denominator_discrepancy.py')
    loc,glob=disc.budget(theta,B),disc.budget(theta,S-1)
    C2,C3,g2,g3=loc['C2'],loc['C3'],glob['C2'],glob['C3']
    ck(abs(X)<=C2 and abs(Z)<=C3,'actual_K_endpoint_in_original_budget')
    center=-X/(K+1)**2+a*Z/(3*(K+1)**3)
    safe=mu/K+C2/(K+1)**2+2*g2/(B+1)**2
    safe+=abs(a)/3*(C3/(K+1)**3+2*g3/(B+1)**3)
    sharp=mu/K+C2*(Q(1,(K+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2
    sharp+=abs(a)/3*(C3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)
    oldglobal=arb(old['retained_two_suppliers']['full_infinite_source_tail']).upper()
    ck(0<sharp<safe,'complete_telescoping_radius_improves_safe_radius')
    ck(aa(abs(center)+safe)<oldglobal,
       'signed_global_tail_nested_in_inherited_symmetric_tail')
    print('ORIGINAL_ENDPOINTS',st(aa(X),30),st(aa(Z),30),'DEPTH',depth,flush=True)
    print('CENTER',st(aa(center),35),'SAFE',st(aa(safe),35),'SHARP',st(aa(sharp),35),flush=True)
    # Full global tail is a sub-supplier of the one composite occurrence.
    heads=old['all_retained_centers'].copy();radii=old['all_retained_radii'].copy()
    ck(len(heads)==len(radii)==20 and heads.count(old['signed_head'])==1
       and radii.count(old['new_composite_radius'])==1,'all_twenty_original_occurrences')
    head=arb(old['signed_head'])+aa(center)
    headtext=outward(head)
    heads[heads.index(old['signed_head'])]=headtext
    fixed=sum((arb(v).upper() for v in [
        old['retained_two_suppliers']['increment_strip_discretization'],
        old['LEFT1088_remainder_retained'],old['selected_complete_remainder'],
        old['serialization_surcharge_retained']]),arb(0))
    ck(abs(fixed+oldglobal-arb(old['new_composite_radius']))<arb('1e-470'),
       'complete_inherited_composite_rebuilt')
    newcomp=(fixed+aa(sharp)).upper()
    radii[radii.index(old['new_composite_radius'])]=st(newcomp)
    unchanged=old['all_retained_centers'].copy();unchanged.remove(old['signed_head'])
    ck(all(heads.count(v)==old['all_retained_centers'].count(v) for v in unchanged),
       'every_other_signed_head_multiplicity_retained')
    unchanged=old['all_retained_radii'].copy();unchanged.remove(old['new_composite_radius'])
    ck(all(radii.count(v)==old['all_retained_radii'].count(v) for v in unchanged),
       'every_other_radius_multiplicity_retained')
    second=rd('r748/second_right2357.json')
    ck(second['signed_new_head'] in heads and second['complete_strict_remainder'] in radii,
       'native_second_right2357_complete_tail_retained')
    ck(old['LEFT1088_head_retained'] in heads,
       'LEFT1088_original_signed_head_retained')
    def source(hs,rs):
        return sum(map(arb,hs),arb(0))+arb(0,sum((arb(v).upper() for v in rs),arb(0)).upper())
    before_source=source(old['all_retained_centers'],old['all_retained_radii'])
    after_source=source(heads,radii)
    ck(before_source.contains(after_source),'complete_source_nests_with_physical_sign')
    sm,phy,cc=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);U0=Q(*map(int,cc['r']))*q
    ck(U0.denominator==1,'integer_original_chart_numerator')
    U0=int(U0);U1,rem=divmod(U0*q0+1,q)
    D60,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R0*D60==-1 and min(D60,E)>0,
       'original_decreasing_chart_full_denominators')
    def x(v):
        v=Q(v);return (P*v+R0)/(D60*v+E)
    x0=x(1);Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    d=aa(x0-yc);sc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*d<1 and 2/Y<arb(1)/2,
       'reference_in_original_common_window')
    ck(sm['smooth_floor_places']==4037,'full_smooth_floor_precision')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),
              sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(d)*(arb(31)/2-abs(d).log())
    def level(s):return smooth-s+Y*d+arb(0,green)+arb(0,transport.upper())
    before,val=level(before_source),level(after_source)
    for got,saved in zip([before.lower(),before.upper()],old['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'full_R751_physical_endpoints_reproduced')
    ck(before.contains(val) and val<0,'full_source_subtraction_nesting')
    m,M,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-m<eps.log(),'complete_exterior_transport_penalty')
    rows=[]
    for v in map(Q,['1013/2000','81/160','253/500','101/200','1/2','81/158',
                    '21/41','20/39','31/61','41/81','51/101','101/201',
                    '127/250','23/45','45/88','51/100','511/1000']):
        point=x(v);delta=point-x0;ds=aa(delta);coord=sc+Y*aa(point-yc)
        ck(delta==(1-v)/((D60*v+E)*(D60+E))>0,'full_original_chart_displacement')
        ck(0<ds<arb(1)/2 and -1<coord<1,'anchor_in_same_original_window')
        om=ds*(arb(3)/2-ds.log())
        lo,hi=val.lower()+m*ds-om-eps,val.upper()+M*ds+om+eps
        # The safe radius independently supplies a slightly wider complete cap.
        safehi=hi+aa(safe-sharp)
        ck(abs((before.upper()+M*ds+om+eps)-hi
               -aa(center)-oldglobal+aa(sharp))<arb('4e-305'),
           'physical_subtraction_center_and_radius_change')
        if v==Q(1013,2000):ck(lo>0,'retained_requested_positive_exterior_sign')
        if v==Q(21,41):ck(safehi<0,'requested_negative_exterior_sign_even_safe_radius')
        if v==Q(127,250):ck(lo>0,'stronger_positive_exterior_sign')
        if v==Q(45,88):ck(safehi<0,'stronger_negative_exterior_sign_even_safe_radius')
        arg=(1000*point+1)/(2001*point+2)
        ck(point.denominator==D60*v.numerator+E*v.denominator,
           'literal_reduced_physical_denominator')
        rows.append({'v':str(v),'uniform_right_lower':st(lo.lower()),
                     'uniform_left_upper':st(hi.upper()),'safe_uniform_left_upper':st(safehi.upper()),
                     'window_coordinate':st(coord),'physical_displacement':st(ds),
                     'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator)})
    width=Q(21,41)-Q(1013,2000)
    ck(width==Q(467,82000)>0,'exact_requested_conditional_band_width')
    deps=['r519/input.json','r751/right128.py','r751/right128.json',
          'r535/centered_tail.py','r563/denominator_discrepancy.py',
          'r519/smooth.json','r558/joint_supplier.json','r611/native_child.json','r748/second_right2357.json']
    out={'scope':'conditional signed genuine global K496 tail, no new log-grid nodes',
         'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
         'trureturing_input_commit':'805cb53efdb89830c4c8da05fb24ea4c6c5f0551',
         'K_bits':496,'B_bits':512,'new_log_grid_nodes':0,'moment_euclidean_depth':depth,
         'original_X_K':str(X),'original_Z_K':str(Z),'mean':str(mu),
         'prefix_C2B':str(C2),'prefix_C3B':str(C3),'global_g2':str(g2),'global_g3':str(g3),
         'signed_center_exact':str(center),'signed_center':st(aa(center),650),
         'safe_complete_radius':st(aa(safe)),'telescoped_complete_radius':st(aa(sharp)),
         'inherited_global_radius':st(oldglobal),'new_composite_radius':st(newcomp),
         'global_center_added_to_RIGHT128_head':headtext,
         'RIGHT128_original_head_retained':old['signed_head'],
         'all_twenty_original_components':old['all_twenty_original_components'],
         'all_retained_centers':heads,'all_retained_radii':radii,
         'complete_parent_level_bounds':[st(val.lower()),st(val.upper())],'anchor_rows':rows,
         'conditional_chart_band':['1013/2000','21/41'],'conditional_band_width':str(width),
         'stronger_conditional_chart_band':['127/250','45/88'],
         'stronger_conditional_band_width':str(Q(45,88)-Q(127,250)),
         'literal_N':'ceil(1/(2Delta))','gap_barrier_retained':old['gap_barrier_retained'],
         'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,
         'both_anchored_errors_retained':True,'universal_prefix_validity_verified':False,
         'physical_source_realization_verified':False,'Lean_acceptance_claimed':False,
         'original_pair_excluded':False,'shift61_used':False,'verified_milestone_delta':0,
         'checks':dict(C),'total_checks':sum(C.values())}
    (HERE/'global_endpoint.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CHECKS',out['total_checks'],'PARENT',*[arb(v).str(30) for v in out['complete_parent_level_bounds']],flush=True)
    for row in rows:print(row['v'],arb(row['uniform_right_lower']).str(24),arb(row['uniform_left_upper']).str(24),flush=True)

if __name__=='__main__':main()
