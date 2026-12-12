"""Sharp bounded-array, fixed-original-prefix-sum tail envelopes.

Requires Python >=3.12 and python-flint. All paths are relative to this file.
Universal prefix budgets, physical realization and actual-root membership
remain hypotheses. No Lean acceptance or arithmetic extremizer is claimed.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CHECKS = Counter()

def ck(v, name):
    assert v, name
    CHECKS[name] += 1

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rd(path):
    return json.loads((ROOT / path).read_text())

def aa(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator

def out(x, digits=650):
    return x.str(digits, more=True)

def d(n):
    return Q(1, n*n) - Q(1, (n+1)**2)

def maximum(a, b, cap, total):
    assert 0 <= a < b and cap >= 0 and abs(total) <= (b-a)*cap
    if cap == 0:
        return Q(0)
    mass = (b-a + total/cap) / 2
    k = mass.numerator // mass.denominator
    alpha = mass - k
    W = Q(1, (a+1)**2) - Q(1, (b+1)**2)
    return cap * (2*(Q(1, (a+1)**2)-Q(1, (a+k+1)**2))
                  + 2*alpha*d(a+k+1) - W)

def envelope(a, b, cap, total):
    return -maximum(a, b, cap, -total), maximum(a, b, cap, total)

def median(a, b, cap, total):
    m = (a+b+1)//2
    c = d(m)
    D = (Q(1, (a+1)**2)+Q(1, (b+1)**2)-Q(2, (m+1)**2)
         + (a+b-2*m)*c)
    return c*total, cap*D

def saving_bounds(a, b, cap, total):
    """Exact second-difference bounds for even-length blocks, including saturation."""
    assert (b-a) % 2 == 0 and cap > 0
    m = (b-a)//2
    delta = abs(total)/(2*cap)
    j = delta.numerator//delta.denominator
    alpha = delta-j
    charge = delta*delta + alpha*(1-alpha)
    lo = 6*cap*charge/(a+m+j+2)**4
    hi = 6*cap*charge/max(a+1, a+m-j)**4
    return lo, hi

def finite_tests():
    # Exact arbitrary bounded ORIGINAL prefixes: both Abel endpoints are retained.
    for a in range(3):
      for r in range(1, 7):
        b=a+r
        for cap in [Q(1), Q(3, 2)]:
          for raw in product([-1, 0, 1], repeat=r):
            x=[cap*v for v in raw]
            S=sum(x, Q(0)); lo,hi=envelope(a,b,cap,S)
            val=sum((d(a+i+1)*v for i,v in enumerate(x)), Q(0))
            ck(lo<=val<=hi, 'arbitrary_bounded_array_exact_sum')
            mc,mr=median(a,b,cap,S)
            ck(mc-mr<=lo<=hi<=mc+mr, 'sharp_relaxation_inside_median')
            u=[x[0]]+[x[i]-x[i-1] for i in range(1,r)]
            actual=sum((u[i]/(a+i+1)**2 for i in range(r)), Q(0))
            ck(actual==x[-1]/(b+1)**2+val, 'original_finite_Abel_both_endpoints')
          for numerator in range(-4*r,4*r+1):
            S=cap*Q(numerator,4);lo,hi=envelope(a,b,cap,S)
            t=(r+S/cap)/2;k=t.numerator//t.denominator;alpha=t-k
            y=[Q(1) if i<k else alpha if i==k else Q(0) for i in range(r)]
            extremizer=[cap*(2*v-1) for v in y]
            ck(sum(extremizer,Q(0))==S, 'fractional_fill_exact_sum')
            ck(sum((d(a+i+1)*v for i,v in enumerate(extremizer)),Q(0))==hi,
               'sharp_maximum_attained_in_box')
            mc,mr=median(a,b,cap,S)
            ck(mc-mr<=lo<=hi<=mc+mr, 'fractional_fill_median_containment')
            if r%2==0:
                low,high=saving_bounds(a,b,cap,S)
                ck(low<=mr-(hi-lo)/2<=high, 'finite_quadratic_saving_bounds')
        ck(envelope(a,b,Q(0),Q(0))==(0,0), 'zero_cap_boundary')
    # Complete rational-phase infinite tails, including nonzero B2 mean and signed B3.
    ctx.prec=512
    for A,S in [(1,5),(2,7),(5,13)]:
      mu=Q(1,6*S*S);X=[Q(0)];Z=[Q(0)]
      for n in range(1,S+1):
        t=Q(n*A%S,S)
        X.append(X[-1]+t*t-t+Q(1,6)-mu)
        Z.append(Z[-1]+t**3-Q(3,2)*t*t+t/2)
      cap=max(map(abs,X));zcap=max(map(abs,Z))
      ck(X[-1]==Z[-1]==0, 'periodic_zero_centered_prefixes')
      def x(n):return X[n%S]
      def z(n):return Z[n%S]
      K=1;cuts=[1,2,3,4,5,7,9];last=cuts[-1]
      low=high=Q(0)
      for a,b in zip(cuts,cuts[1:]):
        lo,hi=envelope(a,b,cap,sum((x(n) for n in range(a+1,b+1)),Q(0)))
        low+=lo;high+=hi
      for coeff in [Q(-2,3),Q(0),Q(5,7)]:
        fixed=-x(K)/(K+1)**2+coeff*z(K)/(3*(K+1)**3)
        rem=mu/K+cap/(last+1)**2+abs(coeff)*zcap/(3*(K+1)**3)
        actual=arb(0)
        for j in range(1,S+1):
          n=K+j;t=Q(n*A%S,S)
          b2=t*t-t+Q(1,6);b3=t**3-Q(3,2)*t*t+t/2
          actual+=aa(b2)*arb(2).zeta(aa(Q(n,S)))/S**2
          actual-=aa(coeff*b3/3)*arb(3).zeta(aa(Q(n,S)))/S**3
        ck(aa(fixed+low-rem)<actual<aa(fixed+high+rem), 'complete_Hurwitz_tail')

def main():
    finite_tests();ctx.prec=60000
    old=rd('r757/u_split_moment.json');inp=rd('r519/input.json')
    ck(sha(ROOT/'r519/input.json')=='a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7','original_input_hash')
    for p,h in old['dependency_sha256'].items():
        ck(sha(ROOT/p)==h, 'fixed_inherited_inputs')
    C=Q(old['local_budget']['C2']);C3=Q(old['local_budget']['C3'])
    g2=Q(old['global_budget']['C2']);g3=Q(old['global_budget']['C3'])
    K,Pcut,B=2**496,2**500,2**512
    coeff=Q(int(inp['a_num']),int(inp['a_den']));Sden=int(inp['S'])
    mu=Q(1,6*Sden*Sden);values={k:Q(v) for k,v in old['moments_exact'].items()}
    fixed=-values['X_K']/(K+1)**2+coeff*values['Z_K']/(3*(K+1)**3)
    remaining=mu/K+C*(Q(1,(Pcut+1)**2)-Q(1,(B+1)**2))+g2/(B+1)**2
    remaining+=abs(coeff)/3*(C3*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+g3/(B+1)**3)
    lo=hi=fixed;rows=[];medcenter=fixed;medrad=remaining
    for block in old['blocks']:
        a,b=int(block['a']),int(block['b']);total=Q(block['sum_exact'])
        low,high=envelope(a,b,C,total);mc,mr=median(a,b,C,total)
        ck(mc==Q(block['weight'])*total and mr==C*Q(block['variation']), 'unchanged_median_block')
        ck(mc-mr<low<high<mc+mr, 'actual_sharp_block_strict_containment')
        lowgain,highgain=saving_bounds(a,b,C,total)
        gain=mr-(high-low)/2
        ck(lowgain<=gain<=highgain, 'actual_exact_quadratic_saving_bounds')
        medcenter+=mc;medrad+=mr;lo+=low;hi+=high
        rows.append({'a':str(a),'b':str(b),'sum_exact':str(total),'lower':str(low),'upper':str(high),
                     'center':str((low+high)/2),'radius':str((high-low)/2),
                     'saving':str(gain),'center_shift':str((low+high)/2-mc),
                     'saving_lower_bound':str(lowgain),'saving_upper_bound':str(highgain),
                     'mean_ratio':out(aa(total/(C*(b-a))))})
    pc,pr=Q(old['intersection_center_exact']),Q(old['intersection_radius_exact'])
    ck((pc,pr)==(medcenter,medrad), 'complete_previous_interval_exact')
    lo-=remaining;hi+=remaining
    ck(pc-pr<lo<hi<pc+pr, 'new_complete_interval_strictly_nests')
    center,radius=(lo+hi)/2,(hi-lo)/2
    # Rebuild the original consumer, replacing only the one composite occurrence.
    base=rd('r751/right128.json');heads=old['all_retained_centers'].copy();radii=old['all_retained_radii'].copy()
    hs,rs=old['replaced_slots']['head'],old['replaced_slots']['composite_radius']
    ck(len(heads)==len(radii)==len(old['all_twenty_original_components'])==20, 'all_twenty_occurrences')
    fixedrad=sum((arb(v).upper() for v in [base['retained_two_suppliers']['increment_strip_discretization'],base['LEFT1088_remainder_retained'],base['selected_complete_remainder'],base['serialization_surcharge_retained']]),arb(0))
    heads[hs]=out(arb(base['signed_head'])+aa(center));radii[rs]=out((fixedrad+aa(radius)).upper())
    ck(all(heads[i]==old['all_retained_centers'][i] for i in range(20) if i!=hs), 'nineteen_other_signed_heads')
    ck(all(radii[i]==old['all_retained_radii'][i] for i in range(20) if i!=rs), 'nineteen_other_radii')
    source=sum(map(arb,heads),arb(0))+arb(0,sum((arb(v).upper() for v in radii),arb(0)).upper())
    sm,phy,cc=rd('r519/smooth.json'),rd('r558/joint_supplier.json'),rd('r611/native_child.json')['centers'][-1]
    q,q0=int(cc['q']),int(cc['qprev']);u0q=Q(*map(int,cc['r']))*q
    ck(u0q.denominator==1, 'chart_numerator_integral')
    U0=int(u0q);U1,rem=divmod(U0*q0+1,q)
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*q0==1 and P*E-R0*D==-1 and min(D,E)>0, 'full_original_chart')
    def x(v):return (P*v+R0)/(D*v+E)
    x0=x(Q(1));yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained']);wc=arb(sm['original_window_coordinate'])
    dd=aa(x0-yc);ck(Y.rad()<1 and -1<wc+Y*dd<1 and 2/Y<arb(1)/2, 'reference_same_window')
    ck(sm['smooth_floor_places']==4037, 'full_smooth_floor')
    scale=10**4037
    smooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(v).upper() for v in sm['Green_error_components']),arb(0)).upper())
    transport=abs(dd)*(arb(31)/2-abs(dd).log())
    level=smooth-source+Y*dd+arb(0,green)+arb(0,transport.upper())
    mlo,mhi,eps=Y-1-5/Y,Y+1+5/Y,arb('1e-300')
    ck(arb(1)/2-mlo<eps.log(), 'uniform_exterior_transport_debit')
    anchors=[]
    for v in [Q(5091,10000),Q(10201,20000),Q(20403,40000),Q(509,1000),Q(5101,10000)]:
        pt=x(v);delta=pt-x0;ds=aa(delta);omega=ds*(arb(3)/2-ds.log())
        ck(delta==(1-v)/((D*v+E)*(D+E))>0, 'full_denominator_displacement')
        ck(-1<wc+Y*aa(pt-yc)<1 and 0<ds<arb(1)/2, 'anchor_same_window')
        low=level.lower()+mlo*ds-omega-eps;high=level.upper()+mhi*ds+omega+eps
        arg=(1000*pt+1)/(2001*pt+2)
        anchors.append({'v':str(v),'lower':out(low.lower()),'upper':out(high.upper()),
                        'physical_denominator':str(pt.denominator),'Hphys_denominator':str(arg.denominator)})
    ck(arb(anchors[0]['lower'])>0 and arb(anchors[2]['upper'])<0, 'retained_stronger_band_passes')
    ck(arb(anchors[1]['upper'])>0, 'requested_upper_not_certified')
    deps=['r757/u_split_moment.py','r757/u_split_moment.json','r519/input.json','r751/right128.json','r519/smooth.json','r558/joint_supplier.json','r611/native_child.json']
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),'dependency_sha256':{p:sha(ROOT/p) for p in deps},
            'blocks':rows,'prior_center_exact':str(pc),'prior_radius_exact':str(pr),'remaining_radius_exact':str(remaining),
            'intersection_bounds_exact':list(map(str,[lo,hi])),'intersection_center_exact':str(center),'intersection_radius_exact':str(radius),
            'center':out(aa(center)),'radius':out(aa(radius)),'saving':out(aa(pr-radius)),
            'saving_percent':out(aa(100*(pr-radius)/pr)),'center_shift':out(aa(center-pc)),
            'all_twenty_original_components':old['all_twenty_original_components'],'all_retained_centers':heads,'all_retained_radii':radii,
            'replaced_slots':old['replaced_slots'],'complete_parent_level_bounds':[out(level.lower()),out(level.upper())],
            'anchor_rows':anchors,'requested_band':['5091/10000','10201/20000'],'requested_upper_certified':False,
            'retained_conditional_band':['5091/10000','20403/40000'],'new_cutoffs':0,'new_log_grid_nodes':0,
            'literal_N':old['literal_N'],'gap_barrier_retained':old['gap_barrier_retained'],
            'both_original_equations_retained':True,'both_actual_roots_same_W_required':True,
            'universal_prefix_validity_verified':False,'physical_realization_verified':False,
            'fresh_supplier_to_current_Lean_linkage_verified':False,'Lean_acceptance_claimed':False,
            'arithmetic_extremizer_realizability_claimed':False,'original_pair_excluded':False,
            'shift61_used':False,'verified_milestone_delta':0,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values())}
    (HERE/'fixed_sum_envelope.json').write_text(json.dumps(result,indent=2)+'\n')
    print('CHECKS',result['total_checks'],'SAVING_PERCENT',aa(100*(pr-radius)/pr).str(35),flush=True)
    print('CENTER',aa(center).str(40),'RADIUS',aa(radius).str(40),flush=True)
    print('LEVEL',level.lower().str(40),level.upper().str(40),flush=True)
    for row in anchors:print('ANCHOR',row['v'],arb(row['lower']).str(30),arb(row['upper']).str(30),flush=True)

if __name__ == '__main__':
    main()
