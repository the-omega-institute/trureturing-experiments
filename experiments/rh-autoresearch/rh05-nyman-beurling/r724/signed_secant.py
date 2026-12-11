"""Finite signed Bernoulli secants and the actual rational-cusp obstruction.

Exact finite identities and directed physical inequalities support a written
infinite-series argument. No enormous cutoff is enumerated or Lean proof claimed.
"""
from collections import Counter
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
C = Counter()

def ck(p, label):
    assert p, label
    C[label] += 1

def floor(q):
    return q.numerator // q.denominator

def frac(q):
    return q-floor(q)

def bern(q):
    u=frac(q)
    return u*u-u+Q(1, 6)

def ceil(q):
    return -floor(-q)

def ab(q):
    q=Q(q)
    return arb(q.numerator)/q.denominator

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def rd(p):
    return json.loads((ROOT/p).read_text())

def signed_head(y, d):
    N=ceil(1/(2*d))
    ck(Q(1,2)<=N*d<1, 'literal_N_and_physical_gap')
    H=Q(0)
    direct=Q(0)
    cross=Q(0)
    crossings=0
    for n in range(1,N+1):
        u,v=frac(n*y),frac(n*(y+d))
        k=floor(n*(y+d))-floor(n*y)
        ck(k in (0,1), 'at_most_one_crossing_in_literal_N_head')
        bdiff=(bern(n*(y+d))-bern(n*y))/(n*n*d)
        formula=(2*u-1)/n+d-2*k*v/(n*n*d)
        ck(bdiff==formula, 'exact_signed_term_including_integer_seams')
        ck(2*k*v/(n*n*d)>=0, 'negative_crossing_correction_retained')
        direct+=bdiff
        H+=(2*u-1)/n
        cross+=2*k*v/(n*n*d)
        crossings+=k
    ck(direct==H+N*d-cross, 'exact_same_pair_finite_N_identity')
    rem=Q(0)
    for n in range(N+1,N+34):
        term=(bern(n*(y+d))-bern(n*y))/(n*n*d)
        ck(abs(term)<=1/(4*n*n*d), 'complete_tail_term_range_bound')
        rem+=term
    ck(abs(rem)<=1/(4*N*d), 'finite_extension_inside_complete_tail_cap')
    return {'N':N,'crossings':crossings,'head':str(direct),
            'tail_radius':str(1/(4*N*d))}

def finite_diagnostics():
    rows=[]
    for b in [2,3,5,7,11]:
        for a in [-2*b-1,-1,0,1,b-1,b,b+1]:
            for d in [Q(1,11),Q(2,17),Q(1,32)]:
                rows.append(signed_head(Q(a,b),d))
    # An endpoint is an integer exactly; a crossing has zero correction
    # only for that particular endpoint, not for the other head terms.
    for n in range(1,33):
        d=Q(1,4*n)
        rows.append(signed_head(Q(1,n)-d,d))
    ck(any(r['crossings'] for r in rows), 'nonzero_crossing_cases_exercised')
    cusp=[]
    for b in range(2,14):
        for a in range(1,b):
            if gcd(a,b)!=1:
                continue
            coeff=[Q(1) if n%b==0 else 2*frac(Q(n*a,b))-1
                   for n in range(1,b+1)]
            ck(sum(coeff)==1, 'rational_period_sum_is_one')
            partial=Q(0)
            for s in coeff:
                partial+=s-Q(1,b)
                ck(abs(partial)<=b, 'centered_period_partial_sums_bounded')
            for J in [2,4,11,32]:
                d=Q(1,b*J)
                K=floor(1/(b*d))
                ck(K==J and d<=Q(1,2*b), 'auxiliary_K_does_not_replace_N')
                head=Q(0)
                weighted=Q(0)
                harmonic=Q(0)
                for n in range(1,K+1):
                    s=Q(1) if n%b==0 else 2*frac(Q(n*a,b))-1
                    direct=(bern(Q(n*a,b))-bern(n*(Q(a,b)-d)))/(n*n*d)
                    ck(direct==s/n-d, 'rational_left_cusp_exact_head')
                    head+=direct
                    weighted+=s/n
                    harmonic+=Q(1,n)
                ck(head==weighted-K*d, 'cusp_quadratic_term_kept')
                ck(abs(weighted-harmonic/b)<=b, 'Abel_complete_centered_head_bound')
                cap=1/(4*K*d)
                err=arb(3)*b/2+((2*arb(b)).log()+1)/b
                predicted=(1/ab(d)).log()/b
                ck(abs(ab(head)-predicted)+ab(cap)<err,
                   'explicit_logarithmic_cusp_complete_radius')
                tail=Q(0)
                for n in range(K+1,K+49):
                    tail+=(bern(Q(n*a,b))-bern(n*(Q(a,b)-d)))/(n*n*d)
                ck(abs(tail)<=cap, 'cusp_tail_extension_inside_infinite_cap')
                cusp.append({'a':a,'b':b,'K':K,'head':str(head),
                             'complete_tail_cap':str(cap)})
    return {'finite_pairs':len(rows),'cusp_pairs':len(cusp),
            'finite_crossing_count':sum(r['crossings'] for r in rows),
            'sample_secant':rows[0],'sample_cusp':cusp[-1]}

def physical_instance():
    ctx.prec=60000
    prev=rd('r723/left_window.json')
    point=rd('r721/signed_cutoff_tail.json')
    src=rd('r696/refined_source.json')
    ck(prev['conditional_original_pair_side'].startswith('0 < l < h <'),
       'surviving_original_band_retained')
    names=list(src['error_components'])
    ck(len(names)==20 and names==prev['twenty_component_names'],
       'all_twenty_occurrences_retained')
    ck(prev['both_original_equations_retained'] and prev['both_anchored_errors_retained']
       and prev['full_denominators_retained'] and not prev['shift61_used'],
       'same_original_contract_retained')
    native=rd('r611/native_child.json')['centers'][-1]
    q,q0=int(native['q']),int(native['qprev'])
    U0=Q(*map(int,native['r']))*q
    ck(U0.denominator==1, 'original_native_numerator')
    U0=int(U0)
    U1,rem=divmod(U0*q0+1,q)
    ck(rem==0 and U1*q-U0*q0==1, 'unimodular_full_chart')
    D,E=166884076*q+34305871*q0,2768313*q+569074*q0
    P,R=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(D>0 and E>0 and P*E-R*D==-1, 'full_chart_negative_orientation')
    x=lambda v:(P*Q(v)+R)/(D*Q(v)+E)
    l,vmax=Q(1,2),Q(3,4)
    r,edge=x(l),x(vmax)
    reach=r-edge
    ck(reach==(vmax-l)/((D*l+E)*(D*vmax+E))>0,
       'exact_physical_room_for_same_chart_pair')
    ck(vmax<1-Q(1,2**14), 'strictly_inside_surviving_band')
    b=r.denominator
    ck(b>=2 and len(str(b))==1464, 'physical_rational_denominator_retained')
    ck(len(str(((1000*r+1)/(2001*r+2)).denominator))==4099,
       'physical_A_denominator_retained')
    Y=arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    M=Y+1+5/Y
    m=Y-1-5/Y
    ck(Y.rad()<1 and m>0 and M<arb('5e2631'), 'absolute_precision_original_slopes')
    data=rd('r519/input.json')
    yc=Q(int(data['y_num']),int(data['y_den']))
    sc=arb(rd('r519/smooth.json')['original_window_coordinate'])
    for endpoint in [r,edge]:
        coord=sc+Y*ab(endpoint-yc)
        ck(-arb('.072')<coord<-arb('.071'), 'whole_rational_subinterval_inside_W')
    # d=exp(-J), J=10^4100 is a mathematical real, kept symbolically.
    # Arb never constructs exp(-J), N, or an enormous rational denominator.
    J=10**4100
    logroom=-(ab(reach)).log()
    log2b=(2*arb(b)).log()
    ck(logroom<10000 and log2b<10000 and J>10000,
       'symbolic_gap_fits_chart_and_cusp_domain')
    B=arb(prev['retained_gap_barrier'])
    ck(arb(J)>B, 'symbolic_gap_satisfies_inherited_barrier')
    lower=(arb(J)-log2b)/b-arb(3)*b/2-arb(1)/b
    ck(lower>M and lower>arb('1e2635'), 'actual_source_secant_exceeds_smooth_upper_slope')
    displacement=ab(r-x(1))
    omega=displacement*(arb(3)/2-displacement.log())
    flo,fhi=map(arb,point['complete_parent_level_bounds'])
    anchor_lo=flo+m*displacement-omega
    anchor_hi=fhi+M*displacement+omega
    ck(anchor_lo<0<anchor_hi, 'actual_witness_level_remains_unresolved')
    return {'actual_rational_numerator_sha256':hashlib.sha256(str(r.numerator).encode()).hexdigest(),
            'actual_rational_denominator':str(b),
            'physical_denominator_digits':[1464,4099],
            'rational_chart_coordinate':str(l),'upper_chart_limit':str(vmax),
            'exact_room_sha256':hashlib.sha256(str(reach).encode()).hexdigest(),
            'negative_log_physical_room':logroom.str(90,more=True),
            'log_two_denominator':log2b.str(90,more=True),
            'symbolic_gap':'exp(-10^4100)',
            'literal_N':'ceil(1/(2Delta)) = ceil(exp(10^4100)/2) for this illustrative pair',
            'symbolic_gap_not_materialized':True,
            'cusp_secant_directed_lower_bound':lower.str(90,more=True),
            'smooth_upper_slope':M.str(90,more=True),
            'actual_rational_F_level_transport_bounds':[
                anchor_lo.lower().str(90,more=True),anchor_hi.upper().str(90,more=True)],
            'all_twenty_original_components':src['error_components'],
            'retained_complete_point_bounds':point['complete_parent_level_bounds'],
            'both_original_equations_retained_as_target':True,
            'illustrative_pair_claimed_to_be_original_roots':False,
            'both_anchored_errors_retained':True,'full_denominators_retained':True,
            'gap_barrier':prev['retained_gap_barrier'],'shift61_used':False}

def main():
    ctx.prec=512
    diagnostics=finite_diagnostics()
    physical=physical_instance()
    deps=['r723/left_window.json','r721/signed_cutoff_tail.json',
          'r696/refined_source.json','r611/native_child.json','r519/input.json',
          'r519/smooth.json','r558/joint_supplier.json']
    out={'scope':'written exact complete-series secant and actual rational-cusp obstruction',
         'diagnostics':diagnostics,'physical':physical,
         'dependency_sha256':{p:sha(ROOT/p) for p in deps},
         'program_sha256':sha(Path(__file__)),
         'checks':dict(C),'total_checks':sum(C.values()),
         'uniform_all_pairs_shortcut_refuted':True,'original_pair_excluded':False,
         'physical_source_realization_verified':False,'Lean_acceptance_claimed':False}
    (HERE/'signed_secant.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'total_checks':out['total_checks'],'diagnostics':diagnostics,
        'physical_secant_lower_bound':physical['cusp_secant_directed_lower_bound'],
        'smooth_upper_slope':physical['smooth_upper_slope']},indent=2))

if __name__=='__main__':
    main()
