"""Independent complete two-, three-, and four-block ORIGINAL-prefix review.

For w(n)=n^-2 and d(n)=w(n)-w(n+1), retain K=2^496,
L=2^497,J=2^498 and acquire exact original moments at M=2^499,P=2^500.
The blocks are (K,L],(L,J],(J,M],(M,P]; the budget boundary B=2^512
is unchanged. With original u_n=B2({nA/S})-mu, mu=1/(6S^2),
X_N=sum u_n,V_N=sum n*u_n, each block sum is exactly
S_ab=(b+1)X_b-(a+1)X_a-(V_b-V_a).
The coefficient c_ab=d(floor((a+1+b)/2)) and absolute-kernel norm are
D_ab=(a+1)^-2+(b+1)^-2-2(m+1)^-2+(a+b-2m)c_ab.
Splitting on the two sides of m proves this formula for either parity.

The complete B2 center is -X_K/(K+1)^2+sum c_ab*S_ab.
Its complete conditional radius is C2B*(sum D_ab+(Q+1)^-2-(B+1)^-2)
+g2*(B+1)^-2, where Q is the final block endpoint. Keep the complete
B3 center a_phys*Z_K/(3*(K+1)^3), its complete radius
abs(a_phys)/3*(C3B*((K+1)^-3-(B+1)^-3)+g3*(B+1)^-3), and mu/K.
These bound ORIGINAL prefixes; they never reset a prefix at K or at a block.

Both finite Abel forms retain their endpoints:
sum_(K<n<=B) (H_n-H_(n-1))*n^-p
= -H_K/(K+1)^p+H_B/(B+1)^p+sum_(K<n<=B) H_n*d_p(n)
= -H_K/(K+1)^p+H_B/B^p+sum_(K<n<B) H_n*d_p(n).
The infinite continuation cancels H_B in the first form. The residual on
a block is sum H_n*(d(n)-c); outside the selected blocks the positive
differences telescope. A whole-tail bound is abs(center)+radius, whereas
only the centered error radius replaces the original source subradius.

Complete two-, three-, and four-block intervals are intersected before full
physical reconstruction. F=smooth-source reverses source endpoints. All20
source occurrences, the original full4037-place smooth floor, all Green
errors, Y/reference transport, RIGHT128, LEFT1088, both left cosets,
RIGHT2356, secondRIGHT2357 and full rational decreasing chart are retained.
Universal prefix bounds, original physical realization, source commit linkage,
and both actual roots' membership/equations in the same convex W remain
premises. This executable certificate is not Lean acceptance, RH, or pair
exclusion. No current-round producer source, result, or notes are read.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, gcd
from pathlib import Path
import hashlib
import json
import sys
import time

from flint import arb, ctx

assert sys.version_info[:2] == (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
assert HERE == ROOT/'r755/review'
sys.path.insert(0, str(ROOT/'r535/review'))
from floor_moment_stack import moment_stack, memo

CHECKS = Counter()
READS = {'r535/review/floor_moment_stack.py', 'r535/review/euler_review.py',
         'r752/review/original_prefix_review.py','r753/review/block_moment_review.py',
         'r754/review/block_moment_review.py','r754/review/block_moment_review.json'}
FIXED_COMMIT = 'c9039a84b1ed33fe769894385b157748e635f2c2'
EXPECTED_INPUT = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'

def ck(value, label):
    assert value, label
    CHECKS[label] += 1

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rd(path):
    assert path.startswith(('r751/', 'r519/', 'r558/', 'r611/', 'r563/')) or path in ('r752/global_endpoint.json','r753/review/block_moment_review.json','r754/review/block_moment_review.json')
    READS.add(path)
    return json.loads((ROOT/path).read_text())

def aa(value):
    q = Q(value)
    return arb(q.numerator)/q.denominator

def outward(value, digits=650):
    for j in range(9):
        v = value if j == 0 else value+arb(0, max(value.rad(), abs(value.mid())*arb(10)**(3-digits)).upper()*2**j)
        text = v.str(digits, more=True)
        if arb(text).contains(value):
            return text
    raise ArithmeticError('outward serialization')

def exact_endpoint(value, direction):
    endpoint = value.lower() if direction == 'lower' else value.upper()
    ck(endpoint.is_exact(), 'exact_Arb_endpoint_serialization')
    return str(Q(str(endpoint.fmpq())))

def interval_record(lower, upper):
    ck(lower <= upper, 'ordered_directed_interval')
    return {'lower': outward(lower.lower()), 'upper': outward(upper.upper()),
            'lower_exact': exact_endpoint(lower, 'lower'),
            'upper_exact': exact_endpoint(upper, 'upper')}

def b2(r):
    return r*r-r+Q(1, 6)

def b3(r):
    return r**3-Q(3, 2)*r*r+r/2

def M(p, r, N, A, shift, S):
    ck(0 <= p and 0 <= r and p+r <= 3, 'floor_moment_total_degree_at_most_three')
    return moment_stack(p, r, N, A, shift, S)

def remainder_sum(A, S, N, degree, weighted=False):
    """Sum r_n^degree, or n*r_n^degree, for n=1..N using i=n-1."""
    ck(degree+int(weighted) <= 3, 'remainder_moment_total_degree_at_most_three')
    result = Q(0)
    for nf in range(degree+1):
        for ni in range(degree-nf+1):
            nc = degree-nf-ni
            coef = comb(degree, nf)*comb(degree-nf, ni)*(-S)**nf*A**(ni+nc)
            value = M(ni, nf, N, A, A, S)
            if weighted:
                value += M(ni+1, nf, N, A, A, S)
            result += coef*value
    ck(result.denominator == 1, 'integer_exact_remainder_moment')
    return result

def original_moments(A, S, N):
    powers = [remainder_sum(A, S, N, d) for d in range(4)]
    weighted = [remainder_sum(A, S, N, d, True) for d in range(3)]
    mu = Q(1, 6*S*S)
    X = powers[2]/S**2-powers[1]/S+N*(Q(1, 6)-mu)
    V = weighted[2]/S**2-weighted[1]/S+Q(N*(N+1), 2)*(Q(1, 6)-mu)
    Z = powers[3]/S**3-Q(3, 2)*powers[2]/S**2+powers[1]/(2*S)
    ck(powers[0] == N and weighted[0] == Q(N*(N+1), 2), 'unweighted_and_weighted_degree_zero')
    return {'N': N, 'X': X, 'V': V, 'Z': Z, 'remainder_powers': powers,
            'weighted_remainder_powers': weighted}

def serial_moments(record):
    return {k: list(map(str, v)) if isinstance(v, list) else str(v) for k,v in record.items()}

def d(n, p=2):
    return Q(1, n**p)-Q(1, (n+1)**p)

def abs_kernel(K, L):
    assert 1 <= K < L
    m = (K+1+L)//2
    c = d(m)
    absolute = Q(1, (K+1)**2)-2*Q(1, (m+1)**2)+Q(1, (L+1)**2)+(L+K-2*m)*c
    ck(absolute >= 0, 'nonnegative_exact_absolute_kernel')
    return m, c, absolute

def block_sum(K, L, hK, hL, vK, vL):
    return (L+1)*hL-(K+1)*hK-(vL-vK)

def finite_abel(H, K, B, p):
    direct = sum(((H[n]-H[n-1])/n**p for n in range(K+1, B+1)), Q(0))
    left = -H[K]/(K+1)**p
    endpoint1 = left+H[B]/(B+1)**p+sum((H[n]*d(n,p) for n in range(K+1,B+1)), Q(0))
    endpoint2 = left+H[B]/B**p+sum((H[n]*d(n,p) for n in range(K+1,B)), Q(0))
    ck(direct == endpoint1 == endpoint2, 'both_finite_Abel_original_endpoints')
    return {'p': p, 'direct_exact': str(direct), 'K_boundary_exact': str(left),
            'Bplus1_boundary_exact': str(H[B]/(B+1)**p),
            'B_boundary_exact': str(H[B]/B**p)}

def enclosure(A, S, a, K, L, B, local, glob, krec, lrec):
    mu = Q(1, 6*S*S)
    sKL = block_sum(K, L, krec['X'], lrec['X'], krec['V'], lrec['V'])
    m, c, absolute = abs_kernel(K, L)
    abel_center = -krec['X']/(K+1)**2+a*krec['Z']/(3*(K+1)**3)
    center = abel_center+c*sKL
    parts = {'rational_mean': mu/K,
             'block_centered_kernel': local['C2']*absolute,
             'remaining_local_original_B2': local['C2']*(Q(1,(L+1)**2)-Q(1,(B+1)**2)),
             'global_original_B2': glob['C2']/(B+1)**2,
             'complete_original_B3': abs(a)/3*(local['C3']*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+glob['C3']/(B+1)**3)}
    ck(all(v >= 0 for v in parts.values()), 'nonnegative_requested_radius_parts')
    radius = sum(parts.values(), Q(0))
    prior_radius = mu/K+local['C2']*(Q(1,(K+1)**2)-Q(1,(B+1)**2))+glob['C2']/(B+1)**2
    prior_radius += abs(a)/3*(local['C3']*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+glob['C3']/(B+1)**3)
    lo0, hi0 = abel_center-prior_radius, abel_center+prior_radius
    lo1, hi1 = center-radius, center+radius
    lo, hi = max(lo0,lo1), min(hi0,hi1)
    ck(lo <= hi, 'nonempty_exact_signed_intersection')
    ck(lo0 <= lo <= hi <= hi0 and lo1 <= lo <= hi <= hi1, 'intersection_endpoint_orientation')
    return {'m':m,'c':c,'absolute_kernel':absolute,'S_KL':sKL,'abel_center':abel_center,
            'block_center':center,'radius_parts':parts,'block_radius':radius,
            'prior_radius':prior_radius,'prior_interval':(lo0,hi0),'block_interval':(lo1,hi1),
            'intersection':(lo,hi),'intersection_center':(lo+hi)/2,'intersection_radius':(hi-lo)/2}

def two_block_enclosure(A,S,a,K,L,J,B,local,glob,krec,lrec,jrec):
    first=enclosure(A,S,a,K,L,B,local,glob,krec,lrec)
    slj=block_sum(L,J,lrec['X'],jrec['X'],lrec['V'],jrec['V'])
    m,c,D=abs_kernel(L,J)
    center=first['block_center']+c*slj
    parts={'rational_mean':Q(1,6*S*S*K),
           'first_block_centered_kernel':local['C2']*first['absolute_kernel'],
           'second_block_centered_kernel':local['C2']*D,
           'remaining_local_original_B2':local['C2']*(Q(1,(J+1)**2)-Q(1,(B+1)**2)),
           'global_original_B2':glob['C2']/(B+1)**2,
           'complete_original_B3':first['radius_parts']['complete_original_B3']}
    radius=sum(parts.values(),Q(0))
    ck(all(v>=0 for v in parts.values()),'nonnegative_all_six_complete_radius_parts')
    ck(radius==first['block_radius']+local['C2']*(D+Q(1,(J+1)**2)-Q(1,(L+1)**2)),'exact_second_block_radius_replacement')
    lo0,hi0=first['intersection'];lo1,hi1=center-radius,center+radius
    lo,hi=max(lo0,lo1),min(hi0,hi1)
    ck(lo<=hi,'second_block_nonempty_exact_intersection')
    ck(lo0<=lo<=hi<=hi0 and lo1<=lo<=hi<=hi1,'second_block_intersection_endpoint_orientation')
    result=first.copy()
    result.update({'first_block':first,'S_LJ':slj,'second_m':m,'second_c':c,'second_absolute_kernel':D,
                   'block_center':center,'radius_parts':parts,'block_radius':radius,
                   'prior_radius':first['intersection_radius'],'prior_interval':(lo0,hi0),
                   'block_interval':(lo1,hi1),'intersection':(lo,hi),
                   'intersection_center':(lo+hi)/2,'intersection_radius':(hi-lo)/2})
    return result

def second_block_fixtures(budget):
    ctx.prec=512; examples=[]
    for A,S in [(1,7),(2,11),(5,13),(7,17),(11,23),(13,31)]:
      mu=Q(1,6*S*S);H=[Q(0)];Z=[Q(0)];V=[Q(0)]
      for n in range(1,3*S+1):
        t=Q(n*A%S,S);u=b2(t)-mu
        H.append(H[-1]+u);Z.append(Z[-1]+b3(t));V.append(V[-1]+n*u)
      K,L,J,B=1,3,5,S-1
      loc,glob=budget(Q(A,S),B),budget(Q(A,S),S-1)
      for a in [Q(-2,3),Q(0),Q(5,7)]:
        rec=two_block_enclosure(A,S,a,K,L,J,B,loc,glob,*[original_moments(A,S,n) for n in (K,L,J)])
        ck(rec['S_LJ']==sum(H[L+1:J+1],Q(0)),'two_block_actual_second_prefix_sum')
        direct=arb(0)
        for j in range(1,S+1):
          n=K+j;t=Q(n*A%S,S)
          direct+=aa(b2(t))*arb(2).zeta(aa(Q(n,S)))/S**2
          direct-=aa(a*b3(t)/3)*arb(3).zeta(aa(Q(n,S)))/S**3
        for label in ('prior_interval','block_interval','intersection'):
          lo,hi=rec[label];ck(aa(lo)<direct<aa(hi),'two_block_complete_Hurwitz_'+label)
        examples.append({'A':A,'S':S,'K':K,'L':L,'J':J,'B':B,'a':str(a),'S_LJ':str(rec['S_LJ']),
                         'center':str(rec['block_center']),'radius':str(rec['block_radius']),
                         'intersection':list(map(str,rec['intersection'])),'actual':outward(direct)})
    return examples

def fixtures(budget):
    for N in range(8):
        for S in range(1,10):
            for A in (-3,0,1,4,17):
                for shift in (-2,0,3,S+1):
                    for p in range(4):
                        for r in range(4-p):
                            direct = sum((Q(i**p)*((A*i+shift)//S)**r for i in range(N)), Q(0))
                            ck(M(p,r,N,A,shift,S) == direct, 'floor_moments_literal_rational_bruteforce')
    for K in range(1,18):
        for L in range(K+1, K+19):
            m,c,absolute = abs_kernel(K,L)
            direct = sum((abs(d(n)-c) for n in range(K+1,L+1)), Q(0))
            ck(absolute == direct, 'absolute_kernel_explicit_split_vs_literal')
            ck(all(d(n)>=c for n in range(K+1,m+1)) and all(d(n)<c for n in range(m+1,L+1)), 'absolute_kernel_split_orientation')
    ctx.prec = 512
    examples = []
    for A,S in [(1,5),(2,7),(3,11),(5,13),(7,16),(13,31)]:
        mu=Q(1,6*S*S)
        H,Z,V = [Q(0)],[Q(0)],[Q(0)]
        for n in range(1,3*S+1):
            r=Q((n*A)%S,S)
            u=b2(r)-mu
            H.append(H[-1]+u); Z.append(Z[-1]+b3(r)); V.append(V[-1]+n*u)
        for N in (0,1,2,S-1,S,S+1,2*S,3*S):
            rec=original_moments(A,S,N)
            ck((rec['X'],rec['Z'],rec['V'])==(H[N],Z[N],V[N]), 'weighted_original_Bernoulli_prefixes_literal')
            rs=[Q((n*A)%S) for n in range(1,N+1)]
            ck(rec['remainder_powers']==[sum((r**p for r in rs),Q(0)) for p in range(4)], 'unweighted_remainder_powers_literal')
            ck(rec['weighted_remainder_powers']==[sum((n*r**p for n,r in enumerate(rs,1)),Q(0)) for p in range(3)], 'weighted_remainder_powers_literal')
        ck(H[S]==Z[S]==H[2*S]==Z[2*S]==0,'rational_period_centered_means')
        B=S-1; K=max(1,B//4); L=max(K+1,(K+B)//2)
        local=budget(Q(A,S),B); glob=budget(Q(A,S),S-1)
        for n in range(len(H)):
            ck(abs(H[n])<=glob['C2'] and abs(Z[n])<=glob['C3'],'small_fixture_original_prefix_budgets')
        for a in (Q(-2,3),Q(0),Q(5,7)):
            rec=enclosure(A,S,a,K,L,B,local,glob,original_moments(A,S,K),original_moments(A,S,L))
            ck(rec['S_KL']==sum(H[K+1:L+1],Q(0)),'exact_weighted_block_identity_literal')
            actual=arb(0)
            for j in range(1,S+1):
                n=K+j; r=Q((n*A)%S,S)
                actual+=aa(b2(r))*arb(2).zeta(aa(Q(n,S)))/S**2
                actual-=aa(a*b3(r)/3)*arb(3).zeta(aa(Q(n,S)))/S**3
            for name in ('prior_interval','block_interval','intersection'):
                lo,hi=rec[name]
                ck(aa(lo)<actual<aa(hi),'Hurwitz_zeta_complete_tail_'+name)
            examples.append({'A':A,'S':S,'K':K,'L':L,'B':B,'a':str(a),
                             'X_K':str(H[K]),'V_K':str(V[K]),'X_L':str(H[L]),'V_L':str(V[L]),
                             'Z_K':str(Z[K]),'S_KL':str(rec['S_KL']),
                             'block_center_exact':str(rec['block_center']),'block_radius_exact':str(rec['block_radius']),
                             'intersection_exact':list(map(str,rec['intersection'])),
                             'directed_complete_tail':outward(actual),
                             'finite_Abel':[finite_abel(H,K,B,2),finite_abel(Z,K,B,3)]})
    adversarial=[]
    K,L,B=2,6,10; cap=Q(3)
    shapes={'constant_positive':[cap]*(B+1),'opposite_after_K':[cap if n<=K else -cap for n in range(B+1)],
            'alternating':[cap*(-1)**n for n in range(B+1)],
            'kernel_sign':[Q(0) if n<=K else cap*(1 if d(n)>=d((K+1+L)//2) else -1) for n in range(B+1)]}
    for name,H in shapes.items():
        H[0]=Q(0)
        V=[Q(0)]
        for n in range(1,B+1): V.append(V[-1]+n*(H[n]-H[n-1]))
        m,c,absolute=abs_kernel(K,L)
        s=block_sum(K,L,H[K],H[L],V[K],V[L])
        ck(s==sum(H[K+1:L+1],Q(0)),'arbitrary_prefix_weighted_block_identity')
        residual=sum((H[n]*(d(n)-c) for n in range(K+1,L+1)),Q(0))
        ck(abs(residual)<=cap*absolute,'arbitrary_prefix_block_residual')
        finite=finite_abel(H,K,B,2)
        bound=cap*absolute+cap*(Q(1,(L+1)**2)-Q(1,(B+1)**2))
        direct=Q(finite['direct_exact'])
        center=-H[K]/(K+1)**2+c*s+H[B]/(B+1)**2
        ck(abs(direct-center)<=bound,'arbitrary_prefix_finite_full_bound_with_terminal')
        if name=='opposite_after_K':
            ck(abs(H[K+1]-H[K])>cap,'shifted_prefix_cap_counterexample')
            infinite=-2*cap/(K+1)**2
            wrong=cap/(K+1)**2
            ck(abs(infinite)>wrong,'reset_K_whole_tail_bound_counterexample')
            goodcenter=-H[K]/(K+1)**2+c*s
            goodradius=cap*absolute+cap/(L+1)**2
            ck(abs(infinite-goodcenter)<=goodradius,'original_prefix_bound_keeps_counterexample')
        if name=='kernel_sign': ck(residual==cap*absolute,'absolute_kernel_bound_sharp_arbitrary_prefix')
        adversarial.append({'name':name,'prefixes_exact':list(map(str,H)),'S_KL_exact':str(s),
                            'block_residual_exact':str(residual),'finite_Abel_p2':finite,
                            'finite_Abel_p3':finite_abel(H,K,B,3)})
    for first,second,want in [((Q(-3),Q(2)),(Q(-1),Q(4)),(Q(-1),Q(2))),
                              ((Q(1),Q(5)),(Q(0),Q(3)),(Q(1),Q(3))),
                              ((Q(-4),Q(-1)),(Q(-3),Q(0)),(Q(-3),Q(-1)))]:
        lo=max(first[0],second[0]);hi=min(first[1],second[1])
        ck((lo,hi)==want,'signed_interval_intersection_adversarial_orientation')
        ck((-hi,-lo)==(-want[1],-want[0]),'source_subtraction_reverses_interval_endpoints')
    return {'rational_complete_tail_fixtures':examples,'adversarial_arbitrary_prefixes':adversarial}

def physical_consumer(intersection, prior_interval):
    """Direct endpoints reproduce the permitted independent R752 helper's algebra.

    r751 already packages the original twenty occurrences. Do not open its older
    supplier dependencies: their literal serialized occurrences are preserved.
    """
    parent=rd('r751/right128.json')
    previous=rd('r752/global_endpoint.json')
    READS.add('r751/right128.py')
    ck(sha(ROOT/'r751/right128.py')==parent['program_sha256'],'r751_supplier_program_identity')
    for path,digest in parent['dependency_sha256'].items():
        if path.startswith(('r519/','r558/','r611/','r563/','r751/')):
            READS.add(path)
            ck(sha(ROOT/path)==digest,'permitted_direct_supplier_input_identity')
    heads,caps=parent['all_retained_centers'],parent['all_retained_radii']
    components=parent['all_twenty_original_components']
    ck(len(heads)==len(caps)==len(components)==20,'all_twenty_original_occurrences')
    ck(components==previous['all_twenty_original_components'],'r752_same_all_twenty_original_occurrences')
    composite_slot=caps.index(parent['new_composite_radius'])
    head_slot=heads.index(parent['signed_head'])
    ck(caps.count(parent['new_composite_radius'])==heads.count(parent['signed_head'])==1,'single_composite_and_signed_head_slots')
    ck(composite_slot==head_slot==19,'literal_original_composite_slot19')
    for i in range(20):
        if i!=19:
            ck(previous['all_retained_centers'][i]==heads[i] and previous['all_retained_radii'][i]==caps[i], 'r752_all_other_original_occurrences_literal')
    two=parent['retained_two_suppliers']
    ck(set(two)=={'full_infinite_source_tail','increment_strip_discretization'},'exact_two_composite_subsuppliers')
    fixed_terms={'increment_strip_discretization':two['increment_strip_discretization'],
                 'finite_serialization_surcharge':parent['serialization_surcharge_retained'],
                 'LEFT1088_complete_remainder':parent['LEFT1088_remainder_retained'],
                 'RIGHT128_complete_remainder':parent['selected_complete_remainder']}
    fixedrad=sum((arb(v).upper() for v in fixed_terms.values()),arb(0))
    oldtail=arb(two['full_infinite_source_tail']).upper()
    ck(abs(fixedrad+oldtail-arb(parent['new_composite_radius']))<arb('1e-470'),'all_composite_subsuppliers_reproduce_r751')
    ck(parent['total_head_terms']==128 and parent['last_head_j']==-120678 and parent['first_strict_remaining_j']==-120677,'literal_RIGHT128_complete_halfline')
    ck(heads.count(parent['LEFT1088_head_retained'])==1,'literal_LEFT1088_head_occurrence')
    loq,hiq=intersection
    center,radius=(loq+hiq)/2,(hiq-loq)/2
    ck(max(abs(loq),abs(hiq))==abs(center)+radius,'whole_tail_magnitude_distinct_from_centered_error')
    ck(aa(max(abs(loq),abs(hiq)))<oldtail,'whole_signed_intersection_inside_original_tail')
    newheads=heads.copy();newcaps=caps.copy()
    newheads[head_slot]=outward(arb(heads[head_slot])+aa(center))
    newcaps[composite_slot]=outward((fixedrad+aa(radius)).upper())
    ck(arb(newheads[head_slot]).contains(arb(heads[head_slot])+aa(center)),'signed_head_serialization_encloses_full_ball')
    for i in range(20):
        if i!=19:
            ck(newheads[i]==heads[i] and newcaps[i]==caps[i],'every_other_original_supplier_literal_with_multiplicity')
    ck(Counter(newheads)-Counter(heads)==Counter([newheads[19]]) and Counter(heads)-Counter(newheads)==Counter([heads[19]]),'exactly_one_signed_head_changed')
    ck(Counter(newcaps)-Counter(caps)==Counter([newcaps[19]]) and Counter(caps)-Counter(newcaps)==Counter([caps[19]]),'exactly_one_composite_radius_changed')
    def source_interval(hs,rs):
        rad=sum((arb(z).upper() for z in rs),arb(0)).upper()
        return sum((arb(z).lower() for z in hs),arb(0))-rad,sum((arb(z).upper() for z in hs),arb(0))+rad
    osl,osu=source_interval(heads,caps)
    sl,su=source_interval(newheads,newcaps)
    ck(osl<sl<su<osu,'source_intersection_replacement_nests')
    sm=rd('r519/smooth.json');phy=rd('r558/joint_supplier.json');inp=rd('r519/input.json')
    cc=rd('r611/native_child.json')['centers'][-1]
    q,qp=int(cc['q']),int(cc['qprev'])
    uq=Q(*map(int,cc['r']))*q
    ck(uq.denominator==1,'integer_original_chart_numerator')
    U0=uq.numerator;U1,rem=divmod(U0*qp+1,q)
    D60,E=166884076*q+34305871*qp,2768313*q+569074*qp
    P,R0=166884076*U0+34305871*U1,2768313*U0+569074*U1
    ck(rem==0 and U1*q-U0*qp==1 and P*E-R0*D60==-1 and min(D60,E)>0,'full_original_chart_decreasing_determinant')
    def x(v):
        return (P*v+R0)/(D60*v+E)
    x0=x(Q(1));yc=Q(int(inp['y_num']),int(inp['y_den']))
    Y=arb(phy['physical']['fresh_Y_ball_absolute_precision_retained'])
    ds0=aa(x0-yc);sc=arb(sm['original_window_coordinate'])
    ck(Y.rad()<1 and -1<sc+Y*ds0<1 and 2/Y<arb(1)/2,'reference_in_original_common_convex_W')
    ck(sm['smooth_floor_places']==4037 and sm['input_sha256']==EXPECTED_INPUT,'full_original_smooth_floor_and_input')
    scale=10**4037
    slo=aa(Q(int(sm['smooth_floor']),scale));shi=aa(Q(int(sm['smooth_floor'])+1,scale))
    green=max(arb(sm['complete_Green_error']).upper(),sum((arb(z).upper() for z in sm['Green_error_components']),arb(0)).upper())
    transport=(abs(ds0)*(arb(31)/2-abs(ds0).log())).upper()
    def level(ls,us):
        return slo-us+(Y*ds0).lower()-green-transport,shi-ls+(Y*ds0).upper()+green+transport
    olo,ohi=level(osl,osu);lo,hi=level(sl,su)
    # Validate the inherited use of arb(0,r) separately; its magnitude rounding
    # is not silently treated as a high precision endpoint.
    oldsource=sum(map(arb,heads),arb(0))+arb(0,sum((arb(z).upper() for z in caps),arb(0)).upper())
    oldsmooth=aa(Q(2*int(sm['smooth_floor'])+1,2*scale))+arb(0,(arb(1)/(2*scale)).upper())
    oldF=oldsmooth-oldsource+Y*ds0+arb(0,green)+arb(0,transport)
    for got,saved in zip((oldF.lower(),oldF.upper()),parent['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'r751_full_inherited_physical_endpoint_reproduced')
    ck(oldF.lower()<=olo and ohi<=oldF.upper(),'direct_original_interval_inside_inherited_ball')
    ck(abs(olo-oldF.lower())<arb('3e-305') and abs(ohi-oldF.upper())<arb('3e-305'),'inherited_magnitude_rounding_accounted')
    ck(olo<lo<hi<ohi,'physical_source_subtraction_nests')
    radgain=oldtail-aa(radius)
    ck(abs((lo-olo)-(-aa(center)+radgain))<arb('1e-470') and abs((hi-ohi)-(-aa(center)-radgain))<arb('1e-470'),'physical_interval_subtracts_signed_center_correct_orientation')
    # Reconstruct R752 as a check that full source and F consumers agree.
    oldcenter=(prior_interval[0]+prior_interval[1])/2;oldradius=(prior_interval[1]-prior_interval[0])/2
    ph=heads.copy();pr=caps.copy()
    ph[19]=outward(arb(heads[19])+aa(oldcenter));pr[19]=outward((fixedrad+aa(oldradius)).upper())
    pls,pus=source_interval(ph,pr);plo,phi=level(pls,pus)
    prevsource=sum(map(arb,previous['all_retained_centers']),arb(0))+arb(0,sum((arb(v).upper() for v in previous['all_retained_radii']),arb(0)).upper())
    prevF=oldsmooth-prevsource+Y*ds0+arb(0,green)+arb(0,transport)
    for got,saved in zip((prevF.lower(),prevF.upper()),previous['complete_parent_level_bounds'],strict=True):
        ck(abs(got-arb(saved))<arb('1e-470'),'r752_full_inherited_physical_endpoint_reproduced')
    ck(plo<=lo and hi<=phi,'intersection_physical_interval_nests_prior_direct_interval')
    slope_lower,slope_upper=Y-1-5/Y,Y+1+5/Y
    eps=aa(Q(1,10**300))
    ck(arb(1)/2-slope_lower<eps.log(),'full_exterior_uniform_correction_bound')
    anchors=list(map(Q,['2543/5000','319/625','5087/10000','10175/20000','1272/2500','5089/10000','509/1000','5103/10000','10205/20000','10204/20000','10203/20000']))
    rows=[];positive=[];negative=[]
    for v in anchors:
        point=x(v);disp=point-x0;h=aa(disp)
        ck(disp==(1-v)/((D60*v+E)*(D60+E))>0,'full_chart_exact_displacement_identity')
        wc=sc+Y*aa(point-yc)
        ck(0<h<arb(1)/2 and -1<wc<1,'anchor_in_same_original_convex_W')
        modulus=h*(arb(3)/2-h.log())
        lower=lo+slope_lower*h-modulus-eps
        upper=hi+slope_upper*h+modulus+eps
        sign=1 if lower>0 else -1 if upper<0 else 0
        if sign==1:positive.append(v)
        if sign==-1:negative.append(v)
        ck(point.denominator==D60*v.numerator+E*v.denominator,'literal_original_reduced_physical_denominator')
        arg=(1000*point+1)/(2001*point+2)
        # A single supplier removed at best can change width by twice its cap.
        rows.append({'v':str(v),'conditional_uniform_F':interval_record(lower,upper),'sign':sign,
                     'both_exterior_eps_charged_exact':'1/'+str(10**300),
                     'window_coordinate':outward(wc),'physical_point_exact':str(point),
                     'physical_displacement_exact':str(disp),'physical_displacement':outward(h),
                     'physical_denominator':str(point.denominator),'Hphys_denominator':str(arg.denominator),
                     'modulus':outward(modulus),
                     'single_residual_best_upper':{'global_tail':outward(upper-2*aa(radius)),
                                                   'RIGHT128':outward(upper-2*arb(parent['selected_complete_remainder']).upper()),
                                                   'LEFT1088':outward(upper-2*arb(parent['LEFT1088_remainder_retained']).upper())}})
    band=None
    if positive and negative:
        vleft,vright=max(positive),min(negative)
        ck(vleft<vright,'observed_conditional_band_orientation_decreasing_chart')
        band={'chart_coordinate_lower':str(vleft),'chart_coordinate_upper':str(vright),
              'coordinate_width_exact':str(vright-vleft),
              'physical_root_lower_exact':str(x(vright)),'physical_root_upper_exact':str(x(vleft)),
              'physical_root_width_exact':str(x(vleft)-x(vright)),
              'conditional_on_both_actual_roots_in_W':True}
    for flag in ('both_original_equations_retained','both_actual_roots_same_W_required','both_anchored_errors_retained'):
        ck(parent[flag] and previous[flag],'both_original_root_contracts_preserved')
    ck(parent['literal_N']==previous['literal_N']=='ceil(1/(2Delta))','literal_actual_gap_N_preserved')
    ck(parent['gap_barrier_retained']==previous['gap_barrier_retained'],'full_literal_gap_barrier_preserved')
    return {'requested_fixed_input_commit':FIXED_COMMIT,
            'inherited_supplier_commit_metadata':parent['trureturing_input_commit'],
            'source_commit_linkage_independently_verified':False,
            'source_commit_boundary':'Requested fixed commit is recorded; inherited r751/r752 supplier metadata is a different commit. No shared checkout is read. Their linkage to the requested fixed input remains a condition.',
            'full_original_chart':{'D60':str(D60),'E':str(E),'P':str(P),'R0':str(R0),'determinant':'-1','x0_exact':str(x0)},
            'all_twenty_original_components':components,'all_original_centers':heads,'all_original_radii':caps,
            'all_retained_centers':newheads,'all_retained_radii':newcaps,
            'replacement':{'composite_slot':19,'signed_head_slot':19,'only_subradius_replaced':'full_infinite_source_tail',
                           'source_signed_increment_exact':str(center),'source_error_radius_exact':str(radius)},
            'retained_composite_subsuppliers':fixed_terms,
            'RIGHT128_original_signed_head_retained_as_summand':parent['signed_head'],
            'LEFT1088_original_signed_head_retained':parent['LEFT1088_head_retained'],
            'retained_other_original_suppliers':['both original left cosets','RIGHT2356','secondRIGHT2357'],
            'original_source':interval_record(osl,osu),'intersected_source':interval_record(sl,su),
            'original_reference_F_direct':interval_record(olo,ohi),'original_reference_F_aggregate':interval_record(oldF.lower(),oldF.upper()),
            'prior_reference_F_direct':interval_record(plo,phi),'intersected_reference_F':interval_record(lo,hi),
            'complete_Green_radius':outward(green),'full_reference_transport_radius':outward(transport),
            'complete_smooth_floor_places':4037,'slope_lower':outward(slope_lower),'slope_upper':outward(slope_upper),
            'anchors':rows,'strongest_tested_conditional_root_band':band,
            'literal_N':parent['literal_N'],'gap_barrier_retained':parent['gap_barrier_retained']}


def complete_blocks(A,S,a,boundaries,B,local,glob,records):
    """One complete source interval, no prior interval spliced into its radius."""
    K=boundaries[0];last=boundaries[-1]
    ck(1<=K<last<=B,'ordered_original_multiblock_cutoffs')
    base=-records[K]['X']/(K+1)**2+a*records[K]['Z']/(3*(K+1)**3)
    pieces=[]
    for left,right in zip(boundaries,boundaries[1:]):
        m,c,D=abs_kernel(left,right)
        s=block_sum(left,right,records[left]['X'],records[right]['X'],records[left]['V'],records[right]['V'])
        pieces.append({'a':left,'b':right,'m':m,'c':c,'D':D,'S':s,'center':c*s})
    center=base+sum((v['center'] for v in pieces),Q(0))
    parts={'rational_mean':Q(1,6*S*S*K),
           'block_centered_B2_kernels':local['C2']*sum((v['D'] for v in pieces),Q(0)),
           'remaining_local_original_B2':local['C2']*(Q(1,(last+1)**2)-Q(1,(B+1)**2)),
           'global_original_B2':glob['C2']/(B+1)**2,
           'complete_original_B3':abs(a)/3*(local['C3']*(Q(1,(K+1)**3)-Q(1,(B+1)**3))+glob['C3']/(B+1)**3)}
    ck(all(v>=0 for v in parts.values()),'nonnegative_complete_multiblock_radius_parts')
    radius=sum(parts.values(),Q(0))
    return {'block_count':len(pieces),'boundaries':boundaries,'blocks':pieces,'abel_center':base,
            'center':center,'radius_parts':parts,'radius':radius,'interval':(center-radius,center+radius)}

def intersect_complete(records):
    lo=max(v['interval'][0] for v in records)
    hi=min(v['interval'][1] for v in records)
    ck(lo<hi,'complete_source_multiblock_nonempty_intersection')
    ck(all(v['interval'][0]<=lo<hi<=v['interval'][1] for v in records),'complete_multiblock_intersection_endpoint_orientation')
    return {'interval':(lo,hi),'center':(lo+hi)/2,'radius':(hi-lo)/2,
            'lower_selected_block_counts':[v['block_count'] for v in records if v['interval'][0]==lo],
            'upper_selected_block_counts':[v['block_count'] for v in records if v['interval'][1]==hi]}

def multiblock_fixtures(budget):
    ctx.prec=512
    examples=[]
    for A,S in [(2,11),(5,13),(7,17),(11,23),(13,31)]:
        K=1;boundaries=[1,2,4,6,9];B=S-1
        loc,glob=budget(Q(A,S),B),budget(Q(A,S),S-1)
        records={n:original_moments(A,S,n) for n in boundaries}
        H=[Q(0)];V=[Q(0)];Z=[Q(0)];mu=Q(1,6*S*S)
        for n in range(1,B+1):
            t=Q(n*A%S,S);u=b2(t)-mu
            H.append(H[-1]+u);V.append(V[-1]+n*u);Z.append(Z[-1]+b3(t))
        for a in (Q(-2,3),Q(0),Q(5,7)):
            recs=[complete_blocks(A,S,a,boundaries[:count+1],B,loc,glob,records) for count in (2,3,4)]
            inter=intersect_complete(recs)
            actual=arb(0)
            for j in range(1,S+1):
                n=K+j;t=Q(n*A%S,S)
                actual+=aa(b2(t))*arb(2).zeta(aa(Q(n,S)))/S**2
                actual-=aa(a*b3(t)/3)*arb(3).zeta(aa(Q(n,S)))/S**3
            for r in recs:
                ck(aa(r['interval'][0])<actual<aa(r['interval'][1]),'multiblock_complete_infinite_rational_Hurwitz_tail')
                for z in r['blocks']:
                    ck(z['S']==sum(H[z['a']+1:z['b']+1],Q(0)),'multiblock_literal_weighted_original_prefix_sum')
            ck(aa(inter['interval'][0])<actual<aa(inter['interval'][1]),'multiblock_intersection_contains_complete_infinite_Hurwitz_tail')
            examples.append({'A':A,'S':S,'a':str(a),'boundaries':boundaries,'B':B,
                             'complete_intervals':[list(map(str,r['interval'])) for r in recs],
                             'intersection':list(map(str,inter['interval'])),'actual':outward(actual),
                             'finite_Abel_p2':finite_abel(H,K,B,2),'finite_Abel_p3':finite_abel(Z,K,B,3)})
    adversarial=[]
    boundaries=[2,4,7,9,12];K=boundaries[0];B=17;cap=Q(3)
    for label in ('constant','opposite_after_K','alternating','block_kernel_sign'):
        H=[Q(0)]
        for n in range(1,B+1):
            if label=='constant':z=cap
            elif label=='opposite_after_K':z=cap if n<=K else -cap
            elif label=='alternating':z=cap*(-1)**n
            else:
                z=cap
                for left,right in zip(boundaries,boundaries[1:]):
                    if left<n<=right:
                        m=(left+1+right)//2;z=cap*(1 if d(n)>=d(m) else -1)
            H.append(z)
        V=[Q(0)]
        for n in range(1,B+1):V.append(V[-1]+n*(H[n]-H[n-1]))
        finite=finite_abel(H,K,B,2)
        for count in (2,3,4):
            center=-H[K]/(K+1)**2;absolute=Q(0)
            for left,right in zip(boundaries[:count+1],boundaries[1:count+1]):
                m,c,D=abs_kernel(left,right)
                s=block_sum(left,right,H[left],H[right],V[left],V[right])
                ck(s==sum(H[left+1:right+1],Q(0)),'adversarial_multiblock_weighted_original_sum')
                residual=sum((H[n]*(d(n)-c) for n in range(left+1,right+1)),Q(0))
                ck(abs(residual)<=cap*D,'adversarial_multiblock_absolute_kernel')
                if label=='block_kernel_sign':ck(residual==cap*D,'adversarial_each_median_kernel_bound_sharp')
                center+=c*s;absolute+=D
            endpoint=boundaries[count]
            rad=cap*(absolute+Q(1,(endpoint+1)**2))
            # H continues constantly at H_B forever, so all later increments vanish.
            actual=Q(finite['direct_exact'])
            ck(abs(actual-center)<=rad,'adversarial_complete_infinite_original_prefix_bound')
        if label=='opposite_after_K':ck(abs(H[K+1]-H[K])>cap,'adversarial_multiblock_no_reset_at_K')
        adversarial.append({'label':label,'prefix':list(map(str,H)),'finite_Abel':finite,
                            'finite_Abel_p3':finite_abel(H,K,B,3)})
    return {'complete_rational_Hurwitz_tails':examples,'adversarial_original_prefixes':adversarial}

def serial(value):
    if isinstance(value,(Q,int)):return str(value)
    if isinstance(value,(tuple,list)):return [serial(v) for v in value]
    if isinstance(value,dict):return {k:serial(v) for k,v in value.items()}
    return value

def main():
    started=time.monotonic()
    READS.add('r563/denominator_discrepancy.py')
    spec=spec_from_file_location('independent_budget755',ROOT/'r563/denominator_discrepancy.py')
    supplier=module_from_spec(spec);spec.loader.exec_module(supplier);budget=supplier.budget
    fixture_results=fixtures(budget)
    fixture_results['two_block']=second_block_fixtures(budget)
    fixture_results['four_block']=multiblock_fixtures(budget)
    print('FIXTURES_PASS',sum(CHECKS.values()),flush=True)
    inp=rd('r519/input.json');ck(sha(ROOT/'r519/input.json')==EXPECTED_INPUT,'fixed_original_input_hash')
    A,S=int(inp['A']),int(inp['S']);theta=Q(A,S)
    a=Q(int(inp['a_num']),int(inp['a_den']));yc=Q(int(inp['y_num']),int(inp['y_den']))
    K,L,J,Mcut,Pcut,B=2**496,2**497,2**498,2**499,2**500,2**512
    mu=Q(1,6*S*S);boundaries=[K,L,J,Mcut,Pcut]
    ck(gcd(A,S)==1 and yc%1==theta and 0<K<L<J<Mcut<Pcut<B<S,'exact_original_phase_and_all_cutoffs')
    ck(B//K==2**16 and B==2**512,'unchanged_original_B_and_B_over_K')
    ck(a==-2*(1/(yc+Q(1,1000))+1/(yc+Q(2,2001))) and abs(a)<1,'full_original_physical_coefficient')
    local,glob=budget(theta,B),budget(theta,S-1)
    records={}
    finite_controls=[]
    for N in boundaries:
        records[N]=rec=original_moments(A,S,N)
        nr=original_moments(A,S,N+1);t=Q((N+1)*A%S,S);u=b2(t)-mu
        ck((nr['X']-rec['X'],nr['V']-rec['V'],nr['Z']-rec['Z'])==(u,(N+1)*u,b3(t)),'huge_original_weighted_endpoint_one_step')
        ck(abs(rec['X'])<=local['C2'] and abs(rec['Z'])<=local['C3'],'computed_original_endpoints_within_budget_only')
        last=N+8;H={N:rec['X']};Z={N:rec['Z']};V=rec['V']
        for n in range(N+1,last+1):
            t=Q(n*A%S,S);u=b2(t)-mu
            H[n]=H[n-1]+u;Z[n]=Z[n-1]+b3(t);V+=n*u
        end=original_moments(A,S,last)
        ck((H[last],V,Z[last])==(end['X'],end['V'],end['Z']),'huge_literal_original_weighted_short_block')
        ck(block_sum(N,last,H[N],H[last],rec['V'],V)==sum(H[n] for n in range(N+1,last+1)),'huge_original_prefix_block_sum_literal')
        finite_controls.append({'first':str(N),'last':str(last),'B2':finite_abel(H,N,last,2),'B3':finite_abel(Z,N,last,3)})
        print('EXACT_ORIGINAL_ENDPOINT_BITS',N.bit_length()-1,'MEMO',len(memo),flush=True)
    recs=[complete_blocks(A,S,a,boundaries[:count+1],B,local,glob,records) for count in (2,3,4)]
    inter=intersect_complete(recs)
    old=two_block_enclosure(A,S,a,K,L,J,B,local,glob,records[K],records[L],records[J])
    ck(recs[0]['center']==old['block_center'] and recs[0]['radius']==old['block_radius'],'general_two_block_matches_independent_prior_formula')
    prior754=rd('r754/review/block_moment_review.json')['original_tail']
    ck(Q(prior754['block_center_exact'])==recs[0]['center'] and Q(prior754['block_radius_exact'])==recs[0]['radius'],'prior_independent_two_block_exact_identity')
    ck(tuple(map(Q,prior754['intersection_interval_exact']))==old['intersection'],'prior_independent_intersection_exact_identity')
    retained=(max(inter['interval'][0],old['intersection'][0]),min(inter['interval'][1],old['intersection'][1]))
    ck(retained==inter['interval'],'complete_2_3_4_intersection_already_retains_prior_0_1_enclosures')
    for before,after in zip(recs,recs[1:]):
        z=after['blocks'][-1]
        ck(after['radius']-before['radius']==local['C2']*(z['D']+Q(1,(z['b']+1)**2)-Q(1,(z['a']+1)**2)),'new_block_exact_complete_radius_replacement')
        ck(after['radius']<before['radius'],'each_added_block_strictly_reduces_complete_centered_radius')
    previous=rd('r752/global_endpoint.json')
    ck(Q(previous['original_X_K'])==records[K]['X'] and Q(previous['original_Z_K'])==records[K]['Z'],'independent_original_K_moments_match_prior')
    ck((Q(previous['prefix_C2B']),Q(previous['prefix_C3B']),Q(previous['global_g2']),Q(previous['global_g3']))==(local['C2'],local['C3'],glob['C2'],glob['C3']),'exact_original_budget_identity')
    ck(all(p+r<=3 for p,r,*_ in memo),'all_floor_engine_memo_total_degrees_at_most_three')
    ctx.prec=20000
    physical=physical_consumer(inter['interval'],old['prior_interval'])
    rows={Q(v['v']):v for v in physical['anchors']}
    requested=rows[Q(2543,5000)]['sign']==1 and rows[Q(319,625)]['sign']==-1
    physical['requested_band_2543_over_5000_to_319_over_625_certified']=requested
    physical['requested_band_exact']=['2543/5000','319/625']
    tail={'K':str(K),'L':str(L),'J':str(J),'M':str(Mcut),'P':str(Pcut),'B':str(B),
          'theta_exact':str(theta),'a_exact':str(a),'mu_exact':str(mu),
          'original_moments':{str(N):serial_moments(r) for N,r in records.items()},
          'local_budget_at_original_B':serial(local),'global_budget_at_Sminus1':serial(glob),
          'complete_two_three_four_block_intervals':serial(recs),'intersection':serial(inter),
          'intersection_center_exact':str(inter['center']),'intersection_radius_exact':str(inter['radius']),
          'intersection_interval_exact':list(map(str,inter['interval'])),
          'block_center_exact':str(recs[-1]['center']),'block_radius_exact':str(recs[-1]['radius']),
          'whole_tail_magnitude_bound_exact':str(abs(inter['center'])+inter['radius']),
          'two_to_four_centered_radius_ratio':outward(aa(recs[0]['radius']/recs[-1]['radius'])),
          'huge_finite_original_controls':finite_controls}
    conditions={'original_prefix_bounds':[
        '|X_n|<=C2B and |Z_n|<=C3B for EVERY 0<=n<=B on ORIGINAL prefixes',
        '|X_n|<=g2 and |Z_n|<=g3 for EVERY n>=0 on ORIGINAL prefixes',
        'No shifted prefix budget and no resetting at K,L,J,M,P is used'],
        'physical_suppliers':[
        'All20 original source occurrences, source realization, quadrature, full4037-place floor, complete Green, Y and full reference transport remain supplied premises',
        'e_actual(0)=0, all30 Volterra terms,14 raw offsets, order39 residual,Q262144/V524288/third-Abel',
        'RIGHT128,LEFT1088,both original left cosets,RIGHT2356,secondRIGHT2357 are retained literally',
        'Both actual original roots and reference/anchors lie in ONE original convex W; original equations and anchored errors hold there',
        'Linkage of inherited supplier metadata to the requested fixed input commit remains unverified'],
        'both_original_equations':['y=x60(h),F(y)=0','z=x60(l),F(z)=0'],
        'actual_gap':'Delta=z-y;y<z;0<Delta<1/2','literal_N':'ceil(1/(2Delta))',
        'cutoff_bounds':'1/2<=N*Delta<1','gap_identity':'h-l=Delta*(D60*l+E)*(D60*h+E)',
        'tail14_identity':'tail14*(D60*l+E)*(D60*h+E)=1/(4*N*Delta)',
        'both_anchored_errors':'F_lower(x0)+m*d-omega(d)<=F(x60(v))<=F_upper(x0)+M*d+omega(d)',
        'F':'2*((1000*x+1)*(2001*x+2))^(3/2)*(Hphys(1000/2001)-Hphys((1000*x+1)/(2001*x+2)))',
        'Hphys':'integral_0^infinity fract(t)*fract(u*t) dt/t^2 /sqrt(u)',
        'both_exterior_allowances':'1e-300 charged to EACH endpoint',
        'original_logarithmic_gap_barrier':physical['gap_barrier_retained'],
        'anchors_prove_actual_roots_in_W':False,'arbitrarily_small_positive_gaps_remain':True,
        'universal_original_prefix_verification_claimed':False,'actual_physical_source_realization_claimed':False,
        'RH_implication_claimed':False,'actual_pair_exclusion_claimed':False,'Lean_acceptance_claimed':False,
        'shift61_used':False,'new_log_grid_nodes':0}
    result={'scope':'independent exact degree<=3 original weighted Bernoulli moments; complete2/3/4 source intervals and conditional physical consumer',
            'program_sha256':sha(Path(__file__)),'requested_fixed_input_commit':FIXED_COMMIT,
            'input_sha256':{p:sha(ROOT/p) for p in sorted(READS)},'derivation':__doc__,
            'independence':{'r755_producer_source_or_result_or_notes_read':False,'only_r755_review_paths_accessed':True,
                            'floor_engine':'r535/review/floor_moment_stack.py','producer_floor_engine_used':False,
                            'agents_or_oracle_launched':False,'Lean_allocation_used':False,'shared_checkout_edits_or_builds':False},
            'fixtures':fixture_results,'original_tail':tail,'physical_consumer':physical,
            'conditions_and_claim_boundaries':conditions,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values()),
            'floor_memo_entries':len(memo),'elapsed_seconds':time.monotonic()-started}
    target=HERE/'four_block_review.json';target.write_text(json.dumps(result,indent=2)+'\n')
    print('EXIT0_CHECKS',result['total_checks'],'ELAPSED',result['elapsed_seconds'],flush=True)
    for r in recs:
        print('COMPLETE_BLOCKS',r['block_count'],'CENTER',aa(r['center']).str(35),'RADIUS',aa(r['radius']).str(35),flush=True)
    print('INTERSECTION_CENTER',aa(inter['center']).str(35),'RADIUS',aa(inter['radius']).str(35),flush=True)
    print('PHYSICAL_REFERENCE',*[arb(physical['intersected_reference_F'][k]).str(30) for k in ('lower','upper')],flush=True)
    for row in physical['anchors']:
        print('ANCHOR',row['v'],row['sign'],*[arb(row['conditional_uniform_F'][k]).str(25) for k in ('lower','upper')],flush=True)
    print('REQUESTED_BAND',requested,flush=True)
    band=physical['strongest_tested_conditional_root_band']
    print('STRONGEST_TESTED_BAND',None if band is None else [band['chart_coordinate_lower'],band['chart_coordinate_upper']],flush=True)
    print('SOURCE_SHA256',sha(Path(__file__)),flush=True)
    print('RESULT_SHA256',sha(target),flush=True)

if __name__=='__main__':main()
