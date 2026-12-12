"""Independent exact signed-mass residual dual certificate.

Finite theorem, including all zero/full/empty and endpoint cases
----------------------------------------------------------------
Let I be finite, t_i>0, e_i>=0, eps_i in {-1,1}, 0<=w_i<=1,
sum t_i*w_i=T and l<=M=sum eps_i*w_i<=u. For ANY real lambda,eta set
c_i=e_i-lambda*t_i-eta*eps_i. Pointwise c_i*w_i>=min(0,c_i), and
eta*M>=min(eta*l,eta*u). Adding proves

 sum e_i*w_i >= lambda*T+min(eta*l,eta*u)+sum min(0,c_i).       (A)

Equality holds exactly when each negative coefficient is filled, each positive
coefficient is empty, and eta>0 forces M=l, eta<0 forces M=u. Zero coefficients
and eta=0 impose no extra restrictions. This uses actual unit capacities,
not an unbounded nonnegative relaxation; it does not assume a strictly positive
target, cost or nonempty I. Infeasible constraints do not assert attainability.

Common-fiber reduction and sharp certificate
-------------------------------------------
Let d_i have strictly increasing adjacent slopes. A parent minimum y* is one
between j,k, zero outside, with y*_j=alpha,y*_k=beta in [0,1]. For j<s<=k and
any child-constrained y in the SAME total mass/index-moment fiber, put v=y-y*,
qP(i)=d_j+h*(i-j), h=(d_k-d_j)/(k-j), sigma=d-qP. Affine cancellation gives
D=sum d_i*v_i=sum_{i!=j,k}|sigma_i|*|v_i|. Put eps=+1 outside [j,k], -1
inside; v_i=eps_i*w_i at every nonboundary site. Left p=j has t=|i-j| and
T_L=-sum_{i<s}(i-j)*v_i; right p=k has t=|i-k| and
T_R=sum_{i>=s}(i-k)*v_i. All retained t are positive. Conservation yields

 delta=sum_{i<s}v_i=(T_R-T_L)/(k-j),
 v_j=delta-M_L, v_k=-delta-M_R.

Thus endpoint capacities are EXACTLY the independent bands
 lL=delta-(1-alpha), uL=delta+alpha,
 lR=-delta-(1-beta), uR=-delta+beta.                         (B)
Conversely resource equations and these bands reconstruct the two boundary
values and BOTH conserved moments: the left mass change is delta and its
first moment is j*delta-T_L. Therefore the original child constraints are
restored, and the two side problems are a product, not overlapping energies.

For a child minimum, choose its affine support qC=bC+hC*i. Its secant between
child boundary sites J<K has d-qC<0 at J<i<K, >0 outside, =0 at J,K.
The child's unit/zero/fractional entries attain this support bound pointwise.
For the left choose lambda=h-hC, eta=qC(j)-d_j. For the right choose
lambda=hC-h, eta=qC(k)-d_k. Because eps*t=j-i on the left and i-k on the
right, at EVERY retained index

 e-lambda*t-eta*eps=eps*(d-qC).                            (C)

If the coefficient in (C) is negative the child residual has w=1; if positive
it has w=0; zeros allow the child's boundary fractions. Moreover eta>0 means
the original parent boundary is a unit child site, so its M is the lower band
endpoint; eta<0 means a zero child site, so its M is the upper endpoint. If
eta=0 there is no mass-band slack. Thus (A) is EXACT at the independent child
minimum, including alpha,beta in {0,1}. No uniqueness claim is needed.

A zero child uses constant qC=min_child d; a full child uses max_child d.
Their residual signs prove the same argument. A singleton uses qC=d at its
only index, even if fractional; an empty side has no retained site and (A)
reduces to the feasible endpoint condition. A globally zero/full parent fiber
is unique and has gain zero; no invented parent chord is needed. Complementing
the ORIGINAL y gives the maximum: recompute all signed mismatches for 1-y,
apply this minimum argument, and multiply by 2C for X=C(2y-1). In particular
T_L=-(DeltaP-j*DeltaS)/(2C), T_R=(k*DeltaS-DeltaP)/(2C); 2C is outside the
dual objective as well. These are child-prefix differences, not global zeros.

Exact huge summation
--------------------
Here d_i=(a+1+i)^(-2)-(a+2+i)^(-2). Its continuous second derivative is
6*((a+1+x)^(-4)-(a+2+x)^(-4))>0 for a>-1 on the index domain, giving the
required strict secant signs. For [p,q], n=q-p+1,
 I(p,q)=(p+q)*n/2 and sum d_i=(a+1+p)^(-2)-(a+2+q)^(-2).
Consequently sum(d_i-b-h*i)=that telescoping sum-b*n-h*I(p,q).
Intersect the parent exterior/interior sign intervals with the child's
interior/exterior secant intervals; (C)'s negative part is their signed sum.
Only finitely many interval intersections are used, independent of 2^496.
Piecewise constant parent/child profiles similarly give exact resources,
signed masses and primal energies. No huge index array or new moment is used.

The code supplies exact supporting diagnostics for this written argument.
There is no Lean acceptance, orbit attainability, supplier validation, actual
root existence/window membership, or original-pair exclusion claim.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PRIOR = ROOT / 'r765/review/two_moment_review.py'
spec = spec_from_file_location('independent_sealed_lp765', PRIOR)
lp = module_from_spec(spec)
spec.loader.exec_module(lp)
CHECKS = Counter()
READS = {PRIOR}


def ck(value, label):
    assert value, label
    CHECKS[label] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(rel):
    path = ROOT / rel
    READS.add(path)
    return json.loads(path.read_text())


def isum(l, u):
    return (l + u) * (u - l + 1) // 2 if l <= u else 0


def d(a, i):
    return Q(1, (a + 1 + i)**2) - Q(1, (a + 2 + i)**2)


def dsum(a, l, u):
    return Q(1, (a + 1 + l)**2) - Q(1, (a + 2 + u)**2) if l <= u else Q(0)


def affine_residual_sum(a, intercept, slope, l, u):
    return dsum(a, l, u) - intercept * (u - l + 1) - slope * isum(l, u) if l <= u else Q(0)


@lru_cache(None)
def opt_record(n, t, z):
    return lp.candidates(n, t, z)[0]


def global_record(n, record, offset=0):
    out = dict(record)
    out.update(offset=offset, length=n)
    if out['kind'] == 'block':
        out['J'] = offset + out['j']
        out['K'] = out['J'] + out['m'] + 1
    return out


def value_at(record, i):
    assert record['offset'] <= i < record['offset'] + record['length']
    kind = record['kind']
    if kind == 'zero':
        return Q(0)
    if kind == 'one':
        return Q(1)
    if kind == 'single':
        return record['value']
    j, k = record['J'], record['K']
    return record['alpha'] if i == j else record['beta'] if i == k else Q(j < i < k)


def profile_cuts(record):
    out = {record['offset'], record['offset'] + record['length']}
    if record['kind'] == 'block':
        out |= {record['J'], record['J'] + 1, record['K'], record['K'] + 1}
    return out


def profile_stats(a, record, l=None, u=None):
    start = record['offset'] if l is None else max(l, record['offset'])
    end = record['offset'] + record['length'] - 1 if u is None else min(u, record['offset'] + record['length'] - 1)
    cuts = sorted({start, end + 1} | {i for i in profile_cuts(record) if start <= i <= end + 1})
    mass = moment = cost = Q(0)
    for low, high1 in zip(cuts, cuts[1:]):
        high = high1 - 1
        if low <= high:
            v = value_at(record, low)
            mass += v * (high - low + 1)
            moment += v * isum(low, high)
            cost += v * dsum(a, low, high)
    return mass, moment, cost


def support(a, record):
    low, high = record['offset'], record['offset'] + record['length'] - 1
    assert low <= high
    kind = record['kind']
    if kind == 'block':
        j, k = record['J'], record['K']
        slope = (d(a, k) - d(a, j)) / (k - j)
        return {'intercept': d(a, j) - slope * j, 'slope': slope,
                'positive': [(low, j - 1), (k + 1, high)], 'negative': [(j + 1, k - 1)],
                'kind': 'secant', 'J': j, 'K': k}
    if kind == 'zero':
        return {'intercept': d(a, high), 'slope': Q(0), 'positive': [(low, high - 1)],
                'negative': [], 'kind': 'empty_constant'}
    if kind == 'one':
        return {'intercept': d(a, low), 'slope': Q(0), 'positive': [],
                'negative': [(low + 1, high)], 'kind': 'full_constant'}
    assert kind == 'single' and low == high
    return {'intercept': d(a, low), 'slope': Q(0), 'positive': [], 'negative': [],
            'kind': 'singleton_constant'}


def negative_sum(a, j, k, low, high, sup):
    # Each rectangle intersection has constant parent sign and child sign.
    parents = [(low, min(high, j - 1), 1),
               (max(low, j + 1), min(high, k - 1), -1),
               (max(low, k + 1), high, 1)]
    out = Q(0)
    intervals = []
    for pl, pu, eps in parents:
        for cl, cu in sup['negative'] if eps == 1 else sup['positive']:
            l, u = max(pl, cl), min(pu, cu)
            if l <= u:
                term = eps * affine_residual_sum(a, sup['intercept'], sup['slope'], l, u)
                ck(term < 0, 'nonempty_negative_coefficient_interval_has_negative_sum')
                out += term
                intervals.append({'l': l, 'u': u, 'eps': eps, 'sum': term})
    return out, intervals


def residual_stats(a, parent, child, boundary):
    j, k = parent['J'], parent['K']
    h = (d(a, k) - d(a, j)) / (k - j)
    bp = d(a, j) - h * j
    low, end = child['offset'], child['offset'] + child['length']
    cuts = sorted({low, end, boundary, boundary + 1} |
                  {i for rec in (parent, child) for i in profile_cuts(rec) if low <= i <= end})
    cuts = [i for i in cuts if low <= i <= end]
    resource = mass = energy = Q(0)
    segments = []
    for l, u1 in zip(cuts, cuts[1:]):
        u = u1 - 1
        if l > u or l == u == boundary:
            continue
        eps = -1 if j < l < k else 1
        v = value_at(child, l) - value_at(parent, l)
        w = eps * v
        ck(0 <= w <= 1, 'piecewise_child_residual_obeys_actual_unit_capacity')
        tsum = boundary * (u-l+1) - isum(l,u) if u < boundary else isum(l,u) - boundary*(u-l+1)
        resource += tsum * w
        mass += (u-l+1) * v
        energy += affine_residual_sum(a, bp, h, l, u) * v
        segments.append({'l': l, 'u': u, 'eps': eps, 'w': w})
    return resource, mass, energy, segments


def side_certificate(a, parent, child, side, target, lband, uband, delta, literal=False):
    j, k = parent['J'], parent['K']
    boundary = j if side == 'left' else k
    h = (d(a, k) - d(a, j)) / (k-j)
    sup = support(a, child)
    lam = h - sup['slope'] if side == 'left' else sup['slope'] - h
    eta = sup['intercept'] + sup['slope'] * boundary - d(a, boundary)
    neg, intervals = negative_sum(a,j,k,child['offset'],child['offset']+child['length']-1,sup)
    resource, mass, energy, segments = residual_stats(a,parent,child,boundary)
    endpoint = eta * (lband if eta >= 0 else uband)
    dual = lam * target + endpoint + neg
    ck(resource == target, 'child_residual_has_required_resource')
    ck(lband <= mass <= uband, 'child_signed_mass_in_correct_band')
    ck(eta*mass == endpoint, 'mass_band_complementary_slackness')
    ck(dual == energy, 'exact_two_multiplier_dual_equals_child_side_energy')
    cp = value_at(child, boundary)
    ck((eta <= 0 or cp == 1) and (eta >= 0 or cp == 0), 'child_boundary_value_matches_eta_sign')
    restored = delta - mass if side == 'left' else -delta - mass
    ck(restored == cp-value_at(parent,boundary), 'correct_mass_difference_restores_boundary')
    if literal:
        totalneg = totalE = totalM = totalT = Q(0)
        for i in range(child['offset'], child['offset']+child['length']):
            if i == boundary:
                continue
            eps = -1 if j < i < k else 1
            t = abs(i-boundary)
            e = abs(d(a,i)-d(a,j)-(i-j)*h)
            v = value_at(child,i)-value_at(parent,i)
            w = eps*v
            c = e-lam*t-eta*eps
            ck(t > 0 and e >= 0 and 0 <= w <= 1, 'literal_side_site_domain')
            ck(c == eps*(d(a,i)-sup['intercept']-sup['slope']*i), 'all_index_affine_coefficient_identity')
            ck(c*w == min(0,c), 'all_index_unit_capacity_complementary_slackness')
            totalneg += min(0,c)
            totalE += e*w
            totalM += eps*w
            totalT += t*w
        ck(totalneg == neg, 'contiguous_negative_sum_equals_literal_sum')
        ck((totalT,totalM,totalE)==(resource,mass,energy), 'contiguous_primal_sums_equal_literal_sums')
    CHECKS['child_support_'+sup['kind']] += 1
    if lband == uband:
        CHECKS['zero_width_mass_band'] += 1
    if target == 0:
        CHECKS['zero_resource_side'] += 1
    return {'lambda':lam,'eta':eta,'target':target,'l':lband,'u':uband,'M':mass,
            'mass_endpoint_term':endpoint,'negative_part_sum':neg,'dual':dual,'primal':energy,
            'support':sup,'negative_intervals':intervals,'primal_segments':segments,
            'boundary_child_value':cp,'restored_boundary_change':restored}


def certify_split(a,r,t,z,s,tl,zl,maximum,literal=False):
    if maximum:
        t,z = r-t,Q(r*(r-1),2)-z
        tl,zl = s-tl,Q(s*(s-1),2)-zl
    tr,zr = t-tl,z-zl-s*(t-tl)
    parent = global_record(r,opt_record(r,t,z))
    children = [global_record(s,opt_record(s,tl,zl)),
                global_record(r-s,opt_record(r-s,tr,zr),s)]
    pcost = profile_stats(a,parent)[2]
    gain = sum((profile_stats(a,c)[2] for c in children),Q(0))-pcost
    if parent['kind'] != 'block':
        ck(gain==0, 'saturated_parent_has_zero_acquired_gain')
        ck(all(c['kind']==parent['kind'] for c in children), 'saturated_parent_forces_same_saturated_children')
        return {'maximum':maximum,'saturated_parent':True,'gain':gain}
    j,k=parent['J'],parent['K']
    assert j < s <= k
    pm,pz,_=profile_stats(a,parent,0,s-1)
    dm,dp=tl-pm,zl-pz
    A,B=dp-j*dm,k*dm-dp
    TL,TR=-A,B
    ck(TL>=0 and TR>=0,'nonnegative_disjoint_residual_resources')
    delta=(TR-TL)/(k-j)
    ck(delta==dm,'difference_of_resources_equals_left_mass_change')
    bands=[(delta-(1-parent['alpha']),delta+parent['alpha']),
           (-delta-(1-parent['beta']),-delta+parent['beta'])]
    sides=[side_certificate(a,parent,children[0],'left',TL,*bands[0],delta,literal),
           side_certificate(a,parent,children[1],'right',TR,*bands[1],delta,literal)]
    ck(sum((out['dual'] for out in sides),Q(0))==gain,'two_disjoint_dual_certificates_equal_complete_child_gain')
    if literal:
        star=lp.materialize(r,opt_record(r,t,z))
        yy=lp.materialize(s,opt_record(s,tl,zl))+lp.materialize(r-s,opt_record(r-s,tr,zr))
        ck(sum(yy)==sum(star) and sum(i*(y-y0) for i,(y,y0) in enumerate(zip(yy,star)))==0,'literal_child_optimizer_has_same_two_global_moments')
        ck(sum(d(a,i)*(yy[i]-star[i]) for i in range(r))==gain,'literal_primal_gap_equals_contiguous_gain')
        for cap in (Q(1,3),Q(2)):
            ds,deltaP=2*cap*dm,2*cap*dp
            ck(-(deltaP-j*ds)/(2*cap)==TL and (k*ds-deltaP)/(2*cap)==TR,'original_X_resource_scaling_with_factor_inside')
            ck(2*cap*sum((o['dual'] for o in sides),Q(0))==2*cap*gain,'original_X_gain_scaling_with_factor_outside')
    return {'maximum':maximum,'saturated_parent':False,'j':j,'k':k,'s':s,
            'alpha':parent['alpha'],'beta':parent['beta'],'delta':delta,'deltaP':dp,
            'parent':parent,'children':children,'left':sides[0],'right':sides[1],'gain':gain}


def arbitrary_dual_controls():
    # e=0, both eps signs, t>0, empty/full/zero/fractional resources, eta=0,
    # both eta signs, fixed bands and bands wider than the attained mass.
    for m in range(5):
        t=[Q(i+1) for i in range(m)]
        e=[Q(i%3,2) for i in range(m)]
        eps=[1 if i%2 else -1 for i in range(m)]
        for ww in product((Q(0),Q(1,2),Q(1)),repeat=m):
            T=sum((ti*w for ti,w in zip(t,ww)),Q(0))
            M=sum((sg*w for sg,w in zip(eps,ww)),Q(0))
            objective=sum((ei*w for ei,w in zip(e,ww)),Q(0))
            for extra in (Q(0),Q(1,3)):
                l,u=M-extra,M+extra
                for lam,eta in product((Q(-2),Q(0),Q(3,2)),repeat=2):
                    coefficients=[ei-lam*ti-eta*sg for ei,ti,sg in zip(e,t,eps)]
                    dual=lam*T+min(eta*l,eta*u)+sum((min(0,c) for c in coefficients),Q(0))
                    slack=eta*M-min(eta*l,eta*u)+sum((c*w-min(0,c) for c,w in zip(coefficients,ww)),Q(0))
                    ck(objective-dual==slack>=0,'arbitrary_two_multiplier_weak_duality_and_exact_slack_identity')


def finite_controls():
    for a in (0,3):
      for r in range(2,7):
       for yy in product((Q(0),Q(1,2),Q(1)),repeat=r):
        t=sum(yy,Q(0));z=sum((i*y for i,y in enumerate(yy)),Q(0))
        for maximum in (False,True):
            tp,zp=(r-t,Q(r*(r-1),2)-z) if maximum else (t,z)
            rec=opt_record(r,tp,zp)
            cuts=range(1,r) if rec['kind']!='block' else range(rec['j']+1,rec['j']+rec['m']+2)
            for s in cuts:
                tl=sum(yy[:s],Q(0));zl=sum((i*yy[i] for i in range(s)),Q(0))
                certify_split(a,r,t,z,s,tl,zl,maximum,literal=True)
    # Correct resource DIFFERENCE; the old sum substitute violates both moments.
    delta=Q(-1,10);TL=Q(1,5);TR=Q(0);ML=Q(-1,5);MR=Q(0)
    ck((TR-TL)/2==delta and delta-ML==-delta-MR==Q(1,10),'mass_difference_sign_regression')
    ck(ML==delta-Q(1,10) and ML!=delta+Q(1,10), 'wrong_plus_boundary_mass_identity_rejected')
    wrong=(TR+TL)/2
    ck((wrong-ML)+(-wrong-MR)+ML+MR==0 and 2*(-wrong-MR)-Q(1,5)!=0,'resource_sum_substitute_fails_first_moment')
    ck(Q(2)*Q(-3) == min(Q(2)*Q(-3),Q(2)*Q(4)) and
       Q(-2)*Q(4) == min(Q(-2)*Q(-3),Q(-2)*Q(4)), 'positive_eta_selects_lower_negative_eta_selects_upper')


def retained_source(sub,cap):
    K=2**496
    cuts=list(map(int,sub['cutoffs']))
    expect=[K,271*K//256,9*K//8,5*K//4,11*K//8,3*K//2,7*K//4,2*K,9*K//4,
            5*K//2,3*K,7*K//2,4*K,1363*K//256,8*K,12*K,16*K,32*K]
    ck(cuts==expect and len(sub['blocks'])==17,'all_eighteen_original_cutoffs_and_seventeen_blocks_retained')
    ck(len(sub['original_moments'])==18 and all(set(v)=={'X','Z','V','W'} for v in sub['original_moments'].values()),'all_seventytwo_original_XZVW_values_retained_no_acquisition')
    lower=upper=Q(0)
    for row,(a,b) in zip(sub['blocks'],zip(cuts,cuts[1:]),strict=True):
        ck((int(row['a']),int(row['b']))==(a,b),'literal_original_block_interval')
        L={k:Q(v) for k,v in sub['original_moments'][str(a)].items()}
        R={k:Q(v) for k,v in sub['original_moments'][str(b)].items()}
        mass=(b+1)*R['X']-(a+1)*L['X']-(R['V']-L['V'])
        moment=(b*(b+1)*R['X']-a*(a+1)*L['X']-(R['W']-L['W'])+R['V']-L['V'])/2
        n=b-a;t=(n+mass/cap)/2;z=(Q(n*(n-1),2)+(moment-(a+1)*mass)/cap)/2
        ck((mass,moment,t,z)==tuple(Q(row[k]) for k in ('S','T','t','z')),'all_original_block_two_moment_equations')
        lo,hi=lp.lp(a,n,t,z);ws=lp.weight_sum(a,n)
        lo,hi=cap*(2*lo-ws),cap*(2*hi-ws)
        ck((lo,hi)==(Q(row['lo']),Q(row['hi'])),'all_original_block_optimum_endpoints_reused')
        lower+=lo;upper+=hi
    rem=sum((Q(v) for v in sub['complete_retained_radius_parts'].values()),Q(0))
    fixed=Q(sub['fixed_Abel_center_exact'])
    interval=(fixed+lower-rem,fixed+upper+rem)
    ck(interval==tuple(map(Q,sub['interval']))==tuple(map(Q,sub['intersection'])),'complete_32K_continuation_interval_unchanged')
    ck(interval[0]<0<interval[1],'complete_interval_still_contains_zero')
    phys=sub['physical_consumer']
    ck(len(phys['all_twenty_original_components'])==20,'all_twenty_original_occurrences_preserved_with_multiplicity')
    chart=phys['full_original_chart'];D,E,P,R=map(int,[chart[k] for k in ('D60','E','P','R0')])
    ck(D>0 and E>0 and P*E-R*D==-1,'full_original_chart_denominators_and_determinant')
    ck(sub['target_band']==['509461/1000000','509695/1000000'],'same_conditional_root_band_literal')
    ck(phys['gap_barrier_retained'] and phys['literal_N'],'literal_N_and_gap_barrier_inherited')
    ck(not sub['universal_prefix_bounds_verified'] and not sub['actual_root_membership_verified'] and not sub['physical_realization_verified'] and not sub['Lean_acceptance_claimed'] and not sub['original_pair_excluded'] and not sub['shift61_used'],'retained_unverified_analytic_and_physical_boundaries')
    source=ROOT/'r770/review/subdivision_review.json'
    return {'source_reference':{'path':str(source.relative_to(ROOT)),'sha256':sha(source)},
            'cutoffs':sub['cutoffs'],
            'all_twenty_original_components':phys['all_twenty_original_components'],
            'full_original_chart':chart,'literal_N':phys['literal_N'],'gap_barrier_retained':phys['gap_barrier_retained'],
            'target_band':sub['target_band'],
            'original_equations_and_common_actual_root_window_required':True,
            'all_anchored_errors_and_arbitrarily_small_positive_gaps_retained':True,
            'source_gain_physical_sign':'F=other-Rglobal; source upper gain improves physical lower, and source lower gain improves physical upper',
            'universal_prefix_bounds_verified':False,'actual_root_existence_verified':False,
            'actual_root_window_membership_verified':False,'physical_realization_verified':False,
            'fresh_Lean_supplier_linkage_verified':False,'original_pair_excluded':False,'shift61_used':False}


def huge_original():
    sub=read('r770/review/subdivision_review.json')
    ck(sha(ROOT/'r770/review/subdivision_review.json')=='d09eedce86ae0d17db950c165a36b54826be0ac9673b2c81af76e182b9b00815','sealed_original_subdivision_hash')
    prior=read('r772/review/capacity_review.json')
    ck(sha(ROOT/'r772/review/capacity_review.json')=='57dbefa6efd1bbc0fe152d246b601b7c69bc084cb3497519ac9ab78113726ea3','sealed_prior_independent_capacity_hash')
    budget=read('r765/review/thirteen_block_review.json');cap=Q(budget['local_budget']['C2'])
    for rel,h in prior['huge_original']['dependency_sha256'].items():
        p=ROOT/rel;READS.add(p);ck(sha(p)==h,'sealed_prior_independent_dependency_hash')
    K=2**496;a=3*K;r=K;s=K//2
    kids=[v for v in sub['blocks'] if int(v['a']) in (3*K,7*K//2)]
    kids.sort(key=lambda v:int(v['a']))
    tl,zl=Q(kids[0]['t']),Q(kids[0]['z'])
    t=tl+Q(kids[1]['t']);z=zl+Q(kids[1]['z'])+s*Q(kids[1]['t'])
    out=[]
    for old in prior['huge_original']['rows']:
        row=certify_split(a,r,t,z,s,tl,zl,old['maximum'])
        gain=2*cap*row['gain']
        ck(gain==Q(old['actual_gain_exact']),'huge_dual_equals_full_existing_acquired_gain_exactly')
        ck(gain>Q(old['capacity_bound_exact'])>Q(old['secant_bound_exact'])>0,'huge_dual_strictly_improves_prior_relaxation')
        ck((row['j'],row['k'])==(int(old['j']),int(old['k'])),'same_original_parent_chord')
        row['original_gain_exact']=gain
        row['original_dual_exact']=2*cap*(row['left']['dual']+row['right']['dual'])
        row['prior_capacity_bound_exact']=Q(old['capacity_bound_exact'])
        row['increment_over_prior_capacity_exact']=gain-Q(old['capacity_bound_exact'])
        row['coverage_of_existing_acquired_gain_exact']=Q(1)
        out.append(row)
    return {'K':K,'a':a,'r':r,'s':s,'C':cap,'rows':out,
            'retained_source':retained_source(sub,cap),'new_arithmetic_cutoffs':0,'new_log_grid_nodes':0,
            'new_original_moment_acquisitions':0,'complete_interval_improvement_this_round':0}


def encode(value):
    if isinstance(value,Q):
        return str(value)
    if isinstance(value,int) and not isinstance(value,bool):
        return str(value) if abs(value)>10**20 else value
    if isinstance(value,dict):
        return {k:encode(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)):
        return [encode(v) for v in value]
    return value


def main():
    arbitrary_dual_controls()
    finite_controls()
    huge=huge_original()
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),
            'shared_dev_read_input':'d89d310fc52b31f6be3359832a1ecf46c7c14159',
            'no_current_producer_source_or_result_read':True,'independent_result_sealed':True,
            'huge_original':huge,'checks':dict(CHECKS),'total_checks':sum(CHECKS.values()),
            'prior_solver_internal_checks':dict(lp.C),
            'dependency_sha256':{str(p.relative_to(ROOT)):sha(p) for p in sorted(READS)},
            'Lean_acceptance_claimed':False,'committed_by_review_worker':False,
            'limitations':['Exact finite-box sharpness is not original deterministic-orbit attainability.',
                           'No new full-interval gain or new original cutoff, log-grid node or moment.',
                           'Universal prefix bounds, fresh Lean supplier linkage, physical realization, actual root existence and common-window membership remain unverified.',
                           'Both original equations, all17 blocks, all20 occurrences, complete continuation, full chart denominators, literalN, anchored errors and arbitrarily small positive gaps remain obligations.',
                           'Written all-index proof plus rational diagnostics is not Lean kernel acceptance or model diversity.']}
    dest=HERE/'dual_review.json'
    dest.write_text(json.dumps(encode(result),indent=2)+'\n')
    ctx.prec=20000
    for row in huge['rows']:
        def dec(q):return (arb(q.numerator)/q.denominator).str(45)
        print('MAXIMUM',row['maximum'],'EXACT_COVERAGE',row['coverage_of_existing_acquired_gain_exact'],
              'GAIN',dec(row['original_gain_exact']),flush=True)
        for side in ('left','right'):
            o=row[side]
            print(side,'ETA_SIGN',(o['eta']>0)-(o['eta']<0),'NEGATIVE_INTERVALS',len(o['negative_intervals']),
                  'MASS_AT', 'lower' if o['M']==o['l'] else 'upper' if o['M']==o['u'] else 'interior',flush=True)
    print('CHECKS',sum(CHECKS.values()),'SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)


if __name__=='__main__':
    main()
