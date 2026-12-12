"""Independent exact capacity-aware residual-envelope diagnostics.

Only sealed r770/r771 independent inputs are used in the original huge case.
Finite diagnostics support a written proof; no Lean acceptance is claimed.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product, combinations
from pathlib import Path
import hashlib, json, sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PRIOR = ROOT / 'r765/review/two_moment_review.py'
sp = spec_from_file_location('sealed_prior_two_moment', PRIOR)
lp = module_from_spec(sp)
sp.loader.exec_module(lp)
C = Counter()


def ck(v, name):
    assert v, name
    C[name] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight(a, i):
    return Q(1, (a + 1 + i)**2) - Q(1, (a + 2 + i)**2)


def intsum(l, u):
    return (l + u) * (u - l + 1) // 2 if l <= u else 0


def abslinear_sum(p, l, u):
    if l > u:
        return 0
    v = min(u, p)
    lower = p * (v - l + 1) - intsum(l, v) if l <= v else 0
    v = max(l, p + 1)
    upper = intsum(v, u) - p * (u - v + 1) if v <= u else 0
    return lower + upper


def sigma_sum(a, j, k, l, u):
    if l > u:
        return Q(0)
    h = (weight(a, k) - weight(a, j)) / (k - j)
    n = u - l + 1
    wd = Q(1, (a + 1 + l)**2) - Q(1, (a + 2 + u)**2)
    return wd - n * weight(a, j) - h * (intsum(l, u) - j * n)


def energy_sum(a, j, k, l, u):
    if l > u:
        return Q(0)
    return (sigma_sum(a, j, k, l, min(u, j - 1))
            - sigma_sum(a, j, k, max(l, j + 1), min(u, k - 1))
            + sigma_sum(a, j, k, max(l, k + 1), u))


def site_count(r, j, k, s, side):
    return s - 1 if side == 'left' else r - s - 1


def site_at(r, j, k, s, side, rank):
    """Zero-based rank, increasing cost/resource ratio, skip zero-resource site."""
    if side == 'left':
        return s - 1 - rank - (rank >= s - 1 - j)
    return s + rank + (rank >= k - s)


def aggregate(a, r, j, k, s, side, n):
    assert 0 <= n <= site_count(r, j, k, s, side)
    if n == 0:
        return Q(0), Q(0)
    i = site_at(r, j, k, s, side, n - 1)
    l, u, p = (i, s - 1, j) if side == 'left' else (s, i, k)
    return Q(abslinear_sum(p, l, u)), energy_sum(a, j, k, l, u)


def envelope(a, r, j, k, s, side, target):
    """Binary search exact integer prefix capacity; one fractional pivot."""
    m = site_count(r, j, k, s, side)
    target = Q(target)
    total, _ = aggregate(a, r, j, k, s, side, m)
    assert 0 <= target <= total
    lo, hi = 0, m
    while lo < hi:
        mid = (lo + hi + 1) // 2
        amount, _ = aggregate(a, r, j, k, s, side, mid)
        if amount <= target:
            lo = mid
        else:
            hi = mid - 1
    n = lo
    amount, cost = aggregate(a, r, j, k, s, side, n)
    if n == m:
        assert target == amount
        return {'bound': cost, 'full_sites': n, 'pivot': None, 'fraction': Q(0),
                'target': target, 'used_capacity': amount, 'site_count': m}
    p = j if side == 'left' else k
    i = site_at(r, j, k, s, side, n)
    t = abs(i - p)
    e = energy_sum(a, j, k, i, i)
    frac = (target - amount) / t
    assert 0 <= frac < 1
    return {'bound': cost + frac * e, 'full_sites': n, 'pivot': i, 'fraction': frac,
            'target': target, 'used_capacity': amount, 'site_count': m}


def enumerated_knapsack(d, j, k, s, side, target):
    p = j if side == 'left' else k
    indices = [i for i in (range(s) if side == 'left' else range(s, len(d))) if i != p]
    slope = (d[k] - d[j]) / (k - j)
    sites = [(abs(d[i] - d[j] - (i - j) * slope) / abs(i - p),
              abs(i - p), abs(d[i] - d[j] - (i - j) * slope), i) for i in indices]
    sites.sort()
    need, cost = Q(target), Q(0)
    for ratio, t, e, i in sites:
        take = min(Q(1), need / t)
        need -= take * t
        cost += take * e
    assert need == 0
    return cost, sites


def signed_range_moments(j, k, l, u):
    total_mass, total_moment = Q(0), Q(0)
    for low, high, sign in ((l, min(u,j-1), 1),
                            (max(l,j+1), min(u,k-1), -1),
                            (max(l,k+1), u, 1)):
        if low <= high:
            total_mass += sign*(high-low+1)
            total_moment += sign*intsum(low,high)
    return total_mass, total_moment


def joint_equality(r, j, k, s, left, right, alpha, beta):
    """Force the two cost-free boundary values after both side minimizers."""
    mass, moment = Q(0), Q(0)
    for side, out in (('left',left), ('right',right)):
        n = out['full_sites']
        if n:
            last = site_at(r,j,k,s,side,n-1)
            l,u = (last,s-1) if side=='left' else (s,last)
            dm,dp=signed_range_moments(j,k,l,u)
            mass += dm; moment += dp
        if out['pivot'] is not None:
            i=out['pivot']; sign=-1 if j<i<k else 1
            mass += sign*out['fraction']
            moment += sign*i*out['fraction']
    vj=(moment-k*mass)/(k-j)
    vk=(j*mass-moment)/(k-j)
    feasible=(-alpha<=vj<=1-alpha and -beta<=vk<=1-beta)
    return {'v_j':vj,'v_k':vk,'alpha':alpha,'beta':beta,
            'nonboundary_mass':mass,'nonboundary_moment':moment,'feasible':feasible}


def finite_controls():
    for a in (0, Q(1, 3), 3):
      for r in range(2, 10):
       d = tuple(weight(a, i) for i in range(r))
       for j, k in combinations(range(r), 2):
        for l in range(r):
         for u in range(l, r):
          slope = (d[k] - d[j]) / (k - j)
          exact = sum((abs(d[i] - d[j] - (i - j) * slope) for i in range(l, u + 1)), Q(0))
          ck(energy_sum(a, j, k, l, u) == exact, 'all_contiguous_residual_sums_exact')
        for s in range(j + 1, k + 1):
         for side in ('left', 'right'):
          p = j if side == 'left' else k
          m = site_count(r, j, k, s, side)
          _, sites = enumerated_knapsack(d, j, k, s, side, Q(0))
          ck([row[3] for row in sites] == [site_at(r, j, k, s, side, n) for n in range(m)], 'all_index_ratio_order_with_endpoint_skip')
          for n in range(m + 1):
            amount, cost = aggregate(a, r, j, k, s, side, n)
            ck(amount == sum((row[1] for row in sites[:n]), Q(0)), 'contiguous_capacity_equals_literal_sites')
            ck(cost == sum((row[2] for row in sites[:n]), Q(0)), 'contiguous_energy_equals_literal_sites')
          total, _ = aggregate(a, r, j, k, s, side, m)
          targets = {Q(0), total}
          for n in range(m):
            base, _ = aggregate(a, r, j, k, s, side, n)
            t = sites[n][1]
            targets |= {base, base + Q(t, 3), base + Q(2 * t, 3)}
          for target in targets:
            out = envelope(a, r, j, k, s, side, target)
            exact, _ = enumerated_knapsack(d, j, k, s, side, target)
            ck(out['bound'] == exact, 'binary_envelope_equals_literal_fractional_knapsack')
            ck(out['bound'] >= (sites[0][0] * target if sites else 0), 'capacity_bound_dominates_nearest_ratio')
          # Each sampled feasible resource vector must lie above the envelope.
          if m <= 4:
            for ww in product((Q(0), Q(1, 2), Q(1)), repeat=m):
                target = sum((row[1] * w for row, w in zip(sites, ww)), Q(0))
                cost = sum((row[2] * w for row, w in zip(sites, ww)), Q(0))
                ck(cost >= envelope(a, r, j, k, s, side, target)['bound'], 'sample_vectors_above_exact_greedy_envelope')


def whole_fiber_controls():
    """Use independent old exact two-moment solver, not current owner code."""
    positive_slack = 0
    joint_unattainable_examples = []
    for a in (0, 2):
      for r in range(2, 7):
       d = tuple(weight(a, i) for i in range(r))
       for yy in product((Q(0), Q(1, 2), Q(1)), repeat=r):
        t = sum(yy, Q(0)); z = sum((i * y for i, y in enumerate(yy)), Q(0))
        lo, hi = lp.lp(a, r, t, z)
        for maximum in (False, True):
          rec = lp.candidates(r, r - t if maximum else t,
                              Q(r * (r - 1), 2) - z if maximum else z)[0]
          star = lp.materialize(r, rec)
          y = tuple(1 - v for v in yy) if maximum else yy
          v = tuple(b - a0 for a0, b in zip(star, y))
          if rec['kind'] != 'block':
            ck(all(x == 0 for x in v), 'saturated_fiber_zero_residual')
            continue
          j, k = rec['j'], rec['j'] + rec['m'] + 1
          for s in range(j + 1, k + 1):
            A = sum(((i - j) * v[i] for i in range(s)), Q(0))
            B = sum(((i - k) * v[i] for i in range(s, r)), Q(0))
            ck(A <= 0 <= B, 'signed_disjoint_resources')
            left = envelope(a, r, j, k, s, 'left', -A)
            right = envelope(a, r, j, k, s, 'right', B)
            bound = left['bound'] + right['bound']
            sample = hi - sum((di * yi for di, yi in zip(d, yy)), Q(0)) if maximum else sum((di * yi for di, yi in zip(d, yy)), Q(0)) - lo
            ck(sample >= bound, 'common_sample_gap_above_two_disjoint_envelopes')
            tm = sum(yy[:s], Q(0)); zm = sum((i * yy[i] for i in range(s)), Q(0))
            ll, uu = lp.lp(a, s, tm, zm)
            lr, ur = lp.lp(a + s, r - s, t - tm, z - zm - s * (t - tm))
            gain = hi - uu - ur if maximum else ll + lr - lo
            ck(gain >= bound, 'actual_child_optimum_gain_above_capacity_bound')
            equality=joint_equality(r,j,k,s,left,right,rec['alpha'],rec['beta'])
            ck((gain==bound)==equality['feasible'], 'forced_boundary_capacities_exactly_classify_common_attainability')
            if gain > bound:
                positive_slack += 1
                if len(joint_unattainable_examples) < 3:
                    joint_unattainable_examples.append({'a':str(a),'r':r,'j':j,'k':k,'s':s,
                     'star':list(map(str,star)),'array':list(map(str,yy)),
                     'maximum':maximum,'bound':str(bound),'actual_gain':str(gain),
                     'forced_boundaries':{key:str(value) if not isinstance(value,bool) else value for key,value in equality.items()}})
            for cap in (Q(1, 3), Q(2)):
                ds = 2 * cap * sum(v[:s], Q(0))
                dp = 2 * cap * sum((i * v[i] for i in range(s)), Q(0))
                l2 = envelope(a, r, j, k, s, 'left', abs(dp - j * ds) / (2 * cap))['bound']
                r2 = envelope(a, r, j, k, s, 'right', abs(k * ds - dp) / (2 * cap))['bound']
                ck(2 * cap * (l2 + r2) == 2 * cap * bound <= 2 * cap * gain, 'original_X_exact_scaling_retains_capacities')
    return {'strict_child_gap_above_relaxation_count':positive_slack,
            'strict_relaxation_examples':joint_unattainable_examples}


def huge_original():
    p = ROOT / 'r771/review/secant_review.json'
    data = json.loads(p.read_text())
    ck(sha(p) == 'b14796f1fa02f2944557e271cd8c33bb47a23bdb14c728ae86c87fe085014bbc', 'sealed_prior_independent_secant_result')
    for rel, h in data['huge_original']['dependency_sha256'].items():
        ck(sha(ROOT / rel) == h, 'sealed_original_dependencies')
    cap_path = ROOT / 'r765/review/thirteen_block_review.json'
    cap = Q(json.loads(cap_path.read_text())['local_budget']['C2'])
    K = 2**496; a = 3*K; r = K; s = K//2
    sub_path=ROOT/'r770/review/subdivision_review.json'
    sub=json.loads(sub_path.read_text())
    kids=[row for row in sub['blocks'] if int(row['a']) in (3*K,7*K//2)]
    kids.sort(key=lambda row:int(row['a']))
    parent_t=Q(kids[0]['t'])+Q(kids[1]['t'])
    parent_z=Q(kids[0]['z'])+Q(kids[1]['z'])+s*Q(kids[1]['t'])
    rows = []
    for old in data['huge_original']['rows']:
        j, k = int(old['j']), int(old['k'])
        ds, dp = Q(old['deltaS']), Q(old['deltaP'])
        A, B = dp - j*ds, k*ds-dp
        ck(A < 0 < B, 'huge_min_or_complement_residual_signs')
        left = envelope(a, r, j, k, s, 'left', -A/(2*cap))
        right = envelope(a, r, j, k, s, 'right', B/(2*cap))
        result = 2*cap*(left['bound']+right['bound'])
        prev = Q(old['secant_bound_exact']); gain = Q(old['actual_gain_exact'])
        ck(prev < result < gain, 'huge_capacity_strict_improvement_below_actual_child_gain')
        rec=lp.candidates(r,r-parent_t if old['maximum'] else parent_t,
                          Q(r*(r-1),2)-parent_z if old['maximum'] else parent_z)[0]
        ck((rec['j'],rec['j']+rec['m']+1)==(j,k),'huge_original_chord_boundaries_reconstructed')
        equality=joint_equality(r,j,k,s,left,right,rec['alpha'],rec['beta'])
        ck(not equality['feasible'],'huge_relaxed_side_minimizers_violate_actual_boundary_capacities')
        for side, out in (('left',left),('right',right)):
            n = out['full_sites']; p0 = j if side=='left' else k
            sites = (s-out['full_sites'],s-1) if side=='left' else (s,s+out['full_sites']-1)
            ck(out['full_sites'] > 1 and 0 < out['fraction'] < 1, 'huge_capacity_needs_many_full_sites_and_fractional_pivot')
            amount, cost = aggregate(a,r,j,k,s,side,n)
            t0=abs(out['pivot']-p0)
            ck(amount + out['fraction']*t0 == out['target'], 'huge_capacity_exact_resource_reconstruction')
            ck(amount < out['target'] < amount+t0, 'huge_pivot_capacity_bracket')
        rows.append({'maximum':old['maximum'],'j':str(j),'k':str(k),'s':str(s),
         'left':{key:str(value) if value is not None else None for key,value in left.items()},
         'right':{key:str(value) if value is not None else None for key,value in right.items()},
         'capacity_bound_exact':str(result),'secant_bound_exact':str(prev),'actual_gain_exact':str(gain),
         'capacity_to_secant_ratio_exact':str(result/prev),'capacity_to_actual_ratio_exact':str(result/gain),
         'additional_certified_gain_exact':str(result-prev),
         'joint_equality':{key:str(value) if not isinstance(value,bool) else value for key,value in equality.items()}})
    return {'rows':rows,'K':str(K),'C':str(cap),'dependency_sha256':{str(p.relative_to(ROOT)):sha(p),str(cap_path.relative_to(ROOT)):sha(cap_path)},
     'scope':'Same acquired parent and children; no arithmetic cutoff, log grid, complete-tail enclosure or physical supplier changes.'}


def main():
    finite_controls(); whole=whole_fiber_controls(); huge=huge_original()
    result={'scope':__doc__,'program_sha256':sha(Path(__file__)),'prior_independent_lp_sha256':sha(PRIOR),
     'no_current_producer_read':True,'whole_fiber':whole,'huge_original':huge,
     'checks':dict(C),'total_checks':sum(C.values()),'Lean_acceptance_claimed':False,
     'inequality':'D>=F_left(|A|)+F_right(B); F is exact unit-capacity side knapsack minimum.',
     'equality':'Each side uses all sites of smaller ratio, at most one fractional pivot, no larger-ratio sites; the combined profile must additionally obey both conserved moments and the actual j,k box capacities.',
     'boundary_cases':'Empty side forces zero target; zero target gives zero; full target fills every nonzero-resource site; zero-resource j or k is skipped.',
     'validity':'Written proof plus exact supporting diagnostics; no joint attainability, orbit sharpness, original-pair exclusion, universal-prefix verification or Lean acceptance claimed.'}
    dest=HERE/'capacity_review.json';dest.write_text(json.dumps(result,indent=2)+'\n')
    ctx.prec=20000
    def dec(q):q=Q(q);return (arb(q.numerator)/q.denominator).str(45)
    for row in huge['rows']:
        print('MAXIMUM',row['maximum'],'BOUND',dec(row['capacity_bound_exact']),
         'PCT_ACTUAL',dec(100*Q(row['capacity_to_actual_ratio_exact'])),
         'FACTOR_TO_SECANT',dec(row['capacity_to_secant_ratio_exact']),flush=True)
        for side in ('left','right'):
            print(side,'FULL',row[side]['full_sites'],'PIVOT',row[side]['pivot'],
              'FRAC',dec(row[side]['fraction']),flush=True)
        eq=row['joint_equality']
        print('FORCED_VJ',dec(eq['v_j']),'FORCED_VK',dec(eq['v_k']),
              'ALPHA',dec(eq['alpha']),'BETA',dec(eq['beta']),'FEASIBLE',eq['feasible'],flush=True)
    print('CHECKS',sum(C.values()),'SOURCE_SHA256',sha(Path(__file__)),'RESULT_SHA256',sha(dest),flush=True)


if __name__=='__main__':
    main()
