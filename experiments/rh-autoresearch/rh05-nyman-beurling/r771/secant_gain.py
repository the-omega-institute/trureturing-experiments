"""Nearest-grid secant certificate for the existing two-moment subdivision.

Exact finite diagnostics and the two original (3K,7K/2,4K) extrema. No new
cutoff, log-grid node, universal-prefix proof or Lean acceptance is supplied.
The complete source interval and physical consumer are retained byte-for-byte
through their hashed input. The certificate explains a gain already acquired.
Requires Python 3.12 and python-flint; run with -B to avoid cache artifacts.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(200000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CHECKS = Counter()


def ck(value, label):
    assert value, label
    CHECKS[label] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight(a, i):
    x = a + 1 + i
    return Q(1, x*x) - Q(1, (x+1)**2)


def coefficients(a, r, j, k, s):
    assert 0 <= j < s <= k < r
    def slope(p, q):
        assert p != q
        return (weight(a, q)-weight(a, p))/(q-p)
    # Skip a chord endpoint, whose residual is zero and ratio is undefined.
    il = s-1 if s-1 != j else (j-1 if j else None)
    ir = s if s != k else (k+1 if k+1 < r else None)
    alpha = slope(j, k)-slope(j, il) if il is not None else Q(0)
    beta = slope(k, ir)-slope(k, j) if ir is not None else Q(0)
    return il, ir, alpha, beta


def finite_controls():
    for a in (Q(0), Q(1, 3), Q(7)):
      for r in range(2, 12):
        lam = 6*(Q(1, (a+r)**4)-Q(1, (a+r+1)**4))
        for j, k in combinations(range(r), 2):
          slope = (weight(a, k)-weight(a, j))/(k-j)
          for s in range(j+1, k+1):
            il, ir, al, be = coefficients(a, r, j, k, s)
            left, right = [], []
            for i in range(r):
                sig = weight(a, i)-weight(a, j)-(i-j)*slope
                ck((sig == 0) == (i in (j, k)), 'strict_residual_zero_set')
                ck(sig < 0 if j < i < k else sig >= 0,
                   'interior_exterior_residual_sign')
                if i < s and i != j:
                    ratio = abs(sig)/abs(i-j)
                    ck(ratio >= al > 0, 'all_left_indices_above_nearest_ratio')
                    left.append(ratio)
                elif i >= s and i != k:
                    ratio = abs(sig)/abs(i-k)
                    ck(ratio >= be > 0, 'all_right_indices_above_nearest_ratio')
                    right.append(ratio)
            ck((min(left) == al) if left else (al == 0 and il is None),
               'left_factor_exact_minimum_or_empty')
            ck((min(right) == be) if right else (be == 0 and ir is None),
               'right_factor_exact_minimum_or_empty')
            if il is not None:
                ck(al >= lam*(k-s+1)/2, 'left_nonempty_factor_dominates_curvature')
            if ir is not None:
                ck(be >= lam*(s-j)/2, 'right_nonempty_factor_dominates_curvature')
            if s == j+1: CHECKS['adjacent_left_endpoint_cases'] += 1
            if s == k: CHECKS['adjacent_right_endpoint_cases'] += 1
    sp = spec_from_file_location('inherited_two_moment', ROOT/'r765/two_moment_envelope.py')
    lp = module_from_spec(sp)
    sp.loader.exec_module(lp)
    for a in (0, 4):
      for r in range(2, 7):
       for yy in product((Q(0), Q(1, 2), Q(1)), repeat=r):
        t = sum(yy, Q(0))
        z = sum((i*y for i, y in enumerate(yy)), Q(0))
        for complement in (False, True):
            y = [1-v for v in yy] if complement else list(yy)
            tt, zz = (r-t, Q(r*(r-1), 2)-z) if complement else (t, z)
            val, rec, _ = lp.minimize(a, r, tt, zz)
            if rec is None:
                ck(tt in (0, r), 'saturated_fiber_without_fabricated_boundaries')
                continue
            j, m, gamma, beta = rec
            k = j+m+1
            star = [Q(j < i < k) for i in range(r)]
            star[j], star[k] = gamma, beta
            v = [y[i]-star[i] for i in range(r)]
            ck(sum(v) == sum(i*v[i] for i in range(r)) == 0,
               'global_moments_eliminate_affine_chord')
            gap = sum((weight(a, i)*y[i] for i in range(r)), Q(0))-val
            lam = 6*(Q(1, (a+r)**4)-Q(1, (a+r+1)**4))
            for s in range(j+1, k+1):
                il, ir, al, be = coefficients(a, r, j, k, s)
                ds = sum(v[:s], Q(0))
                dp = sum((i*v[i] for i in range(s)), Q(0))
                A, B = dp-j*ds, k*ds-dp
                ck(A <= 0 <= B, 'signed_left_right_mismatches')
                ck(A == sum(((i-j)*v[i] for i in range(s)), Q(0)) and
                   B == sum(((i-k)*v[i] for i in range(s, r)), Q(0)),
                   'disjoint_residual_moment_identities')
                if il is None: ck(A == 0, 'empty_left_mismatch_vanishes')
                if ir is None: ck(B == 0, 'empty_right_mismatch_vanishes')
                new = al*abs(A)+be*abs(B)
                old = lam*((k-s+1)*abs(A)+(s-j)*abs(B))/2
                ck(gap >= new >= old, 'sample_gap_secant_and_curvature_order')
                tm = sum(y[:s], Q(0))
                zm = sum((i*y[i] for i in range(s)), Q(0))
                leftval = lp.minimize(a, s, tm, zm)[0]
                rightval = lp.minimize(a+s, r-s, tt-tm, zz-zm-s*(tt-tm))[0]
                ck(leftval+rightval-val >= new, 'child_optimum_gap_secant_bound')
                for cap in (Q(1, 3), Q(2)):
                    ck(al*abs(2*cap*A)+be*abs(2*cap*B) == 2*cap*new,
                       'original_X_scaling_cancels_two_cap')
    # A strictly convex sequence permits equality with a nonzero feasible gap.
    d = [0, 1, 4, 9]
    star, y = list(map(Q, [0, 1, 1, 0])), [Q(1, 2)]*4
    v = [u-w for u, w in zip(y, star)]
    A = sum(i*v[i] for i in range(2))
    B = 3*sum(v[:2])-A
    gap = sum(u*w for u, w in zip(d, v))
    ck(sum(v) == sum(i*v[i] for i in range(4)) == 0 and gap == 2,
       'nonzero_same_moments_equality_witness')
    ck(2*abs(A)+2*abs(B) == gap, 'joint_bound_can_be_exact_on_full_fiber')
    # One empty side does not force zero total gap: the other side and the two
    # chord endpoints can still preserve both moments with three nonzero sites.
    for s in (1, 2):
        r, j, k, a = 3, 0, 2, 0
        star, y = [Q(1, 2), Q(1), Q(1, 2)], [Q(3, 5), Q(4, 5), Q(3, 5)]
        v = [yi-ui for yi, ui in zip(y, star)]
        il, ir, al, be = coefficients(a, r, j, k, s)
        ds, dp = sum(v[:s], Q(0)), sum((i*v[i] for i in range(s)), Q(0))
        A, B = dp-j*ds, k*ds-dp
        gap = sum((weight(a, i)*v[i] for i in range(r)), Q(0))
        ck(sum(v) == sum(i*v[i] for i in range(r)) == 0,
           'one_empty_side_nontrivial_example_same_moments')
        ck((il is None and A == 0) if s == 1 else (ir is None and B == 0),
           'one_empty_side_nontrivial_example_zero_side_mismatch')
        ck(gap == al*abs(A)+be*abs(B) > 0,
           'one_empty_side_allows_positive_feasible_equality')


def huge_controls():
    path = ROOT/'r770/subdivide_7k2.json'
    data = json.loads(path.read_text())
    cap = Q(data['local_budget']['C2'])
    a, r, s = 3*2**496, 2**496, 2**495
    rows = []
    for row in data['coarse_extremizer_mismatches']:
        j, k = int(row['j']), int(row['k'])
        ds = Q(row['actual_left_sum'])-Q(row['coarse_left_sum'])
        dp = Q(row['actual_left_first'])-Q(row['coarse_left_first'])-(a+1)*ds
        # The original maximum is treated by a complementary minimizer.
        if row['kind'] == 'maximum': ds, dp = -ds, -dp
        A, B = dp-j*ds, k*ds-dp
        il, ir, al, be = coefficients(a, r, j, k, s)
        ck(j < il < s == ir < k, 'original_both_nearest_indices_interior')
        ck(A < 0 < B, 'original_signed_complement_mismatches')
        old = Q(row['joint_gain_lower'])
        gain = Q(row['actual_gain'])
        cert = al*abs(A)+be*abs(B)
        ck(0 < old < cert < gain, 'original_secant_strictly_improves_joint_bound')
        # Equality would require all loss on two nearest sites; these demanded
        # normalized losses exceed their individual unit box capacities.
        leftloss, rightloss = -A/(2*cap*(il-j)), B/(2*cap*(k-ir))
        ck(leftloss > 1 and rightloss > 1, 'original_equality_violates_unit_site_capacities')
        rows.append({'kind':row['kind'], 'j':str(j), 'k':str(k), 's':str(s),
          'nearest_left':str(il), 'nearest_right':str(ir),
          'deltaS':str(ds), 'deltaP':str(dp), 'A':str(A), 'B':str(B),
          'alpha':str(al), 'beta':str(be), 'old_joint_bound':str(old),
          'secant_bound':str(cert), 'actual_gain':str(gain),
          'secant_to_actual_ratio':str(cert/gain), 'secant_to_old_ratio':str(cert/old),
          'equality_left_loss':str(leftloss), 'equality_right_loss':str(rightloss)})
    ck(len(data['cutoffs']) == 18 and len(data['blocks']) == 17,
       'all_eighteen_cutoffs_and_seventeen_blocks_retained')
    ck(len(data['all_twenty_original_components']) == 20,
       'all_twenty_physical_occurrences_retained')
    ck(data['requested_band_certified'] and data['both_original_equations_retained']
       and data['both_actual_roots_same_W_required'] and data['both_anchored_errors_retained']
       and data['gap_barrier_retained'] and not data['shift61_used'],
       'original_band_and_native_obligations_retained_as_input_claims')
    return rows, {str(path.relative_to(ROOT)):sha(path),
                  'r765/two_moment_envelope.py':sha(ROOT/'r765/two_moment_envelope.py')}, data


def main():
    finite_controls()
    rows, deps, data = huge_controls()
    result = {'scope':__doc__, 'source_sha256':sha(Path(__file__)), 'dependency_sha256':deps,
      'bound':'gap >= alpha*abs(deltaP-j*deltaS)+beta*abs(k*deltaS-deltaP)',
      'right_residual_sign':'i-k', 'rows':rows,
      'new_cutoffs':0, 'new_log_grid_nodes':0,
      'inherited_complete_32K_interval':data['intersection_bounds_exact'],
      'inherited_complete_32K_radius':data['intersection_radius_exact'],
      'inherited_conditional_band':data['conditional_target_band'],
      'inherited_literal_N':data['literal_N'],
      'complete_interval_improvement_claimed':False,
      'universal_prefix_validity_verified':False, 'physical_realization_verified':False,
      'fresh_supplier_to_current_Lean_linkage_verified':False,
      'Lean_acceptance_claimed':False, 'original_pair_excluded':False,
      'checks':dict(CHECKS), 'total_checks':sum(CHECKS.values())}
    dest = HERE/'secant_gain.json'
    dest.write_text(json.dumps(result, indent=2)+'\n')
    ctx.prec = 256
    def aa(v):
        q = Q(v)
        return arb(q.numerator)/q.denominator
    for row in rows:
        print(row['kind'], 'BOUND', aa(row['secant_bound']).str(40),
              'GAIN_PERCENT', (100*aa(row['secant_to_actual_ratio'])).str(35),
              'OLD_RATIO', aa(row['secant_to_old_ratio']).str(35), flush=True)
    print('CHECKS', result['total_checks'], 'SOURCE_SHA256', sha(Path(__file__)),
          'RESULT_SHA256', sha(dest), flush=True)


if __name__ == '__main__':
    main()
