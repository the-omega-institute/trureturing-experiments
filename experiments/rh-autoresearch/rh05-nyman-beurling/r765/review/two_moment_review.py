"""Exact independent diagnostic for a box LP with mass and index moment.

For decreasing strictly convex w_i=d_(a+1+i), the minimum at fixed
sum y_i=t and sum i*y_i=z has a block of ones with two boundary entries.
The proof uses the chord between the two boundary weights: w-line is
negative inside and positive outside. All feasible arrays have the same
linear-part cost, so saturating the negative residual proves optimality.
Complementation gives the maximum. This diagnostic acquires no original
W_N=sum n^2*u_n and claims no Lean acceptance or physical realization.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import hashlib
import json
import time

HERE = Path(__file__).resolve().parent
C = Counter()


def ck(v, name):
    assert v, name
    C[name] += 1


def floor(q):
    q = Q(q)
    return q.numerator // q.denominator


def ceil(q):
    return -floor(-Q(q))


def zmin(r, t):
    k = floor(t)
    return Q(k*(k-1), 2) + (t-k)*k


def feasible(r, t, z):
    return 0 <= t <= r and zmin(r, t) <= z <= (r-1)*t-zmin(r, t)


def candidates(r, t, z):
    """At most four exact arrays, with no scan over the r coordinates."""
    t, z = Q(t), Q(z)
    assert r >= 0 and feasible(r, t, z)
    if r == 0:
        assert t == z == 0
        return [{'kind': 'zero'}]
    if t in (0, r):
        return [{'kind': 'one' if t == r else 'zero'}]
    if r == 1:
        assert z == 0
        return [{'kind': 'single', 'value': t}]
    k = floor(t)
    out = []
    for m in [v for v in (k-1, k) if 0 <= v <= r-2]:
        h = t-m
        bmin, bmax = max(Q(0), h-1), min(Q(1), h)
        left = (z-Q(m*(m+1), 2)-(m+1)*bmax)/t
        right = (z-Q(m*(m+1), 2)-(m+1)*bmin)/t
        ck(right-left <= 1, 'candidate_j_interval_width_at_most_one')
        jlo, jhi = max(0, ceil(left)), min(r-m-2, floor(right))
        ck(jhi-jlo <= 1, 'at_most_two_integer_j_per_m')
        for j in range(jlo, jhi+1):
            beta = (z-t*j-Q(m*(m+1), 2))/(m+1)
            alpha = h-beta
            ck(0 <= alpha <= 1 and 0 <= beta <= 1, 'candidate_box_feasible')
            ck(alpha+beta+m == t and j*alpha+(j+m+1)*beta+m*j+Q(m*(m+1), 2) == z,
               'candidate_has_both_exact_moments')
            out.append({'kind': 'block', 'j': j, 'm': m, 'alpha': alpha, 'beta': beta})
    ck(1 <= len(out) <= 4, 'nonempty_at_most_four_candidates')
    return out


def intervals(r, t):
    """Feasible z intervals supplied by each (m,j), for tiling verification."""
    k = floor(t)
    out = []
    for m in [v for v in (k-1, k) if 0 <= v <= r-2]:
        h = t-m
        bmin, bmax = max(Q(0), h-1), min(Q(1), h)
        for j in range(r-m-1):
            base = t*j+Q(m*(m+1), 2)
            out.append((base+(m+1)*bmin, base+(m+1)*bmax))
    return sorted(out)


def weights(a, r):
    return tuple(Q(1, (a+1+i)**2)-Q(1, (a+2+i)**2) for i in range(r))


def dot(w, y):
    return sum((a*b for a, b in zip(w, y, strict=True)), Q(0))


def materialize(r, record):
    kind = record['kind']
    if kind == 'zero':
        return (Q(0),)*r
    if kind == 'one':
        return (Q(1),)*r
    if kind == 'single':
        return (record['value'],)
    j, m = record['j'], record['m']
    y = [Q(0)]*r
    y[j], y[j+m+1] = record['alpha'], record['beta']
    for i in range(j+1, j+m+1):
        y[i] = Q(1)
    return tuple(y)


def d(n):
    return Q(1, n*n)-Q(1, (n+1)**2)


def weight_sum(a, r):
    return Q(1, (a+1)**2)-Q(1, (a+r+1)**2)


def candidate_cost(a, r, record):
    kind = record['kind']
    if kind == 'zero':
        return Q(0)
    if kind == 'one':
        return weight_sum(a, r)
    if kind == 'single':
        return record['value']*d(a+1)
    j, m = record['j'], record['m']
    interior = Q(1, (a+j+2)**2)-Q(1, (a+j+m+2)**2)
    return record['alpha']*d(a+j+1)+interior+record['beta']*d(a+j+m+2)


def lp_min(a, r, t, z):
    records = candidates(r, t, z)
    costs = [candidate_cost(a, r, row) for row in records]
    ck(min(costs) == max(costs), 'all_valid_candidates_have_same_exact_cost')
    # Materializing arrays is confined to the tiny verification fixtures.
    if r <= 7:
        w = weights(a, r)
        for row in records:
            y = materialize(r, row)
            ck(candidate_cost(a, r, row) == dot(w, y), 'telescoping_candidate_cost_equals_literal_array_cost')
            if row['kind'] != 'block':
                continue
            j, q = row['j'], row['j']+row['m']+1
            slope = (w[q]-w[j])/(q-j)
            residual = [wi-w[j]-(i-j)*slope for i, wi in enumerate(w)]
            ck(all(residual[i] < 0 for i in range(j+1, q)), 'chord_strictly_above_interior_weights')
            ck(all(residual[i] > 0 for i in [*range(j), *range(q+1, r)]),
               'chord_strictly_below_exterior_weights')
            ck(dot(w, y) == w[j]*t+slope*(z-j*t)+sum(residual[j+1:q], Q(0)),
               'candidate_attains_chord_dual_bound')
    return costs[0]


def lp(a, r, t, z):
    lo = lp_min(a, r, t, z)
    hi = weight_sum(a, r)-lp_min(a, r, r-t, Q(r*(r-1), 2)-z)
    return lo, hi


def vertices(r, t, z):
    """Independently enumerate all vertices: at most two unsaturated entries.

A slice vertex with three interior entries admits a nonzero perturbation in
the kernel of the two moment equations. For r>=2 every vertex is therefore
obtained by choosing two possible interior coordinates and fixing all others
at box endpoints. This also captures vertices with zero or one interior entry.
"""
    if r < 2:
        return [tuple([Q(t)]*r)]
    ys = set()
    for i, j in combinations(range(r), 2):
        rest = [n for n in range(r) if n not in (i, j)]
        for bits in product((0, 1), repeat=r-2):
            mass = t-sum(bits)
            moment = z-sum(n*b for n, b in zip(rest, bits, strict=True))
            v = (moment-i*mass)/(j-i)
            u = mass-v
            if 0 <= u <= 1 and 0 <= v <= 1:
                y = [Q(0)]*r
                for n, b in zip(rest, bits, strict=True):
                    y[n] = Q(b)
                y[i], y[j] = u, v
                ys.add(tuple(y))
    return ys


def one_moment(a, r, t):
    k = floor(t)
    fraction = t-k
    hi = Q(1, (a+1)**2)-Q(1, (a+k+1)**2)
    lo = Q(1, (a+r-k+1)**2)-Q(1, (a+r+1)**2)
    if fraction:
        hi += fraction*d(a+k+1)
        lo += fraction*d(a+r-k)
    return lo, hi


def moment_identity_controls():
    # Nonzero original prefixes, arbitrary signed increments and huge offsets.
    examples = []
    for a in [0, 1, 7, 2**496, 271*2**488]:
        for length in range(1, 7):
            b = a+length
            for values in product((-2, 1), repeat=length):
                X = {a: Q(7, 3)}
                Vdiff = Wdiff = Q(0)
                for n, u in zip(range(a+1, b+1), values, strict=True):
                    X[n] = X[n-1]+u
                    Vdiff += n*u
                    Wdiff += n*n*u
                actual = sum((n*X[n] for n in range(a+1, b+1)), Q(0))
                formula = (b*(b+1)*X[b]-a*(a+1)*X[a]-Wdiff+Vdiff)/2
                ck(actual == formula, 'weighted_original_prefix_identity_with_plus_Vdiff')
                S = sum((X[n] for n in range(a+1, b+1)), Q(0))
                indexmoment = actual-(a+1)*S
                ck(indexmoment == sum(((n-a-1)*X[n] for n in range(a+1, b+1)), Q(0)),
                   'zero_based_second_constraint_from_original_prefix_moment')
    # The outgoing prompt's missing +Vdiff already fails at n=1,u_1=1.
    correct, omitted = Q(1), Q(1, 2)
    ck(correct != omitted, 'omitting_Vdiff_is_false_n1_counterexample')
    examples.append({'a': 0, 'b': 1, 'u_1': '1', 'X_0': '0', 'X_1': '1',
                     'Vdiff': '1', 'Wdiff': '1', 'actual': str(correct),
                     'formula_without_Vdiff': str(omitted)})
    # Actual rational Bernoulli phases use only tiny direct loops, no fresh huge W.
    for A, S in [(1, 2), (2, 7), (5, 13), (13, 31)]:
        X, V, W = [Q(0)], [Q(0)], [Q(0)]
        for n in range(1, 2*S+1):
            t = Q(n*A % S, S)
            u = t*t-t+Q(1, 6)-Q(1, 6*S*S)
            X.append(X[-1]+u); V.append(V[-1]+n*u); W.append(W[-1]+n*n*u)
        for a in range(2*S):
            for b in range(a+1, 2*S+1):
                value = sum((n*X[n] for n in range(a+1, b+1)), Q(0))
                ck(2*value == b*(b+1)*X[b]-a*(a+1)*X[a]-(W[b]-W[a])+(V[b]-V[a]),
                   'rational_Bernoulli_weighted_prefix_identity')
    return examples


def main():
    start = time.monotonic()
    controls = moment_identity_controls()
    cases = 0
    maxcandidate = 0
    sample = []
    for n in [*range(1, 32), 2**496, 271*2**488]:
        ck(d(n) > d(n+1) > 0 and d(n)-2*d(n+1)+d(n+2) > 0,
           'exact_weight_strict_decrease_and_convexity_controls')
    for r in range(8):
        for ti in range(4*r+1):
            t = Q(ti, 4)
            zlo, zhi = zmin(r, t), (r-1)*t-zmin(r, t)
            if 0 < t < r and r >= 2:
                ints = intervals(r, t)
                ck(ints[0][0] == zlo and ints[-1][1] == zhi, 'candidate_intervals_cover_feasible_endpoints')
                ck(all(x[1] == y[0] for x, y in zip(ints, ints[1:])),
                   'candidate_intervals_exactly_tile_with_shared_endpoints')
            for zi in range(ceil(4*zlo), floor(4*zhi)+1):
                z = Q(zi, 4)
                ys = vertices(r, t, z)
                ck(bool(ys), 'every_feasible_quarter_grid_slice_has_vertex')
                cs = candidates(r, t, z)
                maxcandidate = max(maxcandidate, len(cs))
                for a in [0, 3, 97]:
                    lo, hi = lp(a, r, t, z)
                    w = weights(a, r)
                    values = [dot(w, y) for y in ys]
                    ck((lo, hi) == (min(values), max(values)), 'all_small_LP_vertex_exact_extrema_match_constant_candidates')
                    oldlo, oldhi = one_moment(a, r, t)
                    ck(oldlo <= lo <= hi <= oldhi, 'two_moment_interval_refines_one_moment_interval')
                    ck((hi < oldhi) == (z > zlo), 'strict_upper_gain_iff_z_greater_than_zmin')
                    ck((lo > oldlo) == (z < zhi), 'strict_lower_gain_iff_z_less_than_zmax')
                cases += 1
                if r == 7 and ti in (1, 7, 14, 25) and zi in (ceil(4*zlo), floor(4*zhi), floor(2*(zlo+zhi))):
                    a = 271*2**488
                    lo, hi = lp(a, r, t, z)
                    vals = [dot(weights(a, r), y) for y in ys]
                    ck((lo, hi) == (min(vals), max(vals)), 'huge_weight_offset_exact_vertex_crosscheck')
                    sample.append({'a': str(a), 'r': r, 't': str(t), 'z': str(z),
                                   'lo': str(lo), 'hi': str(hi), 'candidate_count': len(cs)})
    huge_length_samples = []
    for r in [2**496, 271*2**488+1]:
        a = 9*2**493
        for t in [Q(1, 3), Q(3*r, 7), Q(r)-Q(1, 3)]:
            zlo, zhi = zmin(r, t), (r-1)*t-zmin(r, t)
            for mix in [Q(0), Q(1, 3), Q(1, 2), Q(1)]:
                z = zlo+mix*(zhi-zlo)
                lo, hi = lp(a, r, t, z)
                oldlo, oldhi = one_moment(a, r, t)
                ck(oldlo <= lo <= hi <= oldhi, 'huge_length_exact_two_moment_refinement')
                ck((lo > oldlo) == (z < zhi) and (hi < oldhi) == (z > zlo),
                   'huge_length_exact_strict_gain_criteria')
                count = len(candidates(r, t, z))
                ck(count <= 4, 'huge_length_uses_at_most_four_scalar_candidates')
                huge_length_samples.append({'a': str(a), 'r': str(r), 't': str(t), 'z': str(z),
                                            'lo': str(lo), 'hi': str(hi), 'candidate_count': count})
    result = {
        'scope': __doc__, 'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'producer_source_result_or_note_read_before_sealing': False,
        'independent_exact_small_LP_slices': cases, 'r_range_inclusive': [0, 7],
        'mass_and_index_moment_grid_step': '1/4', 'weight_offsets': [0, 3, 97],
        'largest_candidate_count_observed': maxcandidate,
        'small_LP_vertex_extrema_match': True, 'strict_gain_criteria_verified_on_small_grid': True,
        'candidate_tiling_argument': {
            't': 'k+f, k=floor(t), 0<=f<1',
            'B_j_m_equals_k_minus_1': '[t*j+zmin, t*j+k*(k+1)/2]',
            'A_j_m_equals_k': '[t*j+k*(k+1)/2, t*j+k*(k+1)/2+(k+1)*f]',
            'shared_endpoints': 'B_j.upper=A_j.lower; A_j.upper=B_(j+1).lower',
            'full_range': 'B_0.lower=zmin; B_(r-k-1).upper=zmax',
            'k_zero_boundary': 'Only A_j remain, exactly [t*j,t*(j+1)] for j=0..r-2',
            'k_r_minus_1_boundary': 'Only B_0 remains, exactly [zmin,zmax]',
            'integer_t_boundary': 'The A intervals are singleton shared endpoints; the B intervals tile',
            't_zero_r_and_r_zero_one': 'singleton slices handled directly',
            'constant_candidate_bound': '(m+1)*(Bmax-Bmin)/t<=1, hence at most two integer j for each of two m',
        },
        'optimality_argument': 'For the chord through boundary weights, w-line<0 at interior indices and >0 outside. The candidate fills all negative residuals and none of the positive residuals, attaining the common linear-part lower bound. Complementation gives the upper bound.',
        'weight_convexity_argument': 'd(n)=integral_0^1 2*(n+s)^(-3) ds. The integrand is strictly decreasing and strictly convex for n>0, so d is strictly decreasing and strictly convex, including at all required positive integer indices.',
        'strict_gain_argument': 'Strict decrease makes each one-moment optimizer unique. Its index moment is zmin for the maximum and zmax for the minimum. A nonempty compact two-moment slice attains equality only at that unique array.',
        'original_weighted_prefix_identity': '2*sum_(a<n<=b) n*X_n = b*(b+1)*X_b-a*(a+1)*X_a-(W_b-W_a)+(V_b-V_a)',
        'identity_derivation': 'Discrete summation by parts uses n*(n+1)/2; its backward factor n*(n-1)/2 yields -(Wdiff-Vdiff)/2.',
        'zero_based_moment_conversion': 'sum_i i*X_(a+1+i)=sum_(a<n<=b)n*X_n-(a+1)*sum_(a<n<=b)X_n',
        'box_normalization': 'y_i=(X_(a+1+i)+C)/(2*C); t=(S+C*r)/(2*C); z=(weighted_prefix-(a+1)*S+C*r*(r-1)/2)/(2*C), C>0',
        'omitted_Vdiff_counterexample': controls, 'huge_offset_samples': sample,
        'huge_length_scalar_samples': huge_length_samples,
        'original_W_acquired': False, 'universal_prefix_validity_verified': False,
        'physical_realization_verified': False, 'Lean_acceptance_claimed': False,
        'original_pair_excluded': False, 'checks': dict(C), 'total_checks': sum(C.values()),
        'elapsed_seconds': time.monotonic()-start,
    }
    target = HERE/'two_moment_review.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print('EXIT0_CHECKS', result['total_checks'], 'SLICES', cases, 'MAX_CANDIDATES', maxcandidate, flush=True)
    print('SOURCE_SHA256', result['program_sha256'], 'RESULT_SHA256', hashlib.sha256(target.read_bytes()).hexdigest(), flush=True)


if __name__ == '__main__':
    main()
