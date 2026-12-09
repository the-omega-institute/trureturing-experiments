"""Exact joint rational-wall ownership and the original finite-head consumer.

Supporting finite controls for written mathematics; no Lean acceptance and no
claim that any tested rational points are original physical roots.
"""
from collections import Counter
from fractions import Fraction as Q
from math import floor, gcd
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(50000)
ctx.prec = 320
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def outer(x):
    return [x.lower().str(65), x.upper().str(65)]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def b(x):
    x -= floor(x)
    return x*x-x+Q(1, 6)


def stages(y, N):
    x, n, w = y-floor(y), N, Q(1)
    pp, p, qp, q, j = 1, 0, 0, 1, 0
    while x and n:
        eta = N*w-n
        r = floor(y)+Q(p, q)
        u = Q(qp, q)
        m = floor(n*x)
        ck(0 <= eta < 4, 'uniform_cutoff_defect')
        ck(w == 1/(q+qp*x), 'exact_convergent_weight')
        ck(y-r == (-1)**j*x*w/q, 'same_endpoint_center_geometry')
        yield dict(j=j, xi=x, n=n, m=m, w=w, eta=eta,
                   r=r, q=q, u=u,
                   ell=(-ball(x).log() if m else arb(n).log()))
        a = floor(1/x)
        pp, p, qp, q = p, a*p+pp, q, a*q+qp
        x, n, w, j = 1/x-a, m, w*x, j+1


def finite_controls():
    max_n = 128
    harmonic = [Q(0)]
    for n in range(1, max_n+1):
        harmonic.append(harmonic[-1]+Q(1, n))
    fixtures = [(2+Q(p, q), N)
                for q in range(2, 35) for p in range(1, q)
                if gcd(p, q) == 1
                for N in (1, 2, 5, 13, 32, 64, 128)]
    fixtures.extend((2+Q(13*A+3, 30*A+7), N)
                    for A in (32, 64, 1000) for N in (32, 64, 128))
    kinds = Counter()
    max_owners = 0
    fixture_count = 0
    samples = []
    for y, N in fixtures:
        rows = list(stages(y, N))
        D = sum((2*(n*y-floor(n*y))-1)/n for n in range(1, N+1))
        gaps = (Q(1, 2*N),) if N == 1 else (Q(1, 2*N), Q(2, 4*N-1))
        for delta in gaps:
            fixture_count += 1
            z, a = y+delta, N*delta
            ck((1/(2*delta)).__ceil__() == N and delta <= Q(1, 2)
               and Q(1, 2) <= a <= 1,
               'literal_original_cutoff')
            forward = backward = Q(0)
            owners = {}
            for n in range(1, N+1):
                walls = list(range(floor(n*y)+1, floor(n*z)+1))
                ck(len(walls) <= 1, 'one_wall_with_open_left_endpoint')
                for k in walls:
                    forward += 2*(n*z-k)/(delta*n*n)
                    backward += 2*(k-n*y)/(delta*n*n)
                    owners[n] = Q(k, n)
                if n*y == floor(n*y):
                    kinds['rational_left_seam'] += 1
                if n*z == floor(n*z):
                    kinds['rational_right_seam'] += 1
            QN = sum((b(n*z)-b(n*y))/(n*n*delta)
                     for n in range(1, N+1))
            Dz = sum((2*(n*z-floor(n*z))-1)/n for n in range(1, N+1))
            ck(QN == D+a-forward, 'exact_finite_forward_secant')
            ck(QN == Dz-a+backward, 'exact_finite_backward_secant')
            charge = Q(0)
            filtered, original, discarded = arb(0), arb(0), arb(0)
            allocation = {}
            for row in rows:
                if row['j'] % 2 == 0:
                    continue
                q, xi, nj = row['q'], row['xi'], row['n']
                rho = (row['r']-y)/delta
                M = N//q
                ck(M >= nj >= 1, 'harmonic_cutoff_dominates_nested_cutoff')
                ck(ball(harmonic[M]) > row['ell'],
                   'harmonic_charge_dominates_both_stopped_logs')
                ramp = max(Q(0), 1-rho)
                debit = 2*ramp/q
                c = max(Q(0), row['w']-debit)
                ck(0 <= c <= row['w'], 'filtered_weight_below_original')
                local = debit*harmonic[M]
                charge += local
                for n in range(q, N+1, q):
                    if not ramp:
                        break
                    ck(n not in allocation, 'distinct_rational_centers_own_disjoint_walls')
                    allocation[n] = row['r']
                    ck(owners.get(n) == row['r'], 'charged_wall_is_actual_original_pair_wall')
                filtered += ball(c)*row['ell']
                original += ball(row['w'])*row['ell']
                discarded += ball(local)
                kinds['active' if c else 'inactive'] += 1
                kinds['unsaturated' if row['m'] else 'saturated'] += 1
                if c:
                    threshold = 1-1/(2*(1+row['u']*xi))
                    ck(rho > threshold >= Q(1, 2), 'active_center_past_corrected_midpoint')
                    ck(xi*(nj+row['eta']) > a*q*threshold,
                       'exact_active_cutoff_constraint')
                    ck(delta < 2*xi/(q*q*(1+2*row['u']*xi)),
                       'active_center_improves_actual_gap_bound')
                    ck(nj*xi > Q(q, 4)-4*xi,
                       'active_unsaturated_product_lower_bound')
                    ck(row['m'] > Q(q, 4)-1-4*xi,
                       'active_next_cutoff_lower_bound')
                    qp = row['u']*q
                    if qp >= 17 and xi < Q(1, 16):
                        ck(qp/(4*(1+row['u']*xi)) > 4,
                           'previous_denominator_pays_entire_cutoff_defect')
                        ck(nj*xi > Q(q, 4) and row['m'] >= q//4,
                           'deep_active_next_cutoff_integer_lower_bound')
                    if qp >= 32:
                        ck(qp/(4*(1+row['u']*xi)) > 4,
                           'all_phase_previous_denominator_pays_defect')
                        ck(nj*xi > Q(q, 4) and row['m'] >= q//4,
                           'all_phase_deep_active_next_cutoff_integer_lower')
                if not row['m'] and q >= 5 and xi <= Q(1, 16):
                    ck(rho < 2*(1+4*xi)/q <= Q(1, 2),
                       'saturated_large_log_center_before_midpoint')
                    ck(c == 0, 'saturated_large_log_has_no_positive_weight')
                    kinds['large_log_saturated_cancellation'] += 1
            ck(forward >= charge, 'joint_wall_mass_lower_bound')
            # Directed rounding may enclose zero for exact equality; the
            # controlled statement is a nonnegative residual up to its radius.
            residual = filtered-original+discarded
            ck(residual > 0 or residual.contains(0), 'joint_signed_log_filter')
            max_owners = max(max_owners, len(allocation))
            if len(samples) < 4 and len(allocation) >= 2:
                samples.append(dict(y=str(y), delta=str(delta), N=N,
                                    Rplus=str(forward), joint_charge=str(charge),
                                    distinct_owned_frequencies=len(allocation)))
    for name in ('active', 'inactive', 'saturated', 'unsaturated',
                 'rational_left_seam', 'rational_right_seam',
                 'large_log_saturated_cancellation'):
        ck(kinds[name] > 0, 'nonempty_'+name+'_fixtures')
    return dict(fixtures=fixture_count, kinds=dict(kinds),
                maximum_owned_frequencies=max_owners, joint_samples=samples)


def outside_gap_controls():
    result = []
    for A in (16, 64, 1000, 10**12):
        y = Q(13*A+3, 30*A+7)
        N = 30*(30*A+7)
        delta = Q(1, 2*N)
        row = [r for r in stages(y, N) if r['j'] == 3][0]
        rho = (row['r']-y)/delta
        ck(row['q'] == 30 and row['xi'] == Q(1, A), 'exact_arbitrary_digit_family')
        ck(row['n'] == 30*A and row['m'] == 30 and row['eta'] == 0,
           'unsaturated_family_exact_nested_cutoffs')
        ck(rho == 2, 'active_center_can_lie_beyond_original_gap')
        ck((1/(2*delta)).__ceil__() == N, 'outside_gap_family_literal_cutoff')
        result.append(dict(A=str(A), q=30, rho=str(rho), next_cutoff=row['m']))
    # An odd five-digit prefix gives a previous denominator above seventeen.
    A, p, pp, q, qp = 64, 71, 29, 164, 67
    y = Q(p*A+pp, q*A+qp)
    N = q*(q*A+qp)
    delta = Q(1, 2*N)
    row = [r for r in stages(y, N) if r['j'] == 5][0]
    ck(row['q'] == q and row['u']*q == qp and row['xi'] == Q(1, A),
       'deep_active_fixture_uses_same_convergent')
    ck((row['r']-y)/delta == 2 and row['n']*row['xi'] == q,
       'deep_active_fixture_keeps_relative_gap_and_product')
    ck(qp/(4*(1+row['u']*row['xi'])) > 4 and row['m'] >= q//4,
       'deep_active_integer_cutoff_nonempty_control')
    # A moderate phase checks that the stronger proof does not first
    # assume a large geometric logarithm or xi<1/16.
    xi = Q(2, 3)
    y = Q(p, q) - xi/(q*q*(1+Q(qp, q)*xi))
    N = 3*q*(3*q+2*qp)
    delta = Q(1, 2*N)
    row = [r for r in stages(y, N) if r['j'] == 5][0]
    ck(row['xi'] == xi and row['u']*row['q'] == qp >= 32,
       'moderate_phase_has_same_deep_convergent')
    ck((row['r']-y)/delta > 1 and row['n']*xi > Q(q, 4),
       'all_phase_active_integer_cutoff_nonempty_control')
    ck(qp/(4*(1+row['u']*xi)) > 4 and row['m'] >= q//4,
       'all_phase_refinement_does_not_assume_tiny_phase')
    return result


def physical_controls():
    path = ROOT/'r564/parity_cutoff.json'
    old = json.loads(path.read_text())['physical']
    for name, expected in old['inputs_sha256'].items():
        ck(sha(ROOT/name) == expected, 'unchanged_original_physical_supplier_fingerprint')
    supplier_path = ROOT/'r558/joint_supplier.json'
    supplied = json.loads(supplier_path.read_text())
    Y = arb(supplied['physical']['fresh_Y_ball_absolute_precision_retained'])
    qs, qp = map(int, old['full_prefix_denominators'])
    alpha = (arb(5).sqrt()-1)/2
    Bsharp = alpha/(qs+qp*alpha)
    Pplus = arb(old['prefix_through_stage2767'][1]).upper()
    Cerror = arb(old['complete_prefix_and_tail_error_debit'][1]).upper()
    Tsharp = (Y-arb(61)/4-Pplus-Cerror)/Bsharp
    L = arb('8.73e4056')
    ck(Tsharp > L, 'same_complete_error_forces_uncancelled_log_above_L')
    ck(L > arb(16).log(), 'responsible_phase_below_one_sixteenth')
    qmin = 2*qs+qp
    ck(qmin > 5, 'every_eligible_actual_denominator_exceeds_five')
    ck(qs+qp >= 32, 'every_eligible_previous_denominator_pays_cutoff_defect')
    # The integer floor is taken before outward real serialization.
    m_lower = arb(qmin//4)
    ck(m_lower > arb('5.857e1424'), 'original_next_cutoff_concrete_lower_bound')
    ck(Bsharp > 0 and Y-arb(61)/4-Pplus-Cerror > 0,
       'same_original_signed_margin_is_strictly_positive')
    geometry_gain = 2*arb(qmin).log()-arb(2).log()
    old_gain = -Bsharp.log()
    ck(geometry_gain > arb('6563.377'), 'actual_gap_additive_geometry_gain')
    ck(geometry_gain-old_gain > arb('3281.547'),
       'geometry_strictly_improves_previous_additive_cutoff_gain')
    return dict(inputs_sha256={str(path.relative_to(ROOT)): sha(path),
                               str(supplier_path.relative_to(ROOT)): sha(supplier_path)},
                required_uncancelled_odd_log=outer(Tsharp),
                eligible_odd_stage_lower=2769,
                minimal_eligible_convergent_denominator=outer(arb(qmin)),
                next_cutoff_nonstrict_integer_lower=outer(m_lower),
                simple_next_cutoff_strict_lower='5.857e1424',
                actual_log_inverse_gap_additive_gain=outer(geometry_gain),
                previous_cutoff_additive_gain=outer(old_gain),
                additional_gain_over_previous_cutoff=outer(geometry_gain-old_gain),
                effective_weight='max(0,w_j-2*max(0,1-(r_j-y)/Delta)/q_j)',
                original_roots_excluded=False,
                inherited_physical_suppliers_compiled=False,
                new_Lean_acceptance=False,
                changed_height_or_root_endpoints=False)


def main():
    controls = finite_controls()
    outside = outside_gap_controls()
    physical = physical_controls()
    data = dict(scope='written joint finite-wall theorem; supporting controls only',
                source_sha256=sha(Path(__file__)), assertions=dict(COUNTS),
                total_assertions=sum(COUNTS.values()),
                finite_controls=controls, outside_gap_controls=outside,
                physical=physical)
    (HERE/'joint_walls.json').write_text(json.dumps(data, indent=2)+'\n')
    print(json.dumps(dict(total_assertions=data['total_assertions'],
                         finite_controls=controls, physical=physical), indent=2))


if __name__ == '__main__':
    main()
