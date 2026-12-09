"""Independent exact controls for midpoint-shifted convergent blocks.

Written-mathematics support only. The physical supplier remains conditional.
No producer imports, Lean checks, quadrature rerun or original-root uniqueness.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import gcd
from pathlib import Path
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNT = Counter()
BITS = 160
UNIT = 1 << BITS


def check(value, label):
    assert value, label
    COUNT[label] += 1


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def asball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def endpoints(x):
    return [x.lower().str(80), x.upper().str(80)]


def bernoulli(t, order):
    t %= 1
    if order == 2:
        return t*t-t+Q(1, 6)
    return t**3-Q(3, 2)*t*t+t/2


def continued_fraction(A, S):
    digits, ps, qs = [], [0], [1]
    u, v = A, S
    pm, p, qm, q = 1, 0, 0, 1
    while u:
        a, rem = divmod(v, u)
        digits.append(a)
        pm, p = p, a*p+pm
        qm, q = q, a*q+qm
        ps.append(p)
        qs.append(q)
        u, v = rem, u
    return digits, ps, qs


def block(q, nextq, order):
    perturb = Q(q*q//4, q*nextq)
    if order == 2:
        return Q(1, 6*q)+perturb
    return Q(1, 8*q*q)+perturb/2


def ceil_scaled(x):
    return -((-x.numerator*UNIT)//x.denominator)


def budget(A, S, B):
    """Uniform for every prefix n <= B < S; exact upward dyadic caps."""
    assert 1 <= B < S
    digits, ps, qs = continued_fraction(A, S)
    J = next(i for i in range(1, len(qs)) if qs[i] > B)
    caps = [min(digits[i]-(i == 0), B//qs[i]) for i in range(J)]
    c2u = sum(d*ceil_scaled(block(qs[i], qs[i+1], 2))
              for i, d in enumerate(caps))
    c3u = sum(d*ceil_scaled(block(qs[i], qs[i+1], 3))
              for i, d in enumerate(caps))
    c2u += ceil_scaled(Q(B, 6*S*S))
    return {'J': J, 'caps': caps, 'C2': Q(c2u, UNIT),
            'C3': Q(c3u, UNIT), 'first_larger_q': qs[J]}


def greedy(n, qs):
    digits = [0]*(len(qs)-1)
    remaining = n
    for i in reversed(range(len(digits))):
        digits[i], remaining = divmod(remaining, qs[i])
    assert remaining == 0
    return digits


def exact_blocks():
    for S in range(2, 33):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            ds, ps, qs = continued_fraction(A, S)
            check(qs[-1] == S and ps[-1] == A,
                  'canonical_reduced_final_convergent')
            check(ds[-1] >= 2, 'canonical_final_digit')
            for i, q in enumerate(qs[:-1]):
                delta = Q(A, S)-Q(ps[i], q)
                check(abs(delta) <= Q(1, q*qs[i+1]),
                      'exact_convergent_error_inequality')
                check(sum((abs(Q(k)-Q(q+1, 2)) for k in range(1, q+1)), Q(0))
                      == q*q//4, 'exact_midpoint_deviation_sum')
                for theta in (Q(-1, 7), Q(0), Q(1, 12), Q(1, 2), Q(6, 7), Q(1)):
                    phase = theta+Q(q+1, 2)*delta
                    for r in (2, 3):
                        actual = sum((bernoulli(theta+k*Q(A, S), r)
                                      for k in range(1, q+1)), Q(0))
                        grid = sum((bernoulli(phase+k*Q(ps[i], q), r)
                                    for k in range(1, q+1)), Q(0))
                        check(grid == bernoulli(q*phase, r)/q**(r-1),
                              'exact_shifted_grid_multiplication_B'+str(r))
                        check(abs(actual-grid) <= abs(delta)*(q*q//4)/(1 if r == 2 else 2),
                              'exact_shifted_block_Lipschitz_B'+str(r))
                        check(abs(actual) <= block(q, qs[i+1], r),
                              'exact_shifted_block_bound_B'+str(r))
            # Full-period multiplication holds for arbitrary theta, but
            # cancellation with mu requires the actual rational orbit phase.
            for theta in (Q(0), Q(1, 3), Q(A, S)):
                for r in (2, 3):
                    actual = sum((bernoulli(theta+k*Q(A, S), r)
                                  for k in range(1, S+1)), Q(0))
                    check(actual == bernoulli(S*theta, r)/S**(r-1),
                          'exact_arbitrary_phase_full_period_B'+str(r))


def exact_prefixes_and_abel():
    for S in range(2, 66):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            ds, ps, qs = continued_fraction(A, S)
            cg = budget(A, S, S-1)
            pref = {2: Q(0), 3: Q(0)}
            arrays = {2: [Q(0)], 3: [Q(0)]}
            for n in range(1, 3*S+1):
                for r in (2, 3):
                    value = bernoulli(Q(n*A, S), r)-(Q(1, 6*S*S) if r == 2 else 0)
                    arrays[r].append(value)
                    pref[r] += value
                    check(abs(pref[r]) <= cg['C'+str(r)],
                          'exact_global_centered_prefix_B'+str(r))
                if n < S:
                    local = budget(A, S, n)
                    gd = greedy(n, qs)
                    check(sum(d*q for d, q in zip(gd, qs)) == n,
                          'exact_greedy_reconstruction')
                    check(gd[0] <= ds[0]-1 and all(gd[i] <= ds[i] for i in range(1, len(gd))),
                          'exact_greedy_digit_caps_with_duplicate_q1')
                    check(all(gd[i] <= local['caps'][i] for i in range(local['J'])),
                          'exact_cutoff_digit_caps')
                    for r in (2, 3):
                        check(abs(pref[r]) <= local['C'+str(r)],
                              'exact_local_centered_prefix_B'+str(r))
                if n % S == 0:
                    check(pref[2] == pref[3] == 0, 'exact_rational_period_cancellation')
            K, B, N = max(1, S//5), max(2, S//2), 3*S
            if B >= S:
                continue
            cb, ck = budget(A, S, B), budget(A, S, K)
            for r in (2, 3):
                P = [Q(0)]
                for value in arrays[r][1:]:
                    P.append(P[-1]+value)
                direct = sum((arrays[r][n]/n**r for n in range(K+1, N+1)), Q(0))
                transformed = -P[K]/(K+1)**r+P[N]/N**r
                transformed += sum((P[n]*(Q(1, n**r)-Q(1, (n+1)**r))
                                    for n in range(K+1, N)), Q(0))
                check(direct == transformed, 'exact_Abel_endpoint_identity_B'+str(r))
                radius = (ck['C'+str(r)]+cb['C'+str(r)])/(K+1)**r
                radius += (cg['C'+str(r)]-cb['C'+str(r)])/(B+1)**r
                check(abs(direct) <= radius+2*cg['C'+str(r)]/(N+1)**r,
                      'exact_local_global_Abel_debit_B'+str(r))


def log_grid_controls():
    for A, S in ((1, 2), (2, 3), (3, 7), (8, 13), (17, 31)):
        for K in sorted(set((1, S//2, S-1))):
            cb = budget(A, S, K)
            mu = Q(1, 6*S*S)
            for h in (Q(1, 4), Q(1)):
                for M in (1, 7):
                    H = asball(h)
                    e = (-M*H).exp()
                    for a in (-1, 0, 1):
                        radius = asball(mu)*e/2
                        radius += asball(cb['C2'])*e**2/(2*arb(1).exp())
                        radius += abs(a)*asball(cb['C3'])*e**3/18
                        sample = arb(0)
                        cap = Q(0)
                        for n in range(1, K+1):
                            cap += abs(n*bernoulli(Q(n*A, S), 2)-a*bernoulli(Q(n*A, S), 3)/3)
                        for j in range(-M-60, -M):
                            t = (j*H).exp()
                            value = sum(((n*asball(bernoulli(Q(n*A, S), 2))
                                          -a*asball(bernoulli(Q(n*A, S), 3))/3)
                                         *(-n*t).exp() for n in range(1, K+1)), arb(0))
                            sample += H*t**3*value/2
                        omitted = H*asball(cap)*(-3*(M+60)*H).exp()/(2*(3*H).expm1())
                        check(abs(sample)+omitted < radius,
                              'directed_finite_exact_weighted_log_left_grid')


def exact_shifted_intervals_and_rebased_abel():
    for S in range(2, 27):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            cg = budget(A, S, S-1)
            local = {n: budget(A, S, n) for n in range(1, S)}
            for shift in range(S):
                values = {2: [Q(0)], 3: [Q(0)]}
                prefixes = {2: Q(0), 3: Q(0)}
                for n in range(1, 3*S+1):
                    for r in (2, 3):
                        v = bernoulli(Q((shift+n)*A, S), r)
                        if r == 2:
                            v -= Q(1, 6*S*S)
                        values[r].append(v)
                        prefixes[r] += v
                        check(abs(prefixes[r]) <= cg['C'+str(r)],
                              'exact_integer_shift_global_interval_B'+str(r))
                        if n < S:
                            check(abs(prefixes[r]) <= local[n]['C'+str(r)],
                                  'exact_integer_shift_local_interval_B'+str(r))
                    if n % S == 0:
                        check(prefixes[2] == prefixes[3] == 0,
                              'exact_integer_shift_full_period_cancellation')
                K, B, N = max(1, S//3), S-1, 3*S
                if K >= B or shift not in (0, 1, S-1):
                    continue
                cb = local[B]
                for r in (2, 3):
                    P = {K: Q(0)}
                    for n in range(K+1, B+1):
                        P[n] = P[n-1]+values[r][n]
                    direct = sum((values[r][n]/n**r for n in range(K+1, B+1)), Q(0))
                    abel = P[B]/B**r
                    abel += sum((P[n]*(Q(1, n**r)-Q(1, (n+1)**r))
                                 for n in range(K+1, B)), Q(0))
                    check(direct == abel, 'exact_rebased_finite_Abel_identity_B'+str(r))
                    check(abs(direct) <= cb['C'+str(r)]/(K+1)**r,
                          'exact_rebased_finite_Abel_debit_B'+str(r))
                    P = {B: Q(0)}
                    for n in range(B+1, N+1):
                        P[n] = P[n-1]+values[r][n]
                    following = sum((values[r][n]/n**r for n in range(B+1, N+1)), Q(0))
                    abel = P[N]/N**r
                    abel += sum((P[n]*(Q(1, n**r)-Q(1, (n+1)**r))
                                 for n in range(B+1, N)), Q(0))
                    check(following == abel, 'exact_rebased_global_Abel_identity_B'+str(r))
                    check(abs(following) <= cg['C'+str(r)]/(B+1)**r,
                          'exact_rebased_global_Abel_debit_B'+str(r))
                    check(abs(direct+following) <= cb['C'+str(r)]/(K+1)**r
                          +cg['C'+str(r)]/(B+1)**r,
                          'exact_rebased_combined_tail_debit_B'+str(r))


def physical():
    ctx.prec = 16000
    inp = read(ROOT/'r519/input.json')
    src = read(ROOT/'r519/source704.json')
    sm = read(ROOT/'r519/smooth.json')
    geo = read(ROOT/'r519/anchor_exclusion.json')
    supplier = read(ROOT/'r558/joint_supplier.json')['physical']
    oldcf = read(ROOT/'r560/finite_wilton.json')['original_band']['digits']
    A, S = int(inp['A']), int(inp['S'])
    K, B = 1 << 367, 1 << 383
    check((src['K_bits'], src['left'], src['right'], src['p']) == (367, 22804, 562, 704),
          'unchanged_finite_quadrature_schedule')
    check(gcd(A, S) == 1 and K < B < S, 'physical_exact_cutoff_order')
    ds, ps, qs = continued_fraction(A, S)
    check((len(ds), sum(ds)) == (2748, 31250), 'physical_same_canonical_fraction')
    kb, bb, gb = (budget(A, S, cutoff) for cutoff in (K, B, S-1))
    a = abs(asball(Q(int(inp['a_num']), int(inp['a_den']))))
    mu = asball(Q(1, 6*S*S))
    h, M = arb(1)/90, 22804
    e = (-M*h).exp()
    leftparts = [mu*e/2, asball(kb['C2'])*e**2/(2*arb(1).exp()),
                 a*asball(kb['C3'])*e**3/18]
    sourceparts = [mu/K, 2*asball(bb['C2'])/arb(K+1)**2,
                   asball(gb['C2'])/arb(B+1)**2,
                   a/3*(2*asball(bb['C3'])/arb(K+1)**3
                        +asball(gb['C3'])/arb(B+1)**3)]
    left, conservative_source = sum(leftparts, arb(0)), sum(sourceparts, arb(0))
    conservative_sourceparts = sourceparts
    sourceparts = [mu/K, asball(bb['C2'])/arb(K+1)**2,
                   asball(gb['C2'])/arb(B+1)**2,
                   a/3*(asball(bb['C3'])/arb(K+1)**3
                        +asball(gb['C3'])/arb(B+1)**3)]
    source = sum(sourceparts, arb(0))
    exactsource = mu/K
    for r in (2, 3):
        term = asball(kb['C'+str(r)]+bb['C'+str(r)])/arb(K+1)**r
        term += asball(gb['C'+str(r)]-bb['C'+str(r)])/arb(B+1)**r
        exactsource += term*(1 if r == 2 else a/3)
    unchanged = [arb(src['error_components'][k]).upper() for k in ('discretization', 'right')]
    radius = left.upper()+source.upper()+sum(unchanged, arb(0))
    check(radius < arb('3e-219'), 'physical_denominator_aware_analytic_radius')
    finite = arb(src['approximation'])
    check(finite.rad() >= arb(src['arithmetic_radius']).upper(),
          'physical_serialized_arithmetic_radius_retained')
    complete = finite+arb(0, radius.upper())
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(t).upper() for t in sm['Green_error_components']), arb(0)).upper())
    F0 = smooth-complete+arb(0, green)
    Y = arb(supplier['fresh_Y_ball_absolute_precision_retained'])
    qc, rc, pn, pv, integer = (int(inp[k]) for k in
                               ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, qp = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])
    z = (1+Q(253213163, 1337468359))/(2+Q(253213163, 1337468359))
    v = (p+pp*z)/(q+qp*z)
    star = integer+(pn+pv*v)/(qc+rc*v)
    R = Q(1, 2*star.denominator**2)
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    pp2, p2, qp2, q2 = 1, 0, 0, 1
    for digit in oldcf+[35, 2]:
        pp2, p2 = p2, digit*p2+pp2
        qp2, q2 = q2, digit*q2+qp2
    center = integer+Q(p2, q2)
    endpoint = integer+Q(2*p2+pp2, 2*q2+qp2)

    def omega(t):
        return t*(-t.log()+arb(3)/2)

    def transported(point):
        d = asball(point-yc)
        return F0+Y*d+arb(0, (14*d+omega(d)).upper())

    Fstar, Fcenter = transported(star), transported(center)
    reach = asball(center-endpoint)
    debit = (Y+14)*reach+omega(reach)
    flo = Fcenter.lower()-debit.upper()
    check(Fstar < 0 and Fcenter > 0 and flo > 0,
          'physical_original_cusp_and_whole_selected_cylinder_signs')
    rho = asball(6*R)
    L = -rho.log()+arb(3)/2
    rootlo = -Fstar.upper()/(Y.upper()+14+L)
    roothi = -Fstar.lower()/(Y.lower()-14-L)
    check(rootlo > rho and roothi < asball(14*R), 'physical_refined_root_band_inside_supplier')
    check(roothi < asball(endpoint-star), 'physical_selected_cylinder_disjoint_from_band')
    bandsigns = {}
    for multiplier in (Q(6), Q(10), Q(1001, 100), Q(501, 50), Q(14)):
        value = transported(star+multiplier*R)
        bandsigns[str(multiplier)] = endpoints(value)

    # The rational outward bracket permits exact CF comparisons independent
    # of decimal serialization of the much longer coordinate itself.
    offset_lo = Q(int((rootlo/asball(R)*10**15).lower().floor().unique_fmpz()), 10**15)
    offset_hi = Q(int((roothi/asball(R)*10**15).upper().ceil().unique_fmpz()), 10**15)
    check(asball(offset_lo) < rootlo/asball(R)
          and asball(offset_hi) > roothi/asball(R),
          'physical_exact_rational_outward_root_bracket')
    root_bracket = (star+offset_lo*R, star+offset_hi*R)
    root_digits = []
    for point in root_bracket:
        fractional = point-integer
        dd, _, _ = continued_fraction(fractional.numerator, fractional.denominator)
        root_digits.append(dd)
    common = 0
    while common < min(map(len, root_digits)) and root_digits[0][common] == root_digits[1][common]:
        common += 1
    check(common == 2767 and root_digits[0][:common] == oldcf+[34, 17],
          'exact_refined_band_common_CF_prefix_2767')
    # A fixed CF cylinder is an interval, because its residual coordinate
    # is a monotone fractional linear map with nonzero determinant.
    ppn, pn2, qpn, qn = 1, 0, 0, 1
    for digit in oldcf+[34]:
        ppn, pn2 = pn2, digit*pn2+ppn
        qpn, qn = qn, digit*qn+qpn
    check(abs(ppn*qn-pn2*qpn) == 1, 'exact_common_prefix_nonzero_Mobius_determinant')
    residuals, inverse_denominators = [], []
    for point in root_bracket:
        fractional = point-integer
        inverse_denominator = fractional*qpn-ppn
        inverse_denominators.append(inverse_denominator)
        residual = (pn2-fractional*qn)/inverse_denominator
        check(0 < residual < 1, 'exact_refined_band_common_cylinder_residual')
        residuals.append(1/residual)
    check(inverse_denominators[0]*inverse_denominators[1] > 0,
          'exact_CF_inverse_no_pole_across_root_bracket')
    check(min(residuals).numerator//min(residuals).denominator == 17
          and max(residuals).numerator//max(residuals).denominator == 17,
          'exact_monotone_complete_quotient_digit_pinned_17')
    odd_pp, odd_p, odd_qp, odd_q = ppn, pn2, qpn, qn
    odd_pp, odd_p = odd_p, 17*odd_p+odd_pp
    odd_qp, odd_q = odd_q, 17*odd_q+odd_qp
    odd_tails = []
    for point in root_bracket:
        fractional = point-integer
        odd_tail = (odd_p-fractional*odd_q)/(fractional*odd_qp-odd_pp)
        check(0 < odd_tail < 1, 'exact_stage2767_tail_strictly_between_zero_and_one')
        odd_tails.append(odd_tail)

    original_window = arb(sm['original_window_coordinate'])
    supplier_segments = {}

    def verify_supplier_segment(label, leftpoint, rightpoint):
        check(leftpoint <= rightpoint, 'exact_supplier_segment_endpoint_order')
        leftwindow = original_window+Y*asball(leftpoint-yc)
        rightwindow = original_window+Y*asball(rightpoint-yc)
        check(Y > 0 and abs(leftwindow) < 1 and abs(rightwindow) < 1,
              'physical_original_smooth_supplier_entire_segment')
        supplier_segments[label] = {'left_window': endpoints(leftwindow),
                                    'right_window': endpoints(rightwindow)}

    verify_supplier_segment('anchor_to_original_6R_14R_band', yc, star+14*R)
    verify_supplier_segment('new_root_bracket', *root_bracket)
    branch_results = {}
    for k in (16, 17, 18):
        ppb, pb, qpb, qb = 1, 0, 0, 1
        for digit in oldcf+[34, k]:
            ppb, pb = pb, digit*pb+ppb
            qpb, qb = qb, digit*qb+qpb
        check(ppb*qb-pb*qpb == -1, 'exact_new_odd_branch_cusp_orientation')
        branch_center = integer+Q(pb, qb)
        branch_left = integer+Q(2*pb+ppb, 2*qb+qpb)
        check(star+6*R < branch_left < branch_center < star+14*R,
              'exact_new_branch_full_half_cylinder_inside_supplier_band')
        verify_supplier_segment('anchor_to_branch_'+str(k), yc, branch_center)
        verify_supplier_segment('branch_'+str(k)+'_half_cylinder', branch_left, branch_center)
        value = transported(branch_center)
        width = asball(branch_center-branch_left)
        branch_debit = (Y+14)*width+omega(width)
        full_lower = value.lower()-branch_debit.upper()
        if k == 16:
            check(value > 0 and full_lower > 0,
                  'physical_new_k16_center_and_whole_half_cylinder_strict_positive')
            check(asball(offset_hi)*asball(R) < asball(branch_left-star),
                  'physical_new_k16_half_cylinder_disjoint_from_root_bracket')
        elif k == 17:
            check(value > 0, 'physical_new_k17_center_strict_positive')
            check(branch_left < root_bracket[1] and branch_center > root_bracket[0],
                  'exact_new_k'+str(k)+'_half_cylinder_intersects_root_bracket')
        else:
            check(value < 0, 'physical_new_k18_center_strict_negative')
            check(branch_center < root_bracket[0],
                  'exact_new_k18_half_cylinder_disjoint_from_root_bracket')
        branch_results[str(k)] = {'stage': len(oldcf)+2,
                                 'center_offset_in_R': endpoints(asball((branch_center-star)/R)),
                                 'left_half_endpoint_offset_in_R': endpoints(asball((branch_left-star)/R)),
                                 'F_at_center': endpoints(value),
                                 'whole_half_cylinder_transport_debit': endpoints(branch_debit),
                                 'F_lower_on_whole_half_cylinder': endpoints(full_lower),
                                 'strict_positive_half_cylinder': k == 16,
                                 'center_sign': 'negative' if k == 18 else 'positive',
                                 'whole_half_cylinder_unresolved': k == 17}

    def serialize_budget(b):
        return {'J': b['J'], 'sum_caps': sum(b['caps']),
                'C2_exact_dyadic': str(b['C2']), 'C3_exact_dyadic': str(b['C3']),
                'C2_enclosure': endpoints(asball(b['C2'])),
                'C3_enclosure': endpoints(asball(b['C3'])),
                'first_larger_q': str(b['first_larger_q'])}

    return {'input_sha256': digest(ROOT/'r519/input.json'), 'dyadic_bits': BITS,
            'K_bits': 367, 'B_bits': 383, 'fraction_length': len(ds), 'digit_sum': sum(ds),
            'at_K': serialize_budget(kb), 'at_B': serialize_budget(bb),
            'global': serialize_budget(gb), 'left_parts': list(map(endpoints, leftparts)),
            'source_parts': list(map(endpoints, sourceparts)),
            'left_debit': endpoints(left), 'source_debit': endpoints(source),
            'conservative_source_parts': list(map(endpoints, conservative_sourceparts)),
            'conservative_source_debit': endpoints(conservative_source),
            'sharpened_endpoint_source_debit': endpoints(exactsource),
            'unchanged_discretization_and_right': list(map(endpoints, unchanged)),
            'total_analytic_radius': endpoints(radius),
            'r562_improvement': endpoints(arb(read(ROOT/'r562/local_discrepancy.json')['physical']['new_analytic_radius'][1])/radius),
            'saved_serialized_arithmetic_radius': endpoints(finite.rad()),
            'complete_Green_radius': endpoints(green), 'F_at_anchor': endpoints(F0),
            'F_at_secondary_cusp': endpoints(Fstar), 'F_at_selected_center': endpoints(Fcenter),
            'selected_cylinder_debit': endpoints(debit), 'F_lower_on_whole_selected_cylinder': endpoints(flo),
            'all_root_offsets_in_R': [endpoints(rootlo/asball(R))[0], endpoints(roothi/asball(R))[1]],
            'transported_fixed_band_sign_enclosures': bandsigns,
            'exact_CF_outward_offset_bracket': [str(offset_lo), str(offset_hi)],
            'exact_common_CF_digits': common,
            'common_extension_after_inherited_2765': [34, 17],
            'pinned_next_digit_after_34': 17,
            'stage2767_tail_range': [endpoints(asball(min(odd_tails)))[0],
                                   endpoints(asball(max(odd_tails)))[1]],
            'stage2768_next_digit_upper': max((1/t).numerator//(1/t).denominator for t in odd_tails),
            'new_odd_stage_2767_branches': branch_results,
            'original_smooth_supplier_segments': supplier_segments,
            'new_quadrature_executed': False, 'new_Lean_evidence': False,
            'physical_supplier_conditional': True, 'original_root_uniqueness': False}


def main():
    ctx.prec = 256
    exact_blocks()
    exact_prefixes_and_abel()
    log_grid_controls()
    exact_shifted_intervals_and_rebased_abel()
    result = {'source_sha256': digest(Path(__file__)), 'counts': dict(COUNT),
              'physical': physical()}
    result['counts'] = dict(COUNT)
    result['total_assertions'] = sum(COUNT.values())
    (HERE/'independent_check.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
