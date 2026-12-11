"""Independent exact checks of signed Bernoulli secants and rational cusps.

The complete series remainder is proved analytically from the range width 1/4.
Finite checks cover seams, negative inputs, cutoff rounding and actual chart
arithmetic. They do not claim a computed original root or Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
import math
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
C = Counter()


def ck(test, label):
    assert test, label
    C[label] += 1


def fl(x):
    return x.numerator // x.denominator


def frac(x):
    return x - fl(x)


def B(x):
    u = frac(x)
    return u*u-u+Q(1, 6)


def ab(q):
    return arb(q.numerator)/q.denominator


def rd(rel):
    return json.loads((ROOT/rel).read_text())


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    ctx.prec = 512
    for y in [Q(-8, 7), Q(-1), Q(0), Q(1, 13), Q(1, 2), Q(5, 3), Q(17, 7)]:
        for d in [Q(1, 3), Q(2, 7), Q(1, 6), Q(1, 9)]+[Q(1, 2**j) for j in range(2, 11)]:
            N = -fl(-1/(2*d))
            ck(Q(1, 2) <= N*d < 1, 'literal_cutoff_half_open_bounds')
            direct = Q(0)
            baseline = Q(0)
            correction = Q(0)
            for n in range(1, N+1):
                u, v = frac(n*y), frac(n*(y+d))
                k = fl(n*(y+d))-fl(n*y)
                ck(k in (0, 1), 'each_literal_head_crosses_at_most_once')
                endpoint = (B(n*(y+d))-B(n*y))/(n*n*d)
                proposed = (2*u-1)/n+d-2*k*v/(n*n*d)
                ck(endpoint == proposed, 'signed_single_term_identity_with_seams')
                direct += endpoint
                baseline += (2*u-1)/n
                correction += 2*k*v/(n*n*d)
            ck(direct == baseline+N*d-correction, 'exact_literal_finite_head_identity')
            ck(correction >= 0, 'left_endpoint_crossing_correction_is_nonpositive')
            tail_sample = sum(((B(n*(y+d))-B(n*y))/(n*n*d)
                               for n in range(N+1, N+65)), Q(0))
            ck(abs(tail_sample) <= 1/(4*N*d), 'direct_omitted_sample_below_complete_tail_bound')
            ck(1/(4*N*d) <= Q(1, 2), 'complete_literal_tail_radius_at_most_half')

    cusp_results = []
    for b in range(1, 18):
        numerators = [a for a in range(-b, 2*b+1) if math.gcd(a, b) == 1]
        if b == 1:
            numerators = [-1, 0, 1]
        for a in numerators:
            r = Q(a, b)
            sn = lambda n: Q(1) if n % b == 0 else 2*frac(n*r)-1
            ck(sum((sn(n) for n in range(1, b+1)), Q(0)) == 1,
               'rational_left_period_has_total_one')
            A = Q(0)
            for n in range(1, 3*b+1):
                ck(sn(n+b) == sn(n), 'rational_left_periodicity')
                A += sn(n)-Q(1, b)
                ck(abs(A) <= b, 'centered_periodic_partial_sums_bounded')
            for T in [2, 3, 5, 9, 16, 32]:
                for d in [Q(1, b*T), Q(2, b*(2*T+1))]:
                    K = fl(1/(b*d))
                    ck(K == T and 0 < d <= Q(1, 2*b), 'auxiliary_K_floor_not_literal_N')
                    H = sum((Q(1, n) for n in range(1, K+1)), Q(0))
                    head = Q(0)
                    coeff = Q(0)
                    for n in range(1, K+1):
                        endpoint = (B(n*r)-B(n*(r-d)))/(n*n*d)
                        ck(endpoint == sn(n)/n-d, 'left_rational_cusp_head_including_integer_endpoints')
                        right_endpoint = (B(n*(r+d))-B(n*r))/(n*n*d)
                        ck(right_endpoint == (2*frac(n*r)-1)/n+d,
                           'right_rational_cusp_head_including_integer_endpoints')
                        ck(B(n*(-r)) == B(n*r) and B(n*(-r-d)) == B(n*(r+d)),
                           'termwise_evenness_transports_right_cusp_to_left_cusp')
                        head += endpoint
                        coeff += sn(n)/n
                    ck(head == coeff-K*d, 'negative_quadratic_head_retained')
                    ck(abs(coeff-H/b) <= b, 'finite_periodic_Abel_bound')
                    rad = 1/(4*K*d)
                    ck(rad <= Q(b, 2), 'complete_auxiliary_tail_charged')
                    L = -ab(d).log()/b
                    CB = arb(3)*b/2+((arb(2)*b).log()+1)/b
                    ck(ab(head-rad) >= L-CB, 'complete_rational_cusp_lower_constant')
                    ck(ab(head+rad) <= L+CB, 'complete_rational_cusp_upper_constant')
                    if a == 1 and b in (1, 2, 3, 7, 17) and T == 32 and d == Q(1, b*T):
                        cusp_results.append({'a': a, 'b': b, 'd': str(d),
                                             'head': str(head), 'tail_radius': str(rad)})

    # Actual unchanged physical chart, with no need to form 2^J.
    ctx.prec = 60000
    c = rd('r611/native_child.json')['centers'][-1]
    q, q0 = int(c['q']), int(c['qprev'])
    U0q = Q(*map(int, c['r']))*q
    ck(U0q.denominator == 1, 'full_physical_native_numerator')
    U0 = int(U0q)
    U1, rem = divmod(U0*q0+1, q)
    ck(rem == 0 and U1*q-U0*q0 == 1, 'full_physical_unimodular_input')
    D, E = 166884076*q+34305871*q0, 2768313*q+569074*q0
    P, R = 166884076*U0+34305871*U1, 2768313*U0+569074*U1
    ck(P*E-R*D == -1 and D > 0 and E > 0, 'physical_negative_chart_orientation')
    x = lambda v: (P*v+R)/(D*v+E)
    l = Q(1, 2)
    edge = 1-Q(1, 2**14)
    r = x(l)
    bcusp = r.denominator
    dist = r-x(edge)
    ck(dist > 0 and x(Q(0)) > r > x(edge), 'rational_cusp_strictly_inside_surviving_chart_band')
    eps = Q(1, 2**100000)
    ck(eps < dist and eps < x(Q(0))-r and eps < Q(1, 2*bcusp),
       'fixed_small_radius_inside_chart_on_both_sides_and_cusp_domain')
    Y = arb(rd('r558/joint_supplier.json')['physical']['fresh_Y_ball_absolute_precision_retained'])
    M = Y+1+5/Y
    Bup = 5*10**2631
    ck(M < Bup and bcusp >= 4, 'actual_smooth_upper_slope_below_integer_ceiling')
    J = 4*bcusp*(Bup+2*bcusp+1)
    ck(J > 100000, 'symbolic_dyadic_exponent_preserves_small_radius')
    ck(arb(2).log() > arb(1)/2, 'log_two_lower_bound')
    cb = arb(3)*bcusp/2+((arb(2)*bcusp).log()+1)/bcusp
    ck(cb < 2*bcusp, 'actual_complete_cusp_constant_below_twice_denominator')
    lower_slope = arb(J)*arb(2).log()/bcusp-cb
    ck(lower_slope > M, 'actual_source_secant_lower_bound_exceeds_G_upper_slope')
    barrier = arb(rd('r723/left_window.json')['retained_gap_barrier'])
    ck(arb(J)*arb(2).log() > barrier, 'symbolic_actual_pair_also_satisfies_inherited_gap_size')
    smooth = rd('r519/smooth.json')
    inp = rd('r519/input.json')
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    sr = arb(smooth['original_window_coordinate'])+Y*ab(r-yc)
    ck(-1 < sr < 1, 'actual_rational_cusp_in_original_window')
    ck(Y*ab(eps) < 1-abs(sr), 'actual_symbolic_pair_stays_in_original_window')
    paths = ['r611/native_child.json', 'r558/joint_supplier.json', 'r519/input.json',
             'r519/smooth.json', 'r723/left_window.json']
    out = {
        'scope': 'independent finite diagnostics of written complete-source secant and cusp proofs',
        'producer_artifacts_read_before_sealing': False,
        'dependency_sha256': {p: digest(ROOT/p) for p in paths},
        'program_sha256': digest(Path(__file__)),
        'literal_N': 'ceil(1/(2d)); for d=2^(-J), N=2^(J-1)',
        'literal_N_secant': 'sum((2{ny}-1)/n)+N*d-(2/d)*sum(k_n*{nz}/n^2)+R_N',
        'literal_complete_tail_bound': '|R_N|<=1/(4*N*d)',
        'left_rational_cusp': '|(Phi(r)-Phi(r-d))/d-log(1/d)/b|<=3*b/2+(log(2*b)+1)/b',
        'cusp_examples': cusp_results,
        'actual_cusp_chart_coordinate': '1/2',
        'actual_cusp_reduced_denominator': str(bcusp),
        'actual_cusp_reduced_denominator_digits': len(str(bcusp)),
        'actual_rational_cusp_window_coordinate': sr.str(100, more=True),
        'J': str(J),
        'J_digits': len(str(J)),
        'J_log_two': (arb(J)*arb(2).log()).str(100, more=True),
        'actual_G_upper_slope': M.str(100, more=True),
        'actual_Phi_secant_lower_bound': lower_slope.str(100, more=True),
        'uniform_all_pairs_upper_bound_refuted': True,
        'actual_F_nonmonotonicity_conditional_on_G_supplier': True,
        'both_original_root_equations_satisfied_by_constructed_pair': False,
        'original_root_pair_excluded': False,
        'analytic_suppliers_verified': False,
        'Lean_acceptance_claimed': False,
        'checks': dict(C), 'total_checks': sum(C.values())}
    (HERE/'secant_review.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: out[k] for k in ['actual_cusp_reduced_denominator_digits', 'J_digits',
        'J_log_two', 'actual_G_upper_slope', 'actual_Phi_secant_lower_bound', 'total_checks']}, indent=2))


if __name__ == '__main__':
    main()
