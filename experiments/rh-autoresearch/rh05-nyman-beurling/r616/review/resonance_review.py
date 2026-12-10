"""Exact rational checks of a finite resonance split at the original height.

The checks support a written proof; they are not Lean acceptance and do not
assert that an original fixed-level root pair exists or is excluded.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json
import sys

assert sys.version_info >= (3, 12)
COUNTS = Counter()


def ck(test, label):
    assert test, label
    COUNTS[label] += 1


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def frac(x):
    return x-floor(x)


def harmonic(n):
    return sum((F(1, k) for k in range(1, n+1)), F())


def residue(m, theta):
    return F() if m % theta.denominator == 0 else 2*frac(m*theta)-1


def rotation(w, L):
    return sum(((2*frac(m*w)-1)/m for m in range(1, L+1)), F())


def primitive(w, q, qp, m, j):
    d = q+qp*w
    return -F(2, qp*qp)/d+(F(q, qp*qp)+F(2*j+1, 2*m*qp))/d**2


def row_integral(a, b, q, qp, m):
    if b <= a:
        return F()
    cuts = sorted({a, b} | {F(j, m) for j in range(floor(m*a)+1, ceil(m*b))})
    ans = F()
    for left, right in zip(cuts, cuts[1:]):
        j = floor(m*(left+right)/2)
        ans += primitive(right, q, qp, m, j)-primitive(left, q, qp, m, j)
    return ans


def weight(a, b, q, qp):
    return ((q+qp*a)**-2-(q+qp*b)**-2)/(2*qp)


def exact_cases():
    cases = 0
    centers = [F(0), F(1), F(1, 2), F(1, 3), F(2, 3), F(2, 5), F(1, 13)]
    for q, qp in [(5, 1), (5, 3), (7, 2)]:
        for theta in centers:
            s = theta.denominator
            radius = F(1, 8*s)
            if theta == 0:
                a, b = radius/3, radius
            elif theta == 1:
                a, b = 1-radius, 1-radius/3
            else:
                a, b = theta-radius/3, theta+radius
            da, db = q+qp*a, q+qp*b
            ell = b-a
            delta = ell/(da*db)
            N = ceil(1/(2*delta))
            M = floor(F(N)/da)
            T = max(abs(a-theta), abs(b-theta))
            K = ceil(1/(s*T))-1
            ck(F(1, 2) <= N*delta < 1, 'literal_global_N')
            ck(K*s*T < 1, 'strict_low_residue_tube')
            ck(K*db < N, 'all_low_rows_active')
            ck(ell*M > 2, 'full_N_tube_impossible_all_denominators')
            ck(K >= 1/(2*s*T), 'maximal_strict_split_lower_bound')
            Q = q*s+qp*theta.numerator
            for w in [a, b, (a+b)/2, theta]:
                if not a <= w <= b:
                    continue
                low = rotation(w, K)
                A = sum((residue(m, theta)/m for m in range(1, K+1)), F())
                sign = 1 if w < theta else -1
                formula = 2*K*(w-theta)+A+sign*harmonic(K//s)/s
                ck(low == formula, 'exact_low_rotation_with_integer_convention')
                ck(F(N)/(s*(q+qp*w)) == F(N)/(Q+s*qp*(w-theta)),
                   'physical_denominator_Q_not_terminal_s')
            beta = (1/da+1/db)/2
            dt = q+qp*theta
            Jt = (1-dt*beta)/qp
            # Direct primitive for the signed first moment.
            direct_Jt = (-1/db+dt/(2*db**2)+1/da-dt/(2*da**2))/(qp*qp*delta)
            ck(Jt == direct_Jt, 'joint_first_moment_exact')
            ck(abs(Jt) <= T*beta, 'first_moment_radius_bound')
            if theta <= a:
                Js = -beta
            elif theta >= b:
                Js = beta
            else:
                Js = (da**-2+db**-2-2*dt**-2)/(2*qp*delta)
            direct_Js = ((weight(a, min(theta, b), q, qp) if theta > a else F())
                         -(weight(max(theta, a), b, q, qp) if theta < b else F()))/delta
            ck(Js == direct_Js, 'signed_kink_joint_weight_exact')
            low_integral = sum((row_integral(a, b, q, qp, m)
                                for m in range(1, K+1)), F())/delta
            A = sum((residue(m, theta)/m for m in range(1, K+1)), F())
            C = F(((s-1)*(s-1))//4, s)
            Ds = harmonic(s-1)+C/s
            ck(abs(A) <= Ds, 'uniform_finite_residue_bound_Ds')
            profile = beta*A+2*K*Jt+harmonic(K//s)*Js/s
            ck(low_integral == profile, 'exact_integrated_low_resonance_profile')
            full = F()
            high = F()
            for m in range(1, M+1):
                end = min(b, F(N-m*q, m*qp))
                row = row_integral(a, end, q, qp, m)
                ck(abs(row) <= F(1, 4*m*m)/da**3,
                   'centered_B2_single_moving_row_bound')
                full += row/delta
                if m > K:
                    high += row/delta
                for j in range(ceil(m*a), floor(m*b)+1):
                    w = F(j, m)
                    ck((q*m+qp*j <= N) == (w <= F(N-m*q, m*qp)),
                       'unreset_original_height_mask')
            ck(full == profile+high, 'complete_original_cutoff_split')
            B = db/(4*ell*da*da*K)
            ck(abs(high) <= B, 'joint_high_tail_bound')
            ck(abs(2*K*Jt) < 2*beta/s, 'low_drift_budget')
            if a <= theta <= b:
                ck(ell/2 <= T <= ell, 'common_rational_radius_range')
                ck(B <= db*s/(2*da*da), 'common_resonance_coarse_high_budget')
                Btotal = beta*(Ds+F(2, s))+db*s/(2*da*da)
                ck(abs(full-Js*harmonic(K//s)/s) <= Btotal,
                   'signed_common_resonance_joint_budget')
                ck((Js > 0) == (dt**-2 < (da**-2+db**-2)/2),
                   'weighted_median_sign_equivalence')
                if da > 5 and db/da < F(9, 8) and s <= da:
                    ck(Btotal < F(25, 16)+F(5, 4)/da < F(29, 16) < 2,
                       'actual_chart_small_denominator_budget_below_two')
                    ck(dt*beta < F(17, 16), 'physical_Q_coefficient_comparison')
                    ck(s/beta > F(16, 17)*Q, 'physical_Q_return_gap_factor')
                    ck(da*db*s*s > 6, 'positive_log_correction_using_e_below_three')
            cases += 1
    return cases


def periodic_checks():
    cases = 0
    from math import gcd
    for s in range(1, 33):
        hs = [0] if s == 1 else [h for h in range(1, s) if gcd(h, s) == 1]
        C = F(((s-1)*(s-1))//4, s)
        for h in hs:
            theta = F(h, s)
            block = [residue(m, theta) for m in range(1, s+1)]
            ck(sum(block, F()) == 0, 'mean_zero_residue_period')
            ck(sum((x for x in block if x > 0), F()) == C,
               'exact_total_positive_mass')
            for start in range(s):
                acc = F()
                for size in range(1, 2*s+1):
                    acc += block[(start+size-1) % s]
                    ck(abs(acc) <= C, 'all_cyclic_partial_sum_bound')
            # Abel's summation estimate, checked against a far finite truncation.
            for K in [0, 1, s-1, s, 2*s+1]:
                value = sum((residue(m, theta)/m for m in range(1, K+1)), F())
                ck(abs(value) <= harmonic(s-1)+C/s, 'all_K_uniform_residue_bound_Ds')
                for end in [K+s, K+3*s, K+5*s]:
                    tail = sum((residue(m, theta)/m for m in range(K+1, end+1)), F())
                    ck(abs(tail) <= C/F(K+1), 'finite_tail_abel_bound')
            cases += 1
    return cases


def boundary_checks():
    cases = 0
    for q, qp in [(5, 1), (7, 2)]:
        for theta in [F(1, 2), F(2, 5)]:
            s = theta.denominator
            radius = F(1, 8*s)
            for side in [-1, 1]:
                a, b = (theta-radius, theta) if side == -1 else (theta, theta+radius)
                da, db = q+qp*a, q+qp*b
                delta = (b-a)/(da*db)
                N = ceil(1/(2*delta))
                K = ceil(1/(s*radius))-1
                beta = (1/da+1/db)/2
                dt = q+qp*theta
                Js = side*(-beta)
                ck(Js == (da**-2+db**-2-2*dt**-2)/(2*qp*delta),
                   'rational_endpoint_signed_weight')
                A = sum((residue(m, theta)/m for m in range(1, K+1)), F())
                Jt = (1-dt*beta)/qp
                profile = beta*A+2*K*Jt+harmonic(K//s)*Js/s
                direct = sum((row_integral(a, b, q, qp, m)
                              for m in range(1, K+1)), F())/delta
                ck(profile == direct, 'rational_endpoint_integrated_profile')
                ck(rotation(theta, K) == A-harmonic(K//s)/s,
                   'integer_values_right_convention_at_either_endpoint')
                ck(K*db < N, 'rational_endpoint_original_cutoff_activation')
                ck((K >= s) == (s*s*radius < 1),
                   'nonzero_harmonic_equivalent_exceptional_approximation')
                cases += 1
    return cases


if __name__ == '__main__':
    result = {'exact_integral_cases': exact_cases(),
              'periodic_residue_cases': periodic_checks(),
              'rational_endpoint_cases': boundary_checks(),
              'supporting_assertions': dict(COUNTS),
              'assertion_total': sum(COUNTS.values()),
              'original_fixed_level_root_exclusion': 'unproved',
              'lean_acceptance': False}
    dest = Path(__file__).with_suffix('.json')
    dest.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))
