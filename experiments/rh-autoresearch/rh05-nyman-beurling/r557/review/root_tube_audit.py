"""Independent exact checks for root-tube and gap-shell implications.

Requires Python >=3.12. These are scalar-envelope and interval controls,
not evaluations of the original physical graph and not Lean acceptance.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json
import sys

assert sys.version_info >= (3, 12)
HERE = Path(__file__).resolve().parent
counts = Counter()


def ck(test, name):
    assert test, name
    counts[name] += 1


def gap_witness(h1, h2, delta, d, D):
    """Exact feasibility of a closed interval product and a closed gap shell."""
    l1, u1 = h1
    l2, u2 = h2
    glo, ghi = delta+l2-u1, delta+u2-l1
    feasible = glo <= D and ghi >= d
    if not feasible:
        return None
    gap = max(d, glo)
    x = max(l1, l2-gap+delta)
    y = gap-delta+x
    ck(l1 <= x <= u1 and l2 <= y <= u2, 'constructed_product_witness')
    ck(d <= delta+y-x <= D, 'constructed_shell_witness')
    return x, y


def main():
    grid = [F(k, 4) for k in range(-3, 4)]
    intervals = [(a, b) for a in grid for b in grid if a <= b]
    for h1 in intervals:
        for h2 in intervals:
            for delta in (F(1, 8), F(1, 2), F(1), F(3, 2)):
                for d, D in ((F(1, 8), F(1, 8)), (F(1, 8), F(3, 8)),
                             (F(1, 2), F(1)), (F(1), F(2))):
                    answer = gap_witness(h1, h2, delta, d, D)
                    # Independent Fourier--Motzkin elimination of h2:
                    lower = max(h1[0], delta+h2[0]-D)
                    upper = min(h1[1], delta+h2[1]-d)
                    ck((answer is not None) == (lower <= upper),
                       'gap_condition_vs_independent_elimination')
    # Both edges are attainable, and equality is not an exclusion.
    ck(gap_witness((F(0), F(1)), (F(0), F(1)), F(2), F(1), F(1)) is not None,
       'lower_endpoint_equality_retained')
    ck(gap_witness((F(0), F(1)), (F(0), F(1)), F(2), F(3), F(3)) is not None,
       'upper_endpoint_equality_retained')

    for q in (1, 2, 3, 7):
        radius = F(1, 2*q*q)
        for A in (-2*radius/q, -radius/q, -radius/(2*q), F(0), radius/q):
            turning = -q*A
            for t in (radius/100, radius/2, radius):
                derivative_numerator = -(q*A+t)
                if A >= 0:
                    ck(derivative_numerator < 0, 'nonnegative_center_strictly_decreasing')
                else:
                    ck((derivative_numerator > 0) == (t < turning),
                       'negative_center_increasing_before_turn')
                    ck((derivative_numerator < 0) == (t > turning),
                       'negative_center_decreasing_after_turn')
                    ck((derivative_numerator == 0) == (t == turning),
                       'turning_equality_retained')

    # The same scalar-tube tests already imply the determinant allowance.
    for j in range(1, 9):
        d, D = F(1, 2**(j+1)), F(1, 2**j)
        eps = d/1024
        for q, Q in ((1, 1), (2, 3), (7, 5), (11, 13)):
            r1, r2 = min(eps, F(1, 2*q*q)), min(eps, F(1, 2*Q*Q))
            lam1, lam2 = 14+30*q*q*r1, 14+30*Q*Q*r2
            ck(lam1 <= 29 and lam2 <= 29, 'full_local_remainder_linearization')
            for h1 in (-r1, F(0), r1/3, r1):
                for h2 in (-r2, F(0), r2/2, r2):
                    for gap in (d, (d+D)/2, D):
                        delta = gap+h1-h2
                        ck(delta >= 1022*eps, 'actual_shell_bounds_center_gap')
                        for W in (F(1), F(3, 2), F(2)):
                            for s1 in (F(-1), F(-1, 3), F(0), F(1, 2), F(1)):
                                for s2 in (F(-1), F(-1, 3), F(0), F(1, 2), F(1)):
                                    R1, R2 = s1*lam1*abs(h1), s2*lam2*abs(h2)
                                    M = (W*R1-R2)/delta
                                    budget = (W*lam1*abs(h1)+lam2*abs(h2))/delta
                                    ck(abs(M) <= budget <= F(87, 1022),
                                       'nonempty_tubes_force_corrected_model_inside_budget')
    ck(F(87, 1022) < F(1, 8), 'strictly_below_previous_exclusion_threshold')
    # Saturation of the abstract envelope bound, not the literal physical weight.
    eps = F(1, 2*73**2)
    h1, h2, gap = -eps, eps, 1024*eps
    delta, W, R1, R2 = gap+h1-h2, F(2), 29*eps, -29*eps
    ck((W*R1-R2)/delta == F(87, 1022), 'abstract_envelope_sharpness_control')
    ck(delta == F(7, 73) and gap < 1, 'reduced_center_geometry_sharpness_control')

    out = {'status': 'supporting_exact_checks_passed',
           'assertions': sum(counts.values()), 'counts': dict(counts),
           'scope': 'independent scalar-envelope and exact-gap feasibility controls',
           'physical_roots_acquired': False,
           'complete_original_source_evaluated': False,
           'lean_compiled': False}
    (HERE/'root_tube_audit.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out))


if __name__ == '__main__':
    main()
