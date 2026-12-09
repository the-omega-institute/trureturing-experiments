"""Certified finite diagnostics for scalar cusp tubes and pair feasibility.

Requires Python >= 3.12 and python-flint. Rational/Arb controls validate the
written reduction; they do not acquire roots of the fixed physical graph.
Run from any directory. Output is written next to this source.
"""
from collections import Counter
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def ball(value):
    if isinstance(value, arb):
        return value
    value = Q(value)
    return arb(value.numerator) / value.denominator


def jfun(t, A, b, q):
    return q*ball(A)/ball(t) + q*ball(b) - ball(t).log()


def model(t, A, b, q):
    if t == 0:
        return ball(A)
    return ball(A) + ball(b)*ball(t) - ball(t)*ball(t).log()/q


def crossing(left, right, A, b, q, level, increasing, iterations=90):
    """Outward rational bracket, assuming strict certified endpoint signs."""
    def value(t):
        z = jfun(t, A, b, q)-ball(level)
        return z if increasing else -z
    assert value(left) < 0 and value(right) > 0
    for _ in range(iterations):
        mid = (left+right)/2
        v = value(mid)
        if v < 0:
            left = mid
        elif v > 0:
            right = mid
        else:
            # An unresolved sign never licenses discarding either half.
            break
    ck(value(left) < 0 < value(right), 'outward_crossing_brackets')
    return left, right


def candidates(A, b, q, radius):
    """Outer intervals for {0<t<=radius: |J(t)|<=q*lambda}.

    Fixtures avoid exact endpoint/tangency equalities. Such equality cases
    belong to the written theorem, not this strict-sign diagnostic routine.
    Root brackets have width at most radius/2^90 unless an Arb sign stalls.
    """
    A, radius = Q(A), Q(radius)
    lam = 14+30*q*q*radius
    low, high = ball(-q*lam), ball(q*lam)
    left = radius/2
    if A >= 0:
        while not jfun(left, A, b, q) > high:
            left /= 2
        increasing = False
    else:
        turn = -q*A
        while not (left < turn and jfun(left, A, b, q) < low):
            left /= 2
        increasing = True
    cuts = [left]
    if A < 0 and left < -q*A < radius:
        cuts.append(-q*A)
    cuts.append(radius)
    output = []
    for n, (lo, hi) in enumerate(zip(cuts, cuts[1:])):
        up = increasing and n == 0
        jl, jh = jfun(lo, A, b, q), jfun(hi, A, b, q)
        if up:
            if jh < low or jl > high:
                continue
            lout = lo if jl > low else crossing(lo, hi, A, b, q, low, True)[0]
            uout = hi if jh < high else crossing(lo, hi, A, b, q, high, True)[1]
        else:
            if jl < low or jh > high:
                continue
            lout = lo if jl < high else crossing(lo, hi, A, b, q, high, False)[0]
            uout = hi if jh > low else crossing(lo, hi, A, b, q, low, False)[1]
        if output and lout <= output[-1][1]:
            output[-1] = (output[-1][0], max(output[-1][1], uout))
        else:
            output.append((lout, uout))
    ck(len(output) <= 2, 'at_most_two_side_components')
    return output, lam


def gap_witness(J1, J2, delta, d, D):
    l1, u1 = J1
    l2, u2 = J2
    lo, hi = delta+l2-u1, delta+u2-l1
    feasible = lo <= D and d <= hi
    if not feasible:
        return None
    gap = max(d, lo)
    h1 = max(l1, l2+delta-gap)
    h2 = h1+gap-delta
    assert l1 <= h1 <= u1 and l2 <= h2 <= u2 and d <= gap <= D
    return h1, h2


def main():
    # Resolve the complete-source implementation by source-relative path.
    spec = spec_from_file_location('r555_source', HERE.parent/'r555'/'two_denominator_transport.py')
    src = module_from_spec(spec)
    spec.loader.exec_module(src)
    ctx.prec = 256
    complete_controls = []
    for p, q in ((0, 1), (1, 2), (1, 3), (2, 5), (3, 7)):
        center = 1+Q(p, q)
        T = arb(0) if q == 1 else src.cot_drift(p, q)
        beta = src.beta(q)
        radius = Q(1, 4*q*q)
        lam = 14+30*q*q*radius
        Y = arb(40)
        smooth = lambda x: Y*ball(x)+7*ball(x).sin()
        full = lambda x: smooth(x)-src.phi(x)
        A = full(center)
        for sigma in (-1, 1):
            b = sigma*(Y-T)-beta
            for k in (1, 2, 4):
                t = radius/k
                R = model(t, A, b, q)
                actual = full(center+sigma*t)
                precise = 14*ball(t)+30*q*q*ball(t*t)
                ck(abs(actual-R) < precise, 'complete_source_pointwise_envelope')
                ck(14*t+30*q*q*t*t <= lam*t, 'quadratic_to_linear_tube')
                J = q*A/ball(t)+q*b-ball(t).log()
                ck((q*R/ball(t)).overlaps(J), 'complete_source_J_normalization')
                if abs(J) > q*ball(lam):
                    ck(abs(actual) > 0, 'scalar_exclusion_controls')
        complete_controls.append({'p': p, 'q': q, 'scope': 'untuned_synthetic_S_not_original_height'})

    component_samples = []
    for q in (1, 2, 3, 5):
        radius = Q(1, 4*q*q)
        for A in (-2*radius/q, -radius/(2*q), -Q(1, 2**80*q), Q(0), radius/(10*q)):
            total = 0
            for slope in (-40, 1, 40):
                side_counts = []
                for sigma in (-1, 1):
                    b = sigma*slope-src.beta(q)
                    intervals, lam = candidates(A, b, q, radius)
                    side_counts.append(len(intervals))
                    # Compare the outward component cover with a separate
                    # logarithmic grid and a separate arithmetic grid.
                    points = {radius/Q(2**k) for k in range(1, 110)}
                    points |= {radius*Q(k, 97) for k in range(1, 98)}
                    for t in points:
                        J = jfun(t, A, b, q)
                        if abs(J) < q*ball(lam):
                            ck(any(l <= t <= u for l, u in intervals),
                               'all_sampled_band_points_covered')
                        elif abs(J) > q*ball(lam):
                            # Away from tiny outward crossing brackets, a
                            # retained point must satisfy the band.
                            if all(abs(t-e) > radius/Q(2**88)
                                   for iv in intervals for e in iv):
                                ck(not any(l <= t <= u for l, u in intervals),
                                   'no_spurious_sampled_component_interiors')
                        # Derivative of J has an exact rational sign supplier.
                        derivative_numerator = -(q*A+t)
                        if A >= 0:
                            ck(derivative_numerator < 0, 'nonnegative_A_strict_decrease')
                        else:
                            ck((derivative_numerator > 0) == (t < -q*A),
                               'negative_A_single_turn_sign')
                total = sum(side_counts)+(1 if A == 0 else 0)
                ck(total <= 4, 'four_components_including_center')
                if A == -Q(1, 2**80*q) and slope == 1:
                    component_samples.append({'q': q, 'side_counts': side_counts,
                                              'total': total})

    # Strict side concavity determines each exact scalar box range.
    for q in (1, 2, 5):
        for b in (-40, -1, 0, 1, 40):
            for l, u in ((Q(0), Q(1, 2*q*q)),
                         (Q(1, 100*q*q), Q(1, 2*q*q))):
                A = Q(-1, 7)
                end = [model(l, A, b, q), model(u, A, b, q)]
                peak = (q*ball(b)-1).exp()
                vals = list(end)
                if ball(l) < peak < ball(u):
                    vals.append(ball(A)+peak/q)
                lower = min(end, key=lambda z: float(z.mid()))
                upper = max(vals, key=lambda z: float(z.mid()))
                for k in range(65):
                    t = l+(u-l)*Q(k, 64)
                    R = model(t, A, b, q)
                    ck(R > lower or R.overlaps(lower), 'side_range_lower_endpoint')
                    ck(R < upper or R.overlaps(upper), 'side_range_upper_with_stationary_point')
                ck(model(peak, A, b, q).overlaps(ball(A)+peak/q),
                   'stationary_value_formula')

    # Cross-cusp concavity fails: 0 is a strict local minimum for A=b=0.
    r = Q(1, 1024)
    ck(model(r, 0, 0, 1) > model(0, 0, 0, 1), 'cross_cusp_concavity_countercontrol')

    # Exact gap-shell feasibility, including point intervals and touching.
    intervals = [(Q(a, 8), Q(b, 8)) for a in range(-4, 5) for b in range(a, 5)]
    for J1 in intervals:
        for J2 in intervals:
            for d, D in ((Q(1, 4), Q(1, 2)), (Q(1), Q(1)), (Q(3, 2), Q(2))):
                delta = Q(1)
                witness = gap_witness(J1, J2, delta, d, D)
                lo = delta+J2[0]-J1[1]
                hi = delta+J2[1]-J1[0]
                ck((witness is not None) == (max(lo, d) <= min(hi, D)),
                   'exact_gap_shell_feasibility')
                if witness is not None:
                    h1, h2 = witness
                    ck(J1[0] <= h1 <= J1[1] and J2[0] <= h2 <= J2[1]
                       and d <= delta+h2-h1 <= D, 'constructed_exact_gap_witness')

    # The same scalar tubes force the corrected determinant to stay small.
    # Rational residuals are algebra controls; no physical centers are fitted.
    for q, Qden in ((1, 2), (2, 3), (5, 4)):
        eps = Q(1, 4096)
        lam1, lam2 = 14+30*q*q*eps, 14+30*Qden*Qden*eps
        delta, d, D = Q(1), Q(1, 2), Q(3, 2)
        for W in (Q(1), Q(3, 2), Q(2)):
            for h1 in (-eps, eps/2, eps):
                for h2 in (-eps, eps/3, eps):
                    ck(d <= delta+h2-h1 <= D and eps <= d/1024,
                       'original_gap_shell_geometry_control')
                    for s1 in (-1, 0, 1):
                        for s2 in (-1, 0, 1):
                            R1, R2 = s1*lam1*abs(h1), s2*lam2*abs(h2)
                            M = (W*R1-R2)/delta
                            bound = (W*lam1*abs(h1)+lam2*abs(h2))/delta
                            ck(abs(M) <= bound <= 87*eps/delta <= Q(87, 1022) < Q(1, 8),
                               'conditioned_determinant_no_separation')
    # Attainability of the broad constant in its SCALAR algebraic class.
    eps = Q(1, 2*73**2)
    delta, d = 1022*eps, 1024*eps
    h1, h2, W, lam = -eps, eps, Q(2), Q(29)
    ck(delta+h2-h1 == d, 'saturation_keeps_actual_gap')
    ck((W*lam*abs(h1)+lam*abs(h2))/delta == Q(87, 1022),
       'scalar_bound_saturation_not_physical_weight_claim')
    # Acquired center radii do not disappear upon root conditioning.
    for q in (1, 2, 5):
        for t in (Q(1, 16), Q(1, 1024), Q(1, 2**40)):
            for alpha in (Q(0), Q(1, 100), Q(1, 2**80)):
                for beta_radius in (Q(0), Q(1, 10)):
                    for sign in (-1, 1):
                        delta_A, delta_b = sign*alpha, sign*beta_radius
                        difference_J = q*delta_A/t+q*delta_b
                        ck(abs(difference_J) <= q*alpha/t+q*beta_radius,
                           'center_acquisition_radius_over_offset')
    output = {'assertions': sum(COUNTS.values()), 'counts': dict(COUNTS),
              'precision_bits': ctx.prec, 'component_samples': component_samples,
              'complete_source_controls': complete_controls,
              'max_components_per_center_including_zero': 4,
              'max_pairs_per_fixed_center_pair': 16,
              'normalised_automatic_bound': '87/1022 < 1/8',
              'acquired_J_radius': 'q*alpha/t+q*beta_radius',
              'original_physical_roots_acquired': False,
              'signed_physical_determinant_separated': False,
              'lean_compiled': False}
    (HERE/'cusp_candidate_tubes.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps(output))


if __name__ == '__main__':
    main()
