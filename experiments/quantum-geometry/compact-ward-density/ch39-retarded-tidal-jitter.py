"""Bound time jitter in a signed sum of finite-radius tidal samples."""

from fractions import Fraction as Q
from itertools import product
from math import fsum, isclose, prod
from pathlib import Path
from runpy import run_path


def stress_envelope(order, argument_bound, terms):
    """Bound a source time derivative of S23 on the given phase range."""
    space = [sum(abs(coefficient) for coefficient, _, _ in terms(order))
             for order in range(4)]
    time = [sum(abs(coefficient)*argument_bound**linear
                for coefficient, linear, _ in terms(derivative))
            for derivative in range(order, order+4)]
    longitudinal = (time[0]*space[3] + 3*time[1]*space[2]
                    + 3*time[2]*space[1] + time[3]*space[0])
    mixed = space[2]*(time[0]*space[1] + time[1]*space[0])
    return longitudinal + mixed


def main():
    folder = Path(__file__).resolve().parent
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    crossing = run_path(str(folder / "ch39-forced-command-crossing.py"))
    pulse = retarded["scaled_retarded_cross"]
    radius = 40
    phases = (Q(3, 32), Q(1, 8), Q(5, 32))
    weights = (Q(1, 2), Q(-1), Q(1, 3))
    jitter = Q(1, 10**6)
    max_delay = Q(1, radius-1)
    assert 0 < min(phases)-jitter-max_delay
    assert max(phases)+jitter < Q(1, 6)
    terms = retarded["bump_derivative_terms"]
    bound = Q(1, 6)
    stress_rate = stress_envelope(3, bound, terms)
    # The cube has volume 8, the tide carries 1/2, and distance >= radius-1.
    slope = Q(4*radius, radius-1) * stress_rate
    allowance = slope * jitter * sum(map(abs, weights))
    assert slope == Q(31767142400, 3159)
    assert allowance == Q(109199552, 5923125)

    # Certify nonzero continuum score at an explicit finite radius without quadrature.
    mass = 2*prod(Q(2*k, 2*k+1) for k in range(1, 9))
    far_score = mass**3/2 * sum(
        weight*sum(coefficient*phase**linear*(1-phase*phase)**remaining
                   for coefficient, linear, remaining in terms(5))
        for phase, weight in zip(phases, weights)
    )
    finite_radius = 10**6
    distance_error = Q(4, finite_radius-1) * sum(map(abs, weights)) * (
        2*stress_envelope(2, bound, terms) + stress_rate
    )
    assert far_score > 98 and distance_error < 23

    def tide(phase, count, time_order=2, source_delay=None):
        return -0.5*pulse(radius, float(phase), count, time_order=time_order,
                          source_delay=source_delay)

    def score(phases, count, source_delay=None):
        return fsum(float(weight)*tide(phase, count, source_delay=source_delay)
                    for phase, weight in zip(phases, weights))

    def constant_delay(*_coordinates):
        return float(jitter)

    def split_delay(y1, _y2, _y3):
        return float(jitter if y1 >= 0 else -jitter)

    # Check the full jitter neighborhoods analytically, then sample both endpoints.
    early, late = Q(-9, 8), Q(11, 8)
    assert early+jitter < -1
    assert late-jitter-max_delay > 1
    for phase, sign, order in product((early, late), (-1, 1), (2, 3)):
        assert tide(phase+sign*jitter, 8, order) == 0
    for phase, order in product((early, late), (2, 3)):
        assert tide(phase, 8, order, source_delay=split_delay) == 0

    count = 20
    reference = score(phases, count)
    fine = score(phases, 28)
    assert abs(reference) > 1
    assert abs(fine-reference) < 1e-3
    # Compare analytic time differentiation with the existing integral and central differences.
    mid = phases[1]
    step = Q(1, 4000)
    old_tide = run_path(str(folder / "ch39-signed-rotation-contrast.py"))["scaled_tide"]
    assert isclose(tide(mid, count), old_tide(pulse, radius, float(mid), count, 1, float(step)),
                   rel_tol=2e-6)
    derivative = (tide(mid+step, count)-tide(mid-step, count))/(2*float(step))
    assert isclose(tide(mid, count, 3), derivative, rel_tol=2e-5)
    assert abs(tide(0, count)) > 1

    common = score(phases, count, source_delay=constant_delay)
    translated = score(tuple(phase-jitter for phase in phases), count)
    assert isclose(common, translated, rel_tol=0, abs_tol=2e-10)
    split = score(phases, count, source_delay=split_delay)
    assert 0 < abs(split-reference) < float(allowance)

    perturbed = [
        score(tuple(phase+sign*jitter for phase, sign in zip(phases, signs)), count)
        for signs in product((-1, 1), repeat=len(phases))
    ]
    max_change = max(abs(value-reference) for value in perturbed)
    assert 0 < max_change < float(allowance)
    higher = max(perturbed)
    assert higher > reference
    threshold = (Q(reference) + Q(higher))/2
    assert crossing["upward_crossing"](Q(reference), Q(higher), threshold)
    assert crossing["bad_pair"](Q(reference), Q(higher), threshold, allowance)

    # Probe both sides of the open end of the exact strict-threshold strip.
    baseline = Q(reference)
    offset = Q(1, 1000)
    assert crossing["bad_pair"](baseline, Q(higher), baseline+allowance-offset, allowance)
    assert not crossing["bad_pair"](baseline, Q(higher), baseline+allowance, allowance)
    assert not crossing["bad_pair"](baseline, Q(higher), baseline+allowance+offset, allowance)
    print(f"R={radius} signed score {reference:.8f}, refined {fine:.8f}")
    print(f"shared constant-delay change {common-reference:+.8f}, "
          f"half-space delay change {split-reference:+.8f}")
    print(f"largest change at eight jitter corners {max_change:.8f}")
    print(f"continuum signed score exceeds 75 at finite radius {finite_radius}")
    print(f"certified normalized score allowance {allowance}, exact support zeros and strip controls")


if __name__ == "__main__":
    main()
