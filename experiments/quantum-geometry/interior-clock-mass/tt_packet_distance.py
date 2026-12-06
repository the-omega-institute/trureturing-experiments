"""Trace distance and number-readout sample bounds for matched TT packets."""

from math import ceil, cos, exp, expm1, factorial, fsum, log, log1p, sin, sqrt

from tt_calibrated_harmonics import half_fringe_strength


def positive_eigenvalue(s, phase_bias, parity, cutoff):
    # Four-phase averaging splits the number basis into two parity blocks.
    # Each block of the comparison state has support on two modulo-four
    # vectors. Subtracting it from q |parity><parity| gives one positive root.
    probs = [exp(-s) * s**n / factorial(n) for n in range(cutoff)]
    first = fsum(probs[parity::4])
    second = fsum(probs[parity + 2::4])
    outside = fsum(probs[parity + 4::4]) / first
    inside = probs[parity] / first
    weight = (1 - s, s)[parity]
    lower, upper = 0.0, weight
    for _ in range(90):
        root = (lower + upper) / 2
        determinant = (root + first) * (root + second) - phase_bias**2 * first * second
        resolvent = outside / root + inside * (root + second) / determinant
        if weight * resolvent > 1:
            lower = root
        else:
            upper = root
    return (lower + upper) / 2


def replay(s):
    r = half_fringe_strength(s)
    t = s * r**2
    imaginary_pair = t / (2 * sin(sqrt(t))**2)
    phase_bias = 1 - 2 * imaginary_pair
    assert 0 <= imaginary_pair <= 1 and abs(phase_bias) <= 0.4 * t
    matched = (1 - imaginary_pair) + imaginary_pair * cos(2 * sqrt(t))
    assert abs(exp(-r**2 / 2) * matched - 0.5) < 1e-15
    diagonal_distance = -s * expm1(-s)
    distance_cap = diagonal_distance + abs(phase_bias) * s / sqrt(2)
    distance_cap += s**2 / (sqrt(24) * (1 - s / sqrt(30)))
    assert distance_cap < 1.62 * s**2

    estimates = [sum(positive_eigenvalue(s, phase_bias, parity, cutoff)
                     for parity in (0, 1)) for cutoff in (20, 32)]
    distance = estimates[-1]
    assert abs(estimates[0] - distance) < 2e-15
    assert diagonal_distance <= distance <= distance_cap
    # P_error <= .05 for each input via a >=2 count. The single-quantum
    # input never fires. The comparison passes as single with (P0+P1)^N.
    counts_suffice = ceil(log(20) / (s - log1p(s)))
    uniform_suffices = ceil(8 * log(20) / s**2)
    necessary = ceil(0.9 / distance_cap)
    print(f"s={s:g}  trace distance={distance:.10g}  D/s²={distance/s**2:.7f}  "
          f"necessary={necessary:,}  fixed-pair sufficient={counts_suffice:,}  "
          f"all positive mixtures sufficient={uniform_suffices:,}")


if __name__ == "__main__":
    for overlap in (0.5, 0.1, 0.01, 0.000167):
        replay(overlap)
