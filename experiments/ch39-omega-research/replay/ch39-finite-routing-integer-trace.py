"""Exact finite routing trace, rational evaluation and small-state replay."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb


LOW = 7
HIGH = 12
P = Fraction(LOW, LOW + HIGH)
WINDOW = (Fraction("1.377061"), Fraction("1.383547"))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def trace_and_euler(receivers, sources, replicas, u):
    """Return Q(u) and u Q'(u) by convolution in the mark count."""
    if min(receivers, sources, replicas) < 1 or u <= 0:
        raise ValueError("positive counts and positive rational u required")
    numerator, denominator = u.as_integer_ratio()
    marks = sources * replicas
    factors = []
    for count in range(marks + 1):
        low = LOW * numerator**count
        base = HIGH * denominator**count + low
        factors.append((base**replicas, replicas * count * low * base**(replicas - 1)))

    values = factors
    for _ in range(1, receivers):
        next_values = []
        for total in range(marks + 1):
            trace = euler = 0
            for count in range(total + 1):
                factor, derivative = factors[count]
                previous, previous_euler = values[total - count]
                multiplicity = comb(total, count)
                trace += multiplicity * previous * factor
                euler += multiplicity * (previous_euler * factor + previous * derivative)
            next_values.append((trace, euler))
        values = next_values

    scale = denominator**(marks * replicas)
    trace, euler = values[marks]
    return Fraction(trace, scale), Fraction(euler, scale)


def force_from_euler(marks, replicas, trace, euler):
    return (3 * euler / (marks * replicas * trace) - 1) / 2


def response_at_zero(receivers, sources, replicas):
    """Return R(0), R'(0), R''(0), and the matched single-temperature gap."""
    marks = sources * replicas
    beta = Fraction(marks + receivers - 1, receivers * replicas)
    variance = Fraction((marks - 1) * (receivers - 1), (receivers * replicas)**2)
    first_coefficient = Fraction(9, 4) * P * (1 - P)
    second_coefficient = Fraction(27, 8) * P * (1 - P) * (1 - 2 * P)
    return (
        (3 * P - 1) / 2,
        first_coefficient * beta,
        second_coefficient * (beta**2 + variance),
        second_coefficient * variance,
    )


def microstate_counts(receivers, sources, replicas):
    """Enumerate labelled routes and each shell's low or high spectral class."""
    marks = sources * replicas
    shells = receivers * replicas
    counts = Counter()
    for states in product((0, 1), repeat=shells):
        low_count = sum(states)
        multiplicity = LOW**low_count * HIGH**(shells - low_count)
        low_at = [sum(states[start:start + replicas]) for start in range(0, shells, replicas)]
        for route in product(range(receivers), repeat=marks):
            exponent = sum(low_at[sink] for sink in route)
            counts[exponent] += multiplicity
    return counts


def replay_small(receivers, sources, replicas):
    marks = sources * replicas
    counts = microstate_counts(receivers, sources, replicas)
    total = sum(counts.values())
    require(total == receivers**marks * (LOW + HIGH)**(receivers * replicas),
            "normalization from enumerated microstates")
    require(min(counts) == 0 and max(counts) == marks * replicas, "degree and support endpoints")
    if (receivers, sources, replicas) == (2, 1, 1):
        require(counts == {0: 456, 1: 266}, "one-mark hand calculation")

    forces = []
    for u in (Fraction(7, 8), Fraction(1), Fraction(9, 8), Fraction(7, 6)):
        trace, euler = trace_and_euler(receivers, sources, replicas, u)
        require(trace == sum(count * u**j for j, count in counts.items()),
                "integer polynomial from enumerated microstates")
        require(euler == sum(j * count * u**j for j, count in counts.items()),
                "Euler derivative from enumerated microstates")
        forces.append(force_from_euler(marks, replicas, trace, euler))
    require(all(left < right for left, right in zip(forces, forces[1:])),
            "strict force enclosure by positive rational endpoints")

    # The random quantity coupled to x is Y = 3J/(2M) - N/2.
    moments = []
    for order in (1, 2, 3):
        weighted = sum(count * (3*j - marks*replicas)**order for j, count in counts.items())
        moments.append(Fraction(weighted, total * (2*replicas)**order))
    first, second, third = moments
    cumulants = first, second - first**2, third - 3*first*second + 2*first**3
    force, slope, curvature, gap = response_at_zero(receivers, sources, replicas)
    require(tuple(value / marks for value in cumulants) == (force, slope, curvature),
            "first three cumulants from enumerated microstates")
    require((gap > 0) == (receivers > 1 and marks > 1), "strict gap and degenerate controls")
    print(f"r={receivers} s={sources} M={replicas}: degree={max(counts)}, "
          f"Q(1)={total}, matched curvature gap={gap}")


def linear_temperature(replicas):
    return Fraction(29 * replicas, 21 * replicas + 28)


def main():
    for case in ((2, 1, 1), (1, 2, 2), (2, 1, 2), (2, 2, 2), (3, 2, 1), (3, 2, 2)):
        replay_small(*case)
    replicas = 609
    degree = 21 * replicas**2
    temperature = linear_temperature(replicas)
    _, _, _, gap = response_at_zero(29, 21, replicas)
    require(degree == 7_788_501, "degree at M=609")
    require(temperature == Fraction(2523, 1831), "linear temperature at M=609")
    require(gap == Fraction(1150920, 4851240379), "strict curvature gap at M=609")
    require(all(linear_temperature(m) < linear_temperature(m + 1) for m in range(1, 472)),
            "temperature monotonicity through first entry")
    require(linear_temperature(471) < WINDOW[0] <= linear_temperature(472) <= WINDOW[1],
            "first entry into the original closed temperature window")
    require(linear_temperature(609) < Fraction(29, 21) < WINDOW[1], "limiting upper endpoint")
    print(f"M={replicas}: degree={degree}, T_lin={temperature}, matched curvature gap={gap}")
    print(f"First linear-window entry M=472, T_lin={linear_temperature(472)}")


if __name__ == "__main__":
    main()
