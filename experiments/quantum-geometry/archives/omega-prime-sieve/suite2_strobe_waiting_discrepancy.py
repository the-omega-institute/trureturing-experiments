"""Certify strobe coordinates, discrepancy, first hits, and Weyl sums."""
from itertools import product

from flint import arb

from certification import continued_fraction, start, unique_floor


def fractional_part(x):
    return x - unique_floor(x)


def maximum(values):
    result = values[0]
    for value in values[1:]:
        result = result.max(value)
    return result


def discrepancy(n, alpha):
    # Float midpoints only propose an order. Strict Arb comparisons certify it.
    orbit = [(fractional_part(m * alpha), m) for m in range(1, n + 1)]
    orbit.sort(key=lambda item: float(item[0].mid()))
    assert all(left[0] < right[0] for left, right in zip(orbit, orbit[1:])), n
    candidates = []
    for i, (point, m) in enumerate(orbit, 1):
        candidates.append((arb(i) / n - point, i, m, "i/N-x"))
        candidates.append((point - arb(i - 1) / n, i, m, "x-(i-1)/N"))
    value, i, m, side = max(candidates, key=lambda item: float(item[0].mid()))
    assert all(value > x[0] for x in candidates if x[1:] != (i, m, side)), n
    return value, i, m, side


def distances(records, logs):
    for dimension, radii in (
        (1, ("0.1", "0.01", "0.001")),
        (2, ("0.1", "0.05", "0.02")),
        (3, ("0.1", "0.05", "0.02")),
    ):
        remaining = {radius: arb(radius) for radius in radii}
        closest_miss = {radius: arb(1) for radius in radii}
        for m in range(1, 1_000_001):
            coordinates = [fractional_part(m * logp) for logp in logs[:dimension]]
            distance = maximum([abs(x - arb(1) / 2) for x in coordinates])
            for radius, epsilon in list(remaining.items()):
                key = f"wait/{dimension}/{radius}"
                if distance < epsilon:
                    records.exact(key, m)
                    records.ball(key + "/hit_distance", distance)
                    if m > 1:
                        assert closest_miss[radius] > epsilon
                        records.ball(key + "/closest_earlier_distance", closest_miss[radius])
                    for j, x in enumerate(coordinates):
                        records.ball(f"{key}/coordinate_{j+1}", x)
                    del remaining[radius]
                else:
                    assert distance > epsilon, (dimension, radius, m, distance)
                    closest_miss[radius] = closest_miss[radius].min(distance)
            if not remaining:
                break
        assert not remaining, remaining


def weyl(records, logs):
    # Use one representative of each conjugate pair k and -k.
    frequencies = [k for k in product(range(-2, 3), repeat=3) if next((x for x in k if x), 0) > 0]
    assert len(frequencies) == 62
    for n in (100, 1000, 10000):
        results = {}
        for k in frequencies:
            linear_form = sum(c * logp for c, logp in zip(k, logs))
            phase = arb.pi() * linear_form
            denominator = abs(phase.sin())
            assert denominator > 0, k
            results[k] = abs((n * phase).sin()) / (n * denominator)
        argmax = max(results, key=lambda k: float(results[k].mid()))
        assert all(results[argmax] > v for k, v in results.items() if k != argmax)
        key = f"weyl/{n}"
        records.exact(key + "/argmax_up_to_sign", argmax)
        records.ball(key + "/111", results[(1, 1, 1)])
        records.ball(key + "/maximum", results[argmax])


def main():
    records = start("suite2")
    logs = [arb(p).log() for p in (2, 3, 5)]
    alpha = logs[0]
    chapter_decimals = (6931, 3863, 794, 7726, 4657, 1589, 8520, 5452, 2383, 9315)
    for m, expected in enumerate(chapter_decimals, 1):
        x = fractional_part(m * alpha)
        assert unique_floor(10000 * x + arb(1) / 2) == expected
        records.ball(f"fractional_part/{m:02d}", x)
    convergents = continued_fraction(alpha, 13, records)
    assert [a for a, _, _ in convergents] == [0, 1, 2, 3, 1, 6, 3, 1, 1, 2, 1, 1, 1, 1]

    requested = (10, 13, 50, 88, 100, 277, 1000, 1649, 10000)
    denominators = (10, 13, 88, 277, 1649)
    assert set(denominators) <= {q for _, _, q in convergents}
    neighbors = {n + delta for n in denominators for delta in (-1, 1)}
    values = {}
    for n in sorted(set(requested) | neighbors):
        value, i, m, side = discrepancy(n, alpha)
        values[n] = n * value
        records.exact(f"discrepancy/{n}/maximizer", f"{i},{m},{side}")
        records.ball(f"discrepancy/{n}/D_star", value)
        records.ball(f"discrepancy/{n}/N_D_star", values[n])
    for n in denominators:
        relations = [values[n] < values[n + delta] for delta in (-1, 1)]
        for delta, is_smaller in zip((-1, 1), relations):
            assert is_smaller or values[n] > values[n + delta], (n, delta)
        records.exact(f"discrepancy/{n}/strict_local_minimum", all(relations))

    distances(records, logs)
    weyl(records, logs)
    records.save()


if __name__ == "__main__":
    main()
