"""Check finite reflection, density integrals, and a certified height example."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, ctx


WITNESS_SHA256 = "18fe1a8b328ef0481ea4af4036ab25c06c501a1292fce9936bb1f6325b270685"
QUARTER_TURNS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def ball(value):
    q = Fraction(value)
    return arb(q.numerator) / q.denominator


def reflection_replay():
    # x = 2**8. Heights are quarter-turns at frequency log(x).
    # Two distinct off-axis pairs must survive at the cutoff ordinate.
    orbits = [(1, 1, 3), (2, 2, 2), (3, 2, 1), (2, 3, 7)]
    zeros = Counter()
    for offset, height, order in orbits:
        for signed_offset in (-offset, offset):
            for signed_height in (-height, height):
                zeros[signed_offset, signed_height] += order
    for height, order in [(1, 1), (4, 5)]:
        zeros[0, height] = zeros[0, -height] = order

    positive = [(d, h, m) for (d, h), m in zeros.items() if 0 < h <= 2]
    negative = [(d, h, m) for (d, h), m in zeros.items() if -2 <= h < 0]
    assert sum(m for _, h, m in positive if h == 2) == 6
    assert sum(m for d, _, m in positive if d == 0) == 1

    def correction(samples):
        real = imag = Fraction(0)
        for d, h, m in samples:
            phase_real, phase_imag = QUARTER_TURNS[h % 4]
            weight = m * (Fraction(2) ** d - 1)
            real += phase_real * weight
            imag += phase_imag * weight
        return real, imag

    delta_real, delta_imag = correction(positive)
    assert (delta_real, delta_imag) == (Fraction(-85, 8), Fraction(3, 2))
    assert correction(negative) == (delta_real, -delta_imag)
    paired_cost = sum(
        m * (Fraction(2) ** d + Fraction(2) ** (-d) - 2)
        for d, _, m in positive if d > 0
    )
    assert paired_cost == Fraction(97, 8)
    assert delta_real**2 + delta_imag**2 < paired_cost**2

    right = Counter()
    for d, _, m in positive:
        if d > 0:
            right[Fraction(d, 8)] += m
    # Check the supremum of D(u)*exp(r*u) on each step, r = 16 log(2).
    remaining = sum(right.values())
    previous = moment = Fraction(0)
    required_cap = Fraction(0)
    for edge, order in sorted(right.items()):
        power = 16 * edge
        assert power.denominator == 1
        required_cap = max(required_cap, remaining * 2**power.numerator)
        moment += 2 * remaining * (edge**2 - previous**2)
        previous = edge
        remaining -= order
    assert required_cap == 64
    assert moment == sum(m * Fraction(d, 8)**2 for d, _, m in positive)
    assert moment == Fraction(5, 8)
    rate = 16 * arb(2).log()
    freq = rate / 2
    assert ball(moment) < 4 * ball(required_cap) / rate**2
    assert ball(paired_cost) < 2 * ball(required_cap) * freq**2 / (rate**2 - freq**2)
    return {
        "cutoff_quarter_turns": 2,
        "positive_multiplicity": sum(m for _, _, m in positive),
        "weighted_minus_ordinate": [str(delta_real), str(delta_imag)],
        "sum_of_pair_costs": str(paired_cost),
        "squared_offset_sum": str(moment),
        "right_tail_cap": str(required_cap),
    }


def height_replay(path):
    data = path.read_bytes()
    if sha256(data).hexdigest() != WITNESS_SHA256:
        raise ValueError("Unexpected SHA-256 for the index-36 height certificate")
    rows = [json.loads(line) for line in data.splitlines()]
    prime = next(row for row in rows if row["kind"] == "prime_height" and row["index"] == 36)
    smooth = next(row for row in rows if row["kind"] == "smooth_height" and row["index"] == 36)
    assert prime["endpoint_counts"] == [35, 36]
    assert prime["endpoint_signs"] == [1, -1]

    def height_interval(row):
        left, right = row["height_e27"]
        return arb(ball(Fraction(left + right, 2 * 10**27)),
                   ball(Fraction(right - left, 2 * 10**27)))

    gamma, midpoint = height_interval(prime), height_interval(smooth)
    offset = gamma - midpoint
    lower, upper = next(row["gamma36_minus_g36_e18"] for row in rows
                        if row["kind"] == "height_difference")
    assert ball(Fraction(lower, 10**18)) < offset < ball(Fraction(upper, 10**18))

    theta = {d: (1 - ball(Fraction(d, 1734))).acos() for d in (244, 724, 804)}
    first = acb(0, theta[724] - theta[244])
    second = acb(0, theta[804] - theta[244])
    phases = {
        "first": first,
        "second": second,
        "first_squared_second_inverse": 2 * first - second,
    }
    results = {}
    for label, phase in phases.items():
        linear = phase * offset * (phase * midpoint).exp()
        error = (phase * gamma).exp() - (phase * midpoint).exp() - linear
        budget = abs(phase * offset)**2 / 2
        assert abs(error) < budget
        results[label] = {"remainder_abs": str(abs(error)), "budget": str(budget)}
    return {"certificate_sha256": WITNESS_SHA256, "height_difference_e18": [lower, upper],
            "taylor": results}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--witness", type=Path, help="existing index-36 certificate output")
    args = parser.parse_args()
    ctx.prec = 160
    print(json.dumps({"finite_reflection": reflection_replay()}, sort_keys=True))
    if args.witness is not None:
        print(json.dumps({"certified_height": height_replay(args.witness)}, sort_keys=True))


if __name__ == "__main__":
    main()
