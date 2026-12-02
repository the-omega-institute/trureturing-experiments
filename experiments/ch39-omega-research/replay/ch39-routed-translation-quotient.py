"""Check the joint C3 charge and residual multiplier multiplicities."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from math import comb, gcd
from pathlib import Path

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def moebius(n):
    if n == 1:
        return 1
    return -sum(moebius(d) for d in divisors(n)[:-1])


def ramanujan(order, j):
    return sum(d * moebius(order // d) for d in divisors(gcd(order, j)))


def character_multiplicities(traces):
    """The keyed traces are indexed by the element order."""
    n = max(traces)
    result = []
    for j in range(n):
        quotient, remainder = divmod(
            sum(ramanujan(d, j) * value for d, value in traces.items()), n
        )
        require(remainder == 0 and quotient >= 0, "invalid character multiplicity")
        result.append(quotient)
    require(sum(result) == traces[1], "multiplicities miss the identity trace")
    return result


def cycle_counts(traces):
    """Recover orbit counts by subtraction on the divisor lattice."""
    n = max(traces)
    counts = {}
    for length in divisors(n):
        proper = sum(d * count for d, count in counts.items() if length % d == 0)
        quotient, remainder = divmod(traces[n // length] - proper, length)
        require(remainder == 0 and quotient >= 0, "invalid cycle count")
        counts[length] = quotient
    return counts


def cycle_multiplicities(n, counts):
    return [
        sum(count for length, count in counts.items() if (j * length) % n == 0)
        for j in range(n)
    ]


def fixed_traces(p, counts, dimension, active_count):
    return {
        d: dimension if d == 1 else active_count * counts ** ((p - 1) // d)
        for d in divisors(p - 1)
    }


def gauge_fix(route, shell, p):
    origin = route[0]
    return tuple((target - origin) % p for target in route), shell[origin:] + shell[:origin]


def charge(route, shell, tags, sources, copies):
    counts = [0] * (3 * sources)
    for index, target in enumerate(route):
        for color in shell[target]:
            counts[3 * (index // copies) + tags[color]] += 1
    return tuple(counts)


def small_model(p, sources, copies, weights, compare_labeled_trace=False):
    n = p - 1
    generator = next(
        a for a in range(2, p) if len({pow(a, k, p) for k in range(n)}) == n
    )
    inverse = pow(generator, -1, p)
    shell_preimages = tuple(inverse * target % p for target in range(p))
    tags = tuple(j for j, weight in enumerate(weights) for _ in range(weight))
    batches = tuple(product(range(len(tags)), repeat=copies))
    marks = sources * copies
    routes = tuple((0,) + tail for tail in product(range(p), repeat=marks - 1))
    orbit_counts = defaultdict(Counter)
    histogram = Counter()
    for route in routes:
        moved_route = tuple(generator * target % p for target in route)
        for shell in product(batches, repeat=p):
            readout = charge(route, shell, tags, sources, copies)
            histogram[readout] += 1
            state = (route, shell)
            moved = (moved_route, tuple(shell[target] for target in shell_preimages))
            length = 1
            while moved > state:
                moved = (
                    tuple(generator * target % p for target in moved[0]),
                    tuple(moved[1][target] for target in shell_preimages),
                )
                length += 1
                require(length <= n, "multiplier cycle exceeded the group order")
            if moved == state:
                require(n % length == 0, "invalid enumerated orbit length")
                orbit_counts[readout][length] += 1

    if compare_labeled_trace:
        labeled = Counter()
        for route in product(range(p), repeat=marks):
            for shell in product(batches, repeat=p):
                readout = charge(route, shell, tags, sources, copies)
                fixed_route, fixed_shell = gauge_fix(route, shell, p)
                require(
                    charge(fixed_route, fixed_shell, tags, sources, copies) == readout,
                    "translation changed a joint charge",
                )
                labeled[readout] += 1
        require(labeled == Counter({key: p * count for key, count in histogram.items()}),
                "labeled and quotient charge distributions differ")

    active_counts = Counter(
        charge((0,) * marks, (batch,), tags, sources, copies) for batch in batches
    )
    maximum = (copies * copies, 0, 0) * sources
    odd_by_charge = {}
    total_traces = Counter()
    max_fft_error = 0.0
    for readout, counts in orbit_counts.items():
        enumerated = cycle_multiplicities(n, counts)
        trace = [sum(length * count for length, count in counts.items() if k % length == 0)
                 for k in range(n)]
        theoretical = fixed_traces(p, len(batches), histogram[readout], active_counts[readout])
        require(trace == [theoretical[n // gcd(n, k)] for k in range(n)],
                "cycle enumeration disagrees with a joint fixed-point formula")
        require(enumerated == character_multiplicities(theoretical),
                "enumerated spectrum disagrees with exact Fourier coefficients")
        fft = np.fft.fft(trace) / n
        error = float(np.max(np.abs(fft - enumerated)))
        max_fft_error = max(max_fft_error, error)
        require(error < 1e-8, "float FFT disagrees with exact Fourier coefficients")
        odd = [j for j, value in enumerate(enumerated) if value % 2]
        if odd:
            odd_by_charge[readout] = odd
        total_traces.update(theoretical)

    require(set(orbit_counts) == set(histogram), "missing enumerated joint sector")
    require(set(odd_by_charge) == {maximum}, "unexpected odd joint sector")
    require(total_traces == fixed_traces(p, len(batches), sum(histogram.values()), len(batches)),
            "joint trace census does not recover the total")
    return {
        "p": p,
        "sources": sources,
        "copies": copies,
        "shell_weights": weights,
        "quotient_states_enumerated": sum(histogram.values()),
        "labeled_states_enumerated": sum(histogram.values()) * p if compare_labeled_trace else 0,
        "joint_sectors": len(histogram),
        "odd_roles_at_maximum": odd_by_charge[maximum],
        "largest_fft_error_lt": "1e-8",
        "largest_fft_error_ceil_in_units_1e_12": int(np.ceil(max_fft_error * 1e12)),
    }


def full_model():
    p, sources, copies = 29, 21, 609
    n, marks = p - 1, sources * copies
    b, active_max = 19**copies, 7**copies
    dimension = p ** (marks - 1) * b**p
    maximum_dimension = 0
    for k in range(1, p + 1):
        onto = sum((-1)**(k - i) * comb(k, i) * i**marks for i in range(k + 1))
        maximum_dimension += comb(p, k) * onto * active_max**k * b**(p - k)
    maximum_dimension, remainder = divmod(maximum_dimension, p)
    require(remainder == 0 and maximum_dimension % 2 == 1, "invalid maximum block dimension")

    all_traces = fixed_traces(p, b, dimension, b)
    max_traces = fixed_traces(p, b, maximum_dimension, active_max)
    rest_traces = {d: all_traces[d] - max_traces[d] for d in all_traces}

    def certificate(traces):
        ramanujan_result = character_multiplicities(traces)
        require(ramanujan_result == cycle_multiplicities(n, cycle_counts(traces)),
                "full integer calculations disagree")
        residues = [sum(ramanujan(d, j) * (value % (2 * n))
                        for d, value in traces.items()) % (2 * n) for j in range(n)]
        require(residues == [n * (value % 2) for value in ramanujan_result],
                "modular and exact calculations disagree")
        encoded = b"".join(
            value.to_bytes((dimension.bit_length() + 7) // 8, "big") for value in ramanujan_result
        )
        return {
            "traces_mod_56": {str(d): value % 56 for d, value in traces.items()},
            "fourier_numerators_mod_56": residues,
            "odd_roles": [j for j, residue in enumerate(residues) if residue],
            "multiplicity_vector_sha256": sha256(encoded).hexdigest(),
        }

    rows = {name: certificate(traces) for name, traces in (
        ("all_charges", all_traces), ("maximum_charge", max_traces), ("other_charges", rest_traces)
    )}
    require(rows["all_charges"]["odd_roles"] == rows["maximum_charge"]["odd_roles"] == [14],
            "unexpected full-model odd character")
    require(not rows["other_charges"]["odd_roles"], "unexpected odd role in the complement")
    require(b % 56 == 27 and dimension % 56 == 27, "full model residues differ")
    nonidentity_sum = sum(ramanujan(d, 0) * count
                          for d, count in all_traces.items() if d != 1)
    require(0 < nonidentity_sum <= 27 * b**15, "invalid neutral trace deviation bound")
    return {
        "p": p,
        "sources": sources,
        "copies": copies,
        "marks": marks,
        "shell_weights": [7, 6, 6],
        "sink_dimension_mod_56": b % 56,
        "quotient_dimension_bits": dimension.bit_length(),
        "maximum_charge_per_source": [copies * copies, 0, 0],
        "integer_certificates": rows,
        "neutral_trace_total_variation_upper_bound": "27/(29^12788 * (19^609)^14)",
    }


def figure(full):
    rows = full["integer_certificates"]
    y_positions = {"all_charges": 88, "maximum_charge": 128, "other_charges": 168}
    labels = {"all_charges": "All charges", "maximum_charge": "J* block", "other_charges": "Other blocks"}
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 918 231" role="img" aria-labelledby="title desc">',
        '<title id="title">Residual C28 multiplicity parity in the 609 routing quotient</title>',
        '<desc id="desc">Only character 14 is odd, and its odd contribution is in the J* block.</desc>',
        '<rect width="918" height="231" fill="#fff"/>',
        '<g font-family="system-ui, sans-serif" fill="#182039">',
        '<text x="25" y="32" font-size="20" font-weight="700">Residual character parity after quotienting translations</text>',
        '<text x="25" y="58" font-size="14">29 receivers · 21 sources · 609 copies</text>',
    ]
    for key, y in y_positions.items():
        lines.append(f'<text x="25" y="{y + 5}" font-size="14">{labels[key]}</text>')
        for j, residue in enumerate(rows[key]["fourier_numerators_mod_56"]):
            x = 165 + 26 * j
            fill = "#7539a8" if residue else "#e3e7ed"
            lines.append(f'<rect x="{x - 10}" y="{y - 10}" width="20" height="20" rx="3" fill="{fill}"/>')
            if key == "other_charges":
                lines.append(f'<text x="{x}" y="201" text-anchor="middle" font-size="11">{j}</text>')
    lines += [
        '<text x="25" y="201" font-size="12">Character j</text>',
        '<text x="529" y="220" text-anchor="middle" font-size="12" fill="#653190">j = 14 · quadratic character · odd</text>',
        '</g>',
        '</svg>',
    ]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="write the JSON certificate and SVG")
    args = parser.parse_args()
    small = [
        small_model(3, 2, 1, (7, 6, 6), compare_labeled_trace=True),
        small_model(3, 2, 2, (1, 2, 2)),
        small_model(5, 2, 1, (1, 2, 2)),
        small_model(7, 2, 1, (1, 2, 2)),
    ]
    full = full_model()
    certificate = json.dumps({"full_model": full, "small_models": small}, indent=2) + "\n"
    if args.output_dir:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        name = Path(__file__).stem
        (args.output_dir / (name + ".json")).write_text(certificate, encoding="utf-8")
        (args.output_dir / (name + ".svg")).write_text(figure(full), encoding="utf-8")
    print(certificate, end="")


if __name__ == "__main__":
    main()
