"""Rational Bernstein Gram certificate for the four-standing physical drift."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path
from runpy import run_path

PINS = {
    'two': ('radiation-two-standing-drift', '1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f'),
    'three': ('radiation-three-standing-positive-drift', '53e4b926b4628a737cb216efa1baf718259c88f3040ae6b990d901fa27d4d000'),
    'four': ('radiation-four-standing-threshold', '4304504eaa910c854f00a43270a05dcdf1affd38f259d38a707739eddb479925'),
    'critical': ('radiation-three-standing-critical-geometry', 'b8fa32882b910738b162d6117015fb958e1ce12abdfbe4317d33d554ef00e2a0'),
}
ROOT_SEED_SHA256 = '0939f08b81c173e1b941a05aefcac226ae9e781f43a30937889d4ea3de96645a'


def drift(quartic, discount):
    """Apply the fixed-quadrature derivative before any chart rescaling."""
    result = defaultdict(Q)
    for exponents, coefficients in quartic.items():
        for power, coefficient in enumerate(coefficients):
            term = exponents + (power,)
            result[term] += (2*power-discount)*coefficient
            for a in range(0, len(exponents), 2):
                w = a+1
                result[term] += (-2*exponents[a]+exponents[w])*coefficient
                if exponents[a]:
                    target = list(exponents)
                    target[a] -= 1
                    target[w] += 1
                    result[tuple(target)+(power,)] -= Q(2, 3)*exponents[a]*coefficient
                if exponents[w]:
                    target = list(exponents)
                    target[w] -= 1
                    target[a] += 1
                    result[tuple(target)+(power,)] += 3*exponents[w]*coefficient
    return result


def bernstein_controls(table, low, high, scale):
    controls = [defaultdict(Q) for _ in range(4)]
    for term, coefficient in table.items():
        exponents, power = term[:-1], term[-1]
        scaled = coefficient/scale**sum(exponents[::2])
        for j in range(power+1):
            weight = scaled*comb(power, j)*low**(power-j)*(high-low)**j
            for k in range(j, 4):
                controls[k][exponents] += weight*Q(comb(k, j), comb(3, j))
    return controls


def main():
    parser = ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    for key, (name, _) in PINS.items():
        parser.add_argument("--"+key, type=Path, default=sibling/name/f"ch39-{name}.py")
    parser.add_argument("--root-seed", type=Path,
                        default=sibling/PINS["four"][0]/"root-seed.json")
    parser.add_argument("--drift-seeds", type=Path,
                        default=Path(__file__).with_name("drift-seeds.json"))
    args = parser.parse_args()
    evidence = {}
    for key, (_, digest) in PINS.items():
        script = getattr(args, key)
        assert sha256(script.read_bytes()).hexdigest() == digest
        evidence[key] = run_path(str(script))
    two, three, four, critical = (evidence[key] for key in ("two", "three", "four", "critical"))
    interval = critical["Interval"]
    _, quartic = four["tables"](two["FourierPolynomial"], two["interpolate"])

    seeds = json.loads(args.drift_seeds.read_text())
    discount, low, high, scale = (Q(seeds[key]) for key in
                                  ("discount", "low", "high", "configuration_scale"))
    assert (discount, low, high, scale) == (
        1_000_000, Q("0.00270242788498912196"), Q("0.00270242788498912200"),
        Q("0.2280019326928541"),
    )
    root_bytes = args.root_seed.read_bytes()
    assert sha256(root_bytes).hexdigest() == ROOT_SEED_SHA256
    root_seed = json.loads(root_bytes)
    s, *_ = four["root_enclosure"](four["scaled_polynomial"](quartic), root_seed, critical)
    assert low < s.low**4 <= s.high**4 < high

    table = drift(quartic, discount)
    restriction = {m[:6]: row for m, row in quartic.items() if m[6:8] == (0, 0)}
    expected = {m: c for m, c in three["drift"](restriction, discount).items() if c}
    actual = {m[:6]+m[8:]: c for m, c in table.items() if m[6:8] == (0, 0) and c}
    assert actual == expected
    raw_ray = list(map(Q, seeds["ray"]))
    assert raw_ray == [Q(1), *map(Q, root_seed["center"][1:])]
    ray = list(map(interval, raw_ray))
    monomials, pairs = four["quadratic_products"](False)
    assert len(monomials) == 36 and len(pairs) == comb(11, 4)
    assert len(seeds["seeds"]) == 4 and seeds["denominator"] == 10**12
    for k, (control, seed) in enumerate(zip(bernstein_controls(table, low, high, scale),
                                              seeds["seeds"], strict=True)):
        assert all(type(entry) is int for entry in seed)
        transformed = four["change_coordinates"](
            {m: interval(c) for m, c in control.items()}, ray, Q(2, 5), interval,
        )
        assert transformed.keys() <= pairs.keys()
        gram = four["gram"](transformed, monomials, pairs, seed, seeds["denominator"], interval)
        pivot = critical["interval_ldl"](gram)
        assert pivot > Q(1, 10**5)
        print("control", k, "minimum lower LDL pivot", float(pivot))
    print("positive four-standing drift on", low, high, "with discount", discount)


if __name__ == "__main__":
    main()
