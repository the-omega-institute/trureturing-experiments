#!/usr/bin/env python3
"""Replay the marked isometries, fixed fibers and the integer minimization."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
CLASSIFICATION = "ch39-cyclic-serre-punctual-charge-two.py"
SOURCE_HASHES = {
    CLASSIFICATION:
        "509f60602ccc1271372d8ff208bb3ff601ca93de56a660f93419250180a29232",
    "ch39-cyclic-serre-punctual-charge-two.md":
        "69037c6b3c5491e521c963f4bc4f293dabdc9fd5d7268fd60af519104a2a8440",
    "ch39-four-jet-weierstrass-cyclic-charge-two.py":
        "54196599e49a30650aa3a14939ea3b589259ddae99b8141dc2417608be59a804",
    "ch39-four-jet-weierstrass-cyclic-charge-two.md":
        "cc01191fed4229b2b91c61b0a21ac86d921abe62b7b2099a00a4bf6890f3333a",
    "ch39-cyclic-serre-explicit-first-zero-theta.py":
        "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    "ch39-cyclic-serre-explicit-first-zero-theta.md":
        "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
}
POINTS = range(5)
S_NUMERATOR = (-4, -3, -2, -1)


def check_isometries(classification, arithmetic):
    act = classification["act"]
    multiply = arithmetic["multiply"]
    rotation = classification["R"]
    axes = range(4)
    identity = tuple(tuple(int(i == j) for j in axes) for i in axes)
    steps = (*identity, (-1,) * 4)
    gram = tuple(tuple(int(i == j) - Fraction(1, 5) for j in axes) for i in axes)
    inverse_gram = tuple(tuple(int(i == j) + 1 for j in axes) for i in axes)
    pairs = arithmetic["PAIRS"]
    sign = arithmetic["permutation_sign"]
    wedge = tuple(tuple(sign(ab + cd) if len(set(ab + cd)) == 4 else 0
                        for cd in pairs) for ab in pairs)
    scaled_star = multiply(wedge, arithmetic["exterior_square"](inverse_gram))
    assert all(isinstance(value, int) for row in scaled_star for value in row)
    powers = [identity]
    for _ in axes:
        powers.append(multiply(powers[-1], rotation))

    fixed_point_maps = {}
    for a, shift, form_sign in ((2, (2, 2, 1, 1), 1), (3, (1, 1, 1, 0), -1)):
        matrix = tuple(zip(*(steps[(a * j) % 5] for j in axes)))
        assert all(act(matrix, steps[j]) == steps[(a * j) % 5] for j in POINTS)
        assert multiply(matrix, rotation) == multiply(powers[a], matrix)
        assert arithmetic["determinant"](matrix) == -1
        assert multiply(tuple(zip(*matrix)), multiply(gram, matrix)) == gram

        f = classification["F"]
        exterior_pullback = tuple(zip(*arithmetic["exterior_square"](matrix)))
        pullback = act(exterior_pullback, f)
        assert pullback == tuple(form_sign * value for value in classification["P"])
        assert arithmetic["pfaffian"](f) == -1
        assert arithmetic["pfaffian"](pullback) == 1
        assert multiply(exterior_pullback, scaled_star) == tuple(
            tuple(-value for value in row) for row in multiply(scaled_star, exterior_pullback)
        )
        tangent = tuple((-a * classification[name]) % 5 for name in ("X_WEIGHT", "Y_WEIGHT"))
        assert tangent == {2: (2, 1), 3: (3, 4)}[a]

        image = act(matrix, S_NUMERATOR)
        inverse = pow(a, -1, 5)
        assert image == tuple(inverse * u + 5 * d for u, d in zip(S_NUMERATOR, shift))
        assert act(matrix, tuple(-u for u in S_NUMERATOR)) == tuple(-u for u in image)
        fixed_point_maps[a] = tuple((inverse * t) % 5 for t in POINTS)
        for b in POINTS:
            shifted = multiply(powers[b], matrix)
            assert act(shifted, steps[0]) == steps[b]
            assert act(shifted, steps[1]) == steps[(a + b) % 5]
            assert all((u - v) % 5 == 0
                       for u, v in zip(act(shifted, S_NUMERATOR), image))
        print(f"a={a}: A={matrix}, det=-1, A*s={inverse}*s+{shift}, A*f={pullback}")
        print(f"a={a}: fixed point indices={fixed_point_maps[a]}, tangent weights={tangent}")
    return fixed_point_maps


def check_fixed_fibers(classification, arithmetic, line_weights, fixed_point_maps):
    canonical = classification["CANONICAL"]
    # On a free orbit the evaluation target is the regular representation.
    section_weights = {0, 1, 3, 4}
    missing_weight, = set(POINTS) - {(canonical + w) % 5 for w in section_weights}
    twist = (-missing_weight * pow(2, -1, 5)) % 5
    assert missing_weight == 3 and twist == 1
    target = tuple(tuple(sorted(((w + twist) % 5, (-w - twist) % 5)))
                   for w in line_weights)
    assert target == ((1, 4), (1, 4), (2, 3), (2, 3), (1, 4))
    print(f"free orbit: missing K*L^2 weight={missing_weight}, L twist={twist}")
    print(f"target +3, t=0,1,2,3,4: {target}")

    witnesses = (
        (((0, "x4", "0"),), 2, 1),
        (((2, "x2", "0"), (-2, "x2", "0")), 3, 3),
    )
    f_square_complex = -2 * arithmetic["pfaffian"](classification["F"])
    target_charge = 5 - f_square_complex
    assert target_charge == 3
    signed = classification["signed"]
    for scheme, socle_weight, expected_twist in witnesses:
        assert classification["extension_socle_weight"](scheme) == socle_weight
        assert classification["stable"](scheme)
        twist, weight_table = classification["fiber_weights"](scheme, line_weights)
        assert twist == expected_twist
        source = tuple(weight_table[signed(t)] for t in POINTS)
        assert source == ((2, 3), (1, 4), (2, 3), (2, 3), (1, 4))
        charge = sum(classification["SHAPES"][shape] for _, shape, _ in scheme) - f_square_complex
        assert charge == 2
        print(f"source {charge:+d}: {scheme}, L twist={twist}, fibers={source}")
        for a, permutation in fixed_point_maps.items():
            matches = []
            for shift in POINTS:
                pulled = tuple(tuple(sorted((a * e) % 5 for e in source[(t + shift) % 5]))
                               for t in permutation)
                if pulled == target:
                    matches.append(shift)
            assert matches == [0]
            pulled = tuple(tuple(sorted((a * e) % 5 for e in source[t]))
                           for t in permutation)
            print(f"pulled {-charge:+d}, a={a}, translation={matches[0]}, "
                  f"L twist={a * twist % 5}, fibers={pulled}")

    # The gluing argument in the report is the reason for the modulus five.
    witness_bound = 4 - f_square_complex
    minimum_charge, = (k for k in range(-witness_bound, witness_bound + 1)
                       if (k - target_charge) % 5 == 0)
    assert minimum_charge == -2
    print(f"physical charge modulo 5 = {target_charge}; |k| <= {witness_bound} "
          f"permits only {minimum_charge}")
    print(f"minimum ordinary YM / pi^2 = {8 * abs(minimum_charge)}; "
          f"ASD k={minimum_charge}; Dirac (n+,n-)=(0,{abs(minimum_charge)})")


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    classification = run_path(str(HERE / CLASSIFICATION))
    for name, expected in classification["SOURCE_HASHES"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    arithmetic = run_path(str(HERE / (classification["SOURCE"] + ".py")))
    line_weights = classification["check_geometry"](arithmetic)
    classification["check_sections"](line_weights)
    fixed_point_maps = check_isometries(classification, arithmetic)
    check_fixed_fibers(classification, arithmetic, line_weights, fixed_point_maps)


if __name__ == "__main__":
    main()
