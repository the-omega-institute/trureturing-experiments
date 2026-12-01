#!/usr/bin/env python3
"""Exact finite replay for the cyclic Serre limit at an integer phase."""

from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-cyclic-serre-explicit-first-zero-theta.md":
        "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
    "ch39-cyclic-serre-phase-exception-set.md":
        "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    "ch39-cyclic-serre-phase-exception-set.py":
        "8cb35d77c30538e9d669175c0cad98fbacf192078d43cf76e7b6afe8c70fb957",
    "ch39-cyclic-serre-punctual-charge-two.md":
        "69037c6b3c5491e521c963f4bc4f293dabdc9fd5d7268fd60af519104a2a8440",
    "ch39-cyclic-serre-punctual-charge-two.py":
        "509f60602ccc1271372d8ff208bb3ff601ca93de56a660f93419250180a29232",
    "ch39-metric-serre-three-charge-self-dual-bundle.py":
        "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
}
BASIS = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1))
NAMES = ("1", "x", "y", "x^2", "xy")
RULES = (
    ((0, 2), (1, 0), 1),  # y^2 = tx in x/a, y/b
    ((3, 0), (0, 1), 2),  # x^3 = t^2 y
    ((2, 1), (0, 0), 3),  # x^2 y = t^3
)


def weight(monomial):
    x, y = monomial
    return (x + 3 * y) % 5


def reduce_monomial(x, y, t=0):
    while (x, y) not in BASIS:
        for (lx, ly), (rx, ry), dt in RULES:
            if x >= lx and y >= ly:
                x, y, t = x - lx + rx, y - ly + ry, t + dt
                break
        else:
            raise AssertionError((x, y, t))
    return (x, y), t


def check_algebra(cyclotomic):
    weights = tuple(map(weight, BASIS))
    assert weights == (0, 1, 3, 2, 4)
    for left, right, t_power in RULES:
        assert weight(left) == weight(right)
        assert sum(left) == sum(right) + t_power
    assert tuple(
        (x, y) for x, y in product(range(4), repeat=2)
        if all(x < lx or y < ly for (lx, ly), _, _ in RULES)
    ) == tuple(sorted(BASIS))

    for i, j in product(range(5), repeat=2):
        fourier_sum = cyclotomic((row * (weights[i] - weights[j]), 1) for row in range(5))
        assert fourier_sum == (5 * (i == j), 0, 0, 0)

    # The rule products are forced by the independent weights and the t valuation.
    table = {}
    for i, j in product(range(5), repeat=2):
        left, right = BASIS[i], BASIS[j]
        monomial, t_power = reduce_monomial(left[0] + right[0], left[1] + right[1])
        target = weights.index((weights[i] + weights[j]) % 5)
        assert monomial == BASIS[target]
        assert t_power == sum(left) + sum(right) - sum(monomial)
        table[i, j] = target if t_power == 0 else None

    socle = tuple(NAMES[i] for i in range(5) if all(table[i, j] is None for j in (1, 2)))
    assert socle == ("x^2", "xy")
    pairing = tuple(tuple(int(table[i, j] == 2) for j in range(5)) for i in range(5))
    assert pairing == (
        (0, 0, 1, 0, 0),
        (0, 0, 0, 0, 0),
        (1, 0, 0, 0, 0),
        (0, 0, 0, 0, 0),
        (0, 0, 0, 0, 0),
    )
    annihilator = tuple(NAMES[i] for i, row in enumerate(pairing) if not any(row))
    assert annihilator == ("x", "x^2", "xy")
    print("flat basis=(1,x,y,x^2,xy); Fourier weights=(0,1,3,2,4)")
    print("special ideal=(y^2,x^3,x^2y); socle=(x^2,xy)")
    print("dual functional=[y]; annihilator=(x,x^2,xy); residual ideal=(x,y^2)")
    return len(BASIS), len(BASIS) - len(annihilator)


def main():
    for name, expected in HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    arithmetic = run_path(str(HERE / "ch39-metric-serre-three-charge-self-dual-bundle.py"))
    previous = run_path(str(HERE / "ch39-cyclic-serre-punctual-charge-two.py"))
    fibers = previous["check_geometry"](arithmetic)
    previous["check_sections"](fibers)
    assert {-w % 5 for w in (0, 1, 3, 4)} == {0, 1, 2, 4}
    containing_translates = sorted(
        j for j in previous["SIGNED"] if previous["theta_contains"](j, (0, "y2", ""))
    )
    assert containing_translates == [-1, 1]
    length, residual_length = check_algebra(previous["reduce_cyclotomic"])
    f_squared = -2 * arithmetic["pfaffian"](previous["F"])
    incoming = length - f_squared
    bottom = residual_length - f_squared
    assert (f_squared, incoming, bottom, incoming - bottom) == (2, 3, 0, 3)
    print("residual length=2; theta translates=-1,+1; f^2=2")
    print("complex c2: E_t=3, E_t tensor L=5, E_0**=0; loss=3")
    print("physical ch2: E_t=+3; energy: 24*pi^2")


if __name__ == "__main__":
    main()
