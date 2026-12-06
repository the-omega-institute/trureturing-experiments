"""Replay the exterior clock readings and entanglement test with exact rationals."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt


def rational_root(x):
    root = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert root * root == x
    return root


def shell_readings():
    radius = Q(10)
    enclosed = [Q("1.3875"), Q("1.472")]
    proper = [Q("0.5"), Q("0.7")]
    mass = {}
    lapse = {}
    for a, b in product(range(2), repeat=2):
        inner_root = rational_root(1 - 2 * enclosed[a] / radius)
        mass[a, b] = enclosed[a] + proper[b] * inner_root - proper[b]**2 / (2 * radius)
        lapse[a, b] = rational_root(1 - 2 * mass[a, b] / radius)
        assert lapse[a, b] == inner_root - proper[b] / radius
    predicted = lapse[1, 0] + lapse[0, 1] - lapse[0, 0]
    assert predicted == lapse[1, 1] == Q(77, 100)
    mixed = mass[1, 1] - mass[1, 0] - mass[0, 1] + mass[0, 0]
    assert mixed == -radius * (lapse[1, 0] - lapse[0, 0]) * (lapse[0, 1] - lapse[0, 0])
    assert mixed == -Q(1, 500)
    return predicted, mixed


def correlations_and_spectrum(s, joint):
    signs = (1, 1, 1, -1)
    digit_weight = (0, 1, 1, 2)
    rho = []
    for i in range(4):
        row = []
        for j in range(4):
            differing_bits = digit_weight[i ^ j]
            exponent = int(i != j) if joint else differing_bits
            row.append(Q(signs[i] * signs[j], 4) * s**exponent)
        rho.append(row)

    xz = sum((-1)**(i % 2) * rho[i][i ^ 2] for i in range(4))
    zx = sum((-1)**(i // 2) * rho[i][i ^ 1] for i in range(4))
    yy = sum(-(-1)**(i % 2 + i // 2) * rho[i][i ^ 3] for i in range(4))
    fidelity = (1 + xz + zx + yy) / 4
    pt = [[rho[(i & 2) | (j & 1)][(j & 2) | (i & 1)] for j in range(4)] for i in range(4)]

    # Both output states are graph-diagonal. Check four full eigenvector equations.
    spectrum = []
    for mask in range(4):
        v = [signs[i] * (-1)**digit_weight[i & mask] for i in range(4)]
        pv = [sum(x * c for x, c in zip(row, v)) for row in pt]
        eigenvalue = pv[0] / v[0]
        assert pv == [eigenvalue * c for c in v]
        spectrum.append(eigenvalue)
    assert sum(spectrum) == 1
    return (xz, zx, yy), fidelity, min(spectrum)


if __name__ == "__main__":
    lapse, mixed = shell_readings()
    print(f"Fourth lapse {lapse}. Mixed geometrized ADM mass {mixed}.")
    for joint, expected_fidelity, expected_min in (
        (True, Q(17, 32), -Q(1, 32)),
        (False, Q(121, 256), Q(7, 256)),
    ):
        correlations, fidelity, pt_min = correlations_and_spectrum(Q(3, 8), joint)
        assert (fidelity, pt_min) == (expected_fidelity, expected_min)
        name = "Joint pinching" if joint else "Independent local dephasing"
        print(f"{name}: XZ, ZX, YY = {', '.join(map(str, correlations))}; "
              f"fidelity {fidelity}, smallest partial-transpose eigenvalue {pt_min}")
