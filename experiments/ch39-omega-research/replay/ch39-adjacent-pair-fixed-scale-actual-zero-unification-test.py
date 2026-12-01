#!/usr/bin/env python3
"""Finite certificates for the adjacent-pair Serre fixed-scale argument."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz_mat


HERE = Path(__file__).resolve().parent
SPECTRUM = "ch39-instantonic-collision-twist-spectrum.py"
COLLISION = "ch39-cyclic-serre-flat-double-dual-at-collision.py"
SCALE_SOURCE = "ch39-fixed-scale-zero-crossing-density.md"
SOURCES = {
    SPECTRUM: "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    COLLISION: "d9593997539b65ba80a8f051d7006398fbb8cbbf5ba86098a33822a1a2966e65",
    SCALE_SOURCE: "0950db1d9587b16826826568d9c550cace6b54aaf5ae2406a493828b08146251",
    "ch39-cyclic-serre-flat-double-dual-at-collision.md":
        "4b17d69e1fba34be41f76e1359110af3ea8a210112d5a5c61a496f424c58fdd5",
    "ch39-cyclic-serre-phase-exception-set.md":
        "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    "ch39-instantonic-collision-twist-spectrum.md":
        "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    "ch39-equivariant-low-spectrum-spin-gauge-obstruction.md":
        "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
}


def ball(value):
    rational = F(value)
    return arb(rational.numerator) / rational.denominator


def enclose(label, value, lower, upper):
    assert arb(lower) < value < arb(upper), (label, value)
    print(f"{label} in ({lower}, {upper})")


def check_adjacent_geometry(spectrum):
    steps = (*spectrum["STEPS"], (-1,) * 4)
    adjacent = [tuple(a + b for a, b in zip(steps[i], steps[(i + 1) % 5]))
                for i in range(5)]
    for point in adjacent[1:]:
        assert gcd(*(a - b for a, b in zip(adjacent[0], point))) == 1
    half_points = {tuple(value % 2 for value in point) for point in adjacent}
    assert len(half_points) == 5 and (0, 0, 0, 0) not in half_points
    x1, x2, x3, x4 = adjacent[0]
    assert (x1, x2, x3 - x4, x4) == (1, 1, 0, 0)
    # The p and q half-period bits translate beta and alpha, respectively.
    alpha, beta = (1, 1), (1, 0)
    odd_points = set()
    for p1, p2, q1, q2 in product(range(2), repeat=4):
        alpha_shift = (alpha[0] + q1, alpha[1] + q2)
        beta_shift = (beta[0] + p1, beta[1] + p2)
        if sum(a * b for a, b in zip(alpha_shift, beta_shift)) % 2:
            odd_points.add((p1, p2, q1 + q2, q2))
    odd_points = {tuple(value % 2 for value in point) for point in odd_points}
    assert odd_points == half_points | {(0, 0, 0, 0)}
    assert abs(fmpz_mat(adjacent[:4]).det()) == 1
    # At the three fixed points of Theta_0, the lifted flat line of
    # character 3 cannot map nontrivially into E's fiber.
    for j in (0, 1, -1):
        line_weight = (1 + 3*j*j) % 5
        assert 3 not in {line_weight, -line_weight % 5}
    print("adjacent orbit: primitive differences and 5 nonzero odd half-periods")
    print("half-period quotient cycle: [0] + [T] + [-T]; length 3")


def check_flat_gaps(spectrum, fields):
    spin = (0, 0, 1, 1)
    assert spectrum["shell_counts"](0, spin, 1, F(1, 2), F(2)) == {F(0): 4, F(2): 80}
    assert spectrum["shell_counts"](0, spin, 2, F(1, 2), F(1, 2)) == {F(1, 2): 8}
    norm_squared = spectrum["norm_squared"]
    rotate_twice = (F(1, 2), F(-1, 2), F(0), F(0))
    half_short = (F(0), F(0), F(1, 2), F(-1, 2))
    for sign in (-1, 1):
        raw = tuple(a + sign * b for a, b in zip(rotate_twice, half_short))
        assert all(x % 1 == F(1, 2) for x in raw)
        assert norm_squared(raw) == 1
    assert tuple(q for _, q, _ in fields) == (1, -4, 2, -3, 6, 0)
    assert {q % 2 for _, q, _ in fields if q} == {0, 1}
    for j, expected in ((1, F(7, 40)), (2, F(3, 40))):
        assert min(spectrum["spin_minimum"](j, bits, True)
                   for bits in spectrum["SPINS"]) == expected
    print("flat gaps: j=1 >= 7/40, j=2 >= 3/40, j=0 positive >= 1/2")
    print("untwisted trivial-flat zero counts: 4 per odd tower")
    print("k=2 scalar squared gaps for the half-twisted tower: 1 and 1")


def check_fixed_window(fields):
    dimensions = ((3, 2), (3, 1), (3, 1), (1, 2), (1, 1))
    odd_weights, even_weights = [], []
    for (_, charge, _), (color, weak) in zip(fields[:5], dimensions, strict=True):
        weights = (F(charge**2 * color * weak, 45),
                   F(2*color, 3) if weak == 2 else 0,
                   F(2*weak, 3) if color == 3 else 0)
        (odd_weights if charge % 2 else even_weights).append(weights)
    odd = tuple(map(sum, zip(*odd_weights, strict=True)))
    even = tuple(map(sum, zip(*even_weights, strict=True)))
    assert odd == (F(8, 15), F(8, 3), F(4, 3))
    assert tuple(a + b for a, b in zip(odd, even)) == (F(8, 3),) * 3

    two_pi = 2 * arb.pi()
    a0 = [2 * two_pi / arb(coupling)**2
          for coupling in ("0.467453", "0.63811", "1.0583")]
    b12, b23 = ball(F(109, 15)), ball(F(23, 6))
    d12, d23 = a0[0] - a0[1], a0[1] - a0[2]
    j0 = b23*d12 - b12*d23
    projected = F(23, 6)*(odd[0] - odd[1]) - F(109, 15)*(odd[1] - odd[2])
    assert projected == -F(268, 15)
    required = two_pi * j0 / ball(projected)
    log_ratio = (two_pi*d23 - ball(odd[1] - odd[2])*required) / b23
    mu0, kk = arb(1000), arb(2 * 10**16)
    mu = mu0 * log_ratio.exp()
    lower_time, upper_time = (kk / mu)**2, (kk / mu0)**2
    enclose("W_odd - W_even at crossing", required, "14.27147026", "14.27147028")
    enclose("mu_star [GeV]", mu, "669943233730000", "669943233750000")
    enclose("lower heat time", lower_time, "800", "900")
    assert upper_time == arb(4 * 10**26) and upper_time > lower_time
    enclose("four zero levels", 4 * log_ratio, "108", "110")
    enclose("physical window log ratio", (upper_time / lower_time).log() / 2,
            "27", "27.5")

    # Q[n] >= |n|^2 and n^2 >= |n| for n in Z.
    trace_at_one = 4 * (1 + 2 / (arb(1).exp() - 1))**4
    assert trace_at_one < arb(100)
    gap = ball(F(1, 25))
    b2 = (3*gap).exp() * (1 + 2 / (arb(3).exp() - 1))**4
    assert b2 < arb("1.7") and 4*gap / (2 - b2) < arb(1)
    print("rank-two Gram bound excludes s <= 1/25 on the half-twisted tower")

    def tail(g):
        return 50 * (-799*g).exp() / (800*g)

    for minimum, limit in ((F(3, 40), "1e-25"), (F(1, 2), "1e-170"),
                           (F(1, 25), "1e-12")):
        assert tail(ball(minimum)) < arb(limit)
        print(f"whole-tower finite weight for gap {minimum} < {limit}")
    assert arb("1e-25") < required < arb(108) < 4*log_ratio - arb("1e-170")
    a_star = a0[2] + (7*log_ratio - ball(F(4, 3))*required) / two_pi
    enclose("common inverse coupling (including even tower bound)",
            a_star - arb("1e-12", "1e-12"), "38", "39")


def check_clock_frequencies():
    real_numerators = (745, 505, 465)
    radicands = [867**2 - n*n for n in real_numerators]
    assert all(F(2*n, 867).denominator > 1 for n in real_numerators)
    for i, left in enumerate(radicands):
        for right in radicands[i+1:]:
            assert isqrt(left*right)**2 != left*right
    print("three infinite-order clock phases in distinct imaginary quadratic fields")


def main():
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    ctx.prec = 192
    ctx.threads = 1
    spectrum = run_path(str(HERE / SPECTRUM))
    fields = spectrum["source_fields"]()
    check_adjacent_geometry(spectrum)
    # Once both projections are nonzero, the normalized orbit gives exactly
    # the original finite relative algebra, so reuse its certificate.
    run_path(str(HERE / COLLISION))["main"]()
    check_flat_gaps(spectrum, fields)
    check_fixed_window(fields)
    check_clock_frequencies()


if __name__ == "__main__":
    main()
