#!/usr/bin/env python3
"""Replay the fixed Serre clock comparison with rational arithmetic and Arb."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
CERTIFICATE = "ch39-cyclic-serre-explicit-first-zero-theta"
SOURCE_HASHES = {
    CERTIFICATE + ".md": "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
    CERTIFICATE + ".py": "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    "ch39-six-magnetic-box-frequency.md":
        "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
    "ch39-cyclic-serre-zero-holdout-design.md":
        "bf2ec75fa843bf1b92a9f457ec54c2c594ce29adb9812d741755a427a38b5c14",
}


def check_lattice(steps, form):
    def norm_squared(vector):
        return sum(x * x for x in vector) - Fraction(sum(vector) ** 2, 5)

    # Set the fifth integer coordinate to zero. The triangle and pair-difference
    # bounds in the report reduce all possible minimizing lifts to this box.
    lifts = []
    for four_coordinates in product(range(-2, 3), repeat=4):
        vector = (*four_coordinates, 0)
        length_squared = norm_squared(vector)
        if length_squared <= 2:
            lifts.append((vector, length_squared, vector[0] - vector[1]))
    assert min(norm for _, norm, _ in lifts if norm > 0) == Fraction(4, 5)
    shortest = {v for v, norm, _ in lifts if norm == Fraction(4, 5)}
    assert shortest == {tuple(sign * x for x in step) + (0,)
                        for sign in (-1, 1) for step in steps}

    # All competitors share 2*tau**2. Compare their affine parts at both
    # endpoints of each closed branch interval.
    switch = Fraction(2, 5)
    for left, right, offset, slope, witness in (
        (0, switch, 0, 0, (0, 0, 0, 0, 0)),
        (switch, Fraction(1, 2), Fraction(4, 5), -2, (1, 0, 0, 0, 0)),
    ):
        for tau in (left, right):
            assert all(norm - 2 * tau * k >= offset + slope * tau
                       for _, norm, k in lifts)
            assert any(v == witness and norm - 2 * tau * k == offset + slope * tau
                       for v, norm, k in lifts)
    lower_tau, upper_tau = Fraction(31, 80), Fraction(39, 80)
    assert lower_tau < switch < upper_tau
    assert 2 * lower_tau**2 == 2 * upper_tau**2 - 2 * upper_tau + Fraction(4, 5)

    pairings = [[sum(v[i] * form[i][j] * w[j] for i in range(4) for j in range(4))
                 for w in steps] for v in steps]
    rotations = [p for p in permutations(range(5))
                 if all(pairings[i][j] == pairings[p[i]][p[j]]
                        for i in range(5) for j in range(5))]
    assert rotations == [tuple((i + shift) % 5 for i in range(5)) for shift in range(5)]
    print(f"rational lift search: {len(lifts)} lifts, 10 shortest vectors, switch = 2/5")
    print("origin/L-preserving isometries: 5 rotations times 2 signs")


def check_density_breakpoints():
    switch, half = Fraction(2, 5), Fraction(1, 2)
    maximum, second_minimum = Fraction(8, 25), Fraction(3, 10)
    assert 2 * switch**2 == 2 * switch**2 - 2 * switch + Fraction(4, 5) == maximum
    assert 2 * half**2 - 2 * half + Fraction(4, 5) == second_minimum
    assert (2 * switch)**2 == 2 * maximum
    assert (2 * (half - switch))**2 == 2 * (maximum - second_minimum)
    assert 2 * switch + 2 * (half - switch) == 1
    print("exact density breakpoints: 3/10, 8/25; total mass = 1")


def smooth_first_height():
    # The holdout design sets theta(g_1) = -pi/2 on the increasing branch.
    pi = arb.pi()

    def discrepancy(height):
        return acb(arb(1) / 4, height / 2).lgamma().imag - height * pi.log() / 2 + pi / 2

    left, right = arb(14), arb(15)
    # The real digamma series is strictly increasing along a+i*y, a>0, y>0.
    derivative_at_left = (acb(arb(1) / 4, left / 2).digamma().real - pi.log()) / 2
    assert derivative_at_left > arb(2) / 5
    assert discrepancy(left) < 0 < discrepancy(right)
    for _ in range(120):
        midpoint = (left + right) / 2
        assert midpoint.is_exact()
        value = discrepancy(midpoint)
        if value < 0:
            left = midpoint
        else:
            assert value > 0
            right = midpoint
    assert discrepancy(left) < 0 < discrepancy(right)
    return left.union(right)


def check_clock(label, height, phase, geometry, source, serre, bounds):
    real_periods, imag_periods, steps, _ = geometry
    certify = source["strictly_between"]
    certify(height, *bounds[0])
    certify(phase, *bounds[1])
    assert arb(1) / 2 < phase < 1
    tau = 1 - phase
    assert 0 < tau < arb(2) / 5
    squared_distance = 2 * tau**2
    distance = squared_distance.sqrt()
    percentile = 2 * tau
    certify(squared_distance, *bounds[2])
    certify(distance, *bounds[3])
    certify(percentile, *bounds[4])

    tail = source["theta_tail"](2)
    assert tail < arb("5.92e-87")
    values = [[source["normalized_theta"](real_periods, imag_periods,
                                          tuple(phase * x for x in step),
                                          2, alpha, (0, 0), tail)
               for alpha in source["BITS"]] for step in steps]
    for rows in combinations(values, 4):
        determinant = source["complex_determinant"](rows, serre["permutation_sign"])
        certify(abs(determinant), *bounds[5])
    print(f"{label} n=1: height={height.str(24, more=True)}, t={phase.str(24, more=True)}")
    print(f"  d^2={squared_distance.str(24, more=True)}, d={distance.str(24, more=True)}, "
          f"F(d^2)={percentile.str(24, more=True)}")
    print(f"  all five |det| lie in {bounds[5]}")
    return squared_distance


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.threads, ctx.prec = 1, 256
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    source = run_path(str(HERE / (CERTIFICATE + ".py")))
    for name, expected in source["SOURCE_HASHES"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name

    serre = run_path(str(HERE / source["SERRE"]))
    geometry = source["marked_geometry"](serre)
    check_lattice(geometry[2], source["form_matrix"](source["F"]).tolist())
    check_density_breakpoints()

    first = run_path(str(HERE / source["FIRST_ZERO"]))
    hardy_z = run_path(str(HERE / source["HARDY"]))["hardy_z"]
    actual_phase, _ = first["first_zero_phases"](hardy_z)
    j, denominator = first["HEIGHT_TICK"], first["HEIGHT_DENOMINATOR"]
    actual_height = (arb(j) / denominator).union(arb(j + 1) / denominator)
    smooth_height = smooth_first_height()
    arc = (1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()
    smooth_phase = smooth_height * arc / (2 * arb.pi())
    actual = check_clock("actual", actual_height, actual_phase, geometry, source, serre, (
        ("14.13472514173469379045725", "14.13472514173469379045726"),
        ("0.92708282782569018223119", "0.92708282782569018223120"),
        ("0.01063382799579588391491", "0.01063382799579588391492"),
        ("0.10312045381880300818925", "0.10312045381880300818926"),
        ("0.14583434434861963553761", "0.14583434434861963553762"),
        ("0.0002443392373747", "0.0002443392373749"),
    ))
    smooth = check_clock("smooth", smooth_height, smooth_phase, geometry, source, serre, (
        ("14.51791962826223365054196", "14.51791962826223365054197"),
        ("0.95221618023367102266357", "0.95221618023367102266358"),
        ("0.00456658686292202376451", "0.00456658686292202376452"),
        ("0.06757652597553401727041", "0.06757652597553401727042"),
        ("0.09556763953265795467285", "0.09556763953265795467286"),
        ("0.00002007837543957", "0.00002007837543958"),
    ))
    source["strictly_between"](actual - smooth, "0.00606724113287386015039",
                              "0.00606724113287386015041")
    print("actual d^2 > smooth d^2; both good; n=2..257 holdout unscored")


if __name__ == "__main__":
    main()
