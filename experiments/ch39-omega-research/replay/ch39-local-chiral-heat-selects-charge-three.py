#!/usr/bin/env python3
"""Replay the rational heat coefficients, weight inequalities and fixed fibers."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-opposite-chirality-fixed-fiber-action-minimum.py":
        "3deef43319bc272fe05bfbc0220c33c4e4f69ade814eb483c612c763ab599f13",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-adjacent-step-weierstrass-triple-bubble.md":
        "c54a3b94d99ca470479faf3be8c9f48c2af917ec042ec1a604f473f0fb5d16da",
}
CHARGES = (3, -2)


def chiral_heat(energy, charge):
    return (Q(energy, 3) + Q(charge, 2), Q(energy, 3) - Q(charge, 2))


def action(eta, u, v, charge, energy):
    plus, minus = chiral_heat(energy, charge)
    return eta * energy + u * plus + v * minus


def check_heat():
    # Work in units of |F|^2 and then insert (4 pi)^-2 |F|_2^2 = Y/2.
    bundle_curvature_trace = -4 * 2
    endomorphism_squared_trace = 4
    total_per_energy = (Q(bundle_curvature_trace, 12)
                        + Q(endomorphism_squared_trace, 2)) / 2
    assert total_per_energy == Q(2, 3)
    print(f"Full Dirac a4 / Y = {total_per_energy}")

    # The embedded pair on the square torus has two opposite line curvatures.
    # Heat factors: x/sinh(x) = 1 - x^2/6 + ..., cosh(x) = 1 + x^2/2 + ...
    fluxes = (-3, -2, -1, 1, 2, 3)
    for m, n in product(fluxes, repeat=2):
        energy, charge = m * m + n * n, 2 * m * n
        from_landau = tuple(
            Q((m + sign * n) ** 2, 2) - Q(energy, 6) for sign in (1, -1)
        )
        assert from_landau == chiral_heat(energy, charge)
        zero_modes = (abs(charge), 0) if charge > 0 else (0, abs(charge))
        assert zero_modes[0] - zero_modes[1] == charge
        assert from_landau[0] - from_landau[1] == charge
    print(f"Abelian embedding: {len(fluxes)**2} signed nonzero flux pairs")

    expected_full = {3: (Q(5, 2), Q(-1, 2)), -2: (Q(-1, 3), Q(5, 3))}
    for charge in CHARGES:
        full = chiral_heat(abs(charge), charge)
        assert full == expected_full[charge]
        kernel = (3, 0) if charge == 3 else (0, 2)
        positive = tuple(a4 - size for a4, size in zip(full, kernel))
        assert positive == (Q(-abs(charge), 6),) * 2
        print(f"k={charge:+d}: a4={tuple(map(str, full))}, kernel={kernel}, "
              f"positive-only a4={positive[0]} on each chirality")


def check_action():
    expected = {
        (0, 1, 2): (Q(3, 2), Q(3)),
        (0, 3, 4): (Q(11, 2), Q(17, 3)),
        (0, 1, 1): (Q(2), Q(4, 3)),
        (0, 7, 8): (Q(27, 2), Q(11)),
        (0, 8, 7): (Q(33, 2), Q(9)),
        (0, 13, 17): (Q(24), Q(24)),
        (1, 0, 1): (Q(5, 2), Q(11, 3)),
    }
    for (eta, u, v), energies in expected.items():
        actual = tuple(action(eta, u, v, charge, abs(charge)) for charge in CHARGES)
        assert actual == energies, (eta, u, v, actual)
        assert actual[1] - actual[0] == Q(13 * v - 17 * u - 6 * eta, 6)
        print(f"(eta,u,v)=({eta},{u},{v}): S(+3)={actual[0]}, S(-2)={actual[1]}")

    for eta, u, v in product((Q(-3, 2), Q(0), Q(1, 6), Q(1, 5), Q(1), Q(8)),
                             range(18), range(18)):
        alpha, beta = eta + Q(u + v, 3), Q(u - v, 2)
        strict = alpha > abs(beta)
        gap = action(eta, u, v, -2, 2) - action(eta, u, v, 3, 3)
        assert gap == Q(13 * v - 17 * u - 6 * eta, 6)
        assert (strict and gap > 0) == (Q(6 * eta + 17 * u, 13) < v < 6 * eta + 5 * u)
        if strict:
            for charge in (3, 8, 13, -2, -7, -12):
                assert action(eta, u, v, charge, abs(charge) + Q(1, 7)) > (
                    action(eta, u, v, charge, abs(charge))
                )
            for near, far in ((3, 8), (8, 13), (-2, -7), (-7, -12)):
                assert action(eta, u, v, near, abs(near)) < action(eta, u, v, far, abs(far))

    for eta in (Q(0), Q(1, 6), Q(1, 5), Q(1), Q(13, 6), Q(9)):
        expected_minimum = (1, 2) if 6 * eta <= 1 else (0, 6 * eta // 13 + 1)
        feasible = [
            (u, v) for u, v in product(range(18), repeat=2)
            if Q(6 * eta + 17 * u, 13) < v < 6 * eta + 5 * u
        ]
        assert expected_minimum in feasible
        u_min, v_min = expected_minimum
        assert all(u >= u_min and v >= v_min for u, v in feasible)
    print("eta=0: componentwise minimum (u,v)=(1,2), boundaries 1/5 and 13/17")
    assert Q(13 * 4 - 17 * 3, 6) == Q(1, 6)
    assert 2 * 4 - 3 * 3 == -1
    print("(eta,u,v)=(0,3,4): S(-2)-S(+3) tends to 1/6 at t=0 and -1 at infinity")


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    run_path(str(HERE / "ch39-opposite-chirality-fixed-fiber-action-minimum.py"),
             run_name="__main__")
    fiber_weights = tuple(
        tuple(sorted(((1 + 3 * t * t) % 5, (-1 - 3 * t * t) % 5))) for t in range(5)
    )
    assert fiber_weights == ((1, 4), (1, 4), (2, 3), (2, 3), (1, 4))
    print(f"Same L0*chi on the adjacent-step free orbit: {fiber_weights}")
    check_heat()
    check_action()


if __name__ == "__main__":
    main()
