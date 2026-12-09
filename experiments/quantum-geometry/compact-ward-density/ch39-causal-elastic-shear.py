"""Replay a causal elastic source with matched energy and momentum densities."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
from runpy import run_path


SPEED = Q(1, 2)
PULSE_TIME = Q(4)
PULSE_WIDTH = Q(1, 16)
BUMP_POWER = 6


def stress_symbols():
    """Check the existing transverse, trace-free stress in derivative coordinates."""
    folder = Path(__file__).resolve().parent
    ward = run_path(str(folder / "ch39-compact-ward-density.py"))
    retarded = run_path(str(folder / "ch39-tracefree-retarded.py"))
    kinetic = run_path(str(folder / "ch39-compact-vlasov-shear.py"))
    symbols = kinetic["stress_symbols"](ward, retarded)

    def derivative(poly, axis):
        return {tuple(power + (i == axis) for i, power in enumerate(key)): value
                for key, value in poly.items()}

    axes = range(1, 4)
    assert all(symbols[i, j] == symbols[j, i] for i, j in symbols)
    assert not ward["add"](*(symbols[i, i] for i in axes))
    for j in axes:
        assert not ward["add"](*(derivative(symbols[i, j], i - 1) for i in axes))
    for pair, terms in symbols.items():
        axial = {key: value for key, value in terms.items() if key[1:] == (0, 0)}
        expected = {(3, 0, 0): Q(1)} if pair in ((2, 3), (3, 2)) else {}
        assert axial == expected
    return symbols


def check_orbit_moments():
    # These polynomial identities have degree at most one in each tensor
    # entry, one in u, and four in y and z. A product grid suffices.
    for diagonal, cross, u, y, z in product(range(2), range(2), range(2),
                                             range(-2, 3), range(-2, 3)):
        def weight(a, b):
            return diagonal * (a*a - b*b) + 2 * cross * a * b

        orbit = ((u, y, z), (u, -z, y), (u, -y, -z), (u, z, -y))
        weights = tuple(weight(a, b) for _, a, b in orbit)
        assert sum(weights) == 0
        for coordinate in zip(*orbit):
            assert sum(w * v for w, v in zip(weights, coordinate)) == 0
        assert (weight(y, z) - weight(-y, z)) * y * z == 4 * cross * y*y * z*z

    # Rational velocities on the same mass shell for an individual collision.
    incoming = (SPEED, 0, 0)
    outgoing = (0, Q(3, 10), Q(2, 5))
    for velocity in (incoming, outgoing):
        assert sum(component**2 for component in velocity) == SPEED**2
        momentum_over_energy = (1, *velocity)
        partner = (1, *(-component for component in velocity))
        pair_momentum = tuple(a + b for a, b in zip(momentum_over_energy, partner))
        assert pair_momentum == (2, 0, 0, 0)


def bump_derivative_terms(order):
    """Return coefficients and powers of x and (1-x²) for an interior derivative."""
    for quadratic in range(order//2 + 1):
        linear = order - 2 * quadratic
        chosen = linear + quadratic
        ways = factorial(order) // (factorial(linear) * factorial(quadratic))
        coefficient = (ways * prod(range(BUMP_POWER - chosen + 1, BUMP_POWER + 1))
                       * (-2)**linear * (-1)**quadratic)
        yield coefficient, linear, BUMP_POWER - chosen


def check_support_and_envelope(symbols):
    earliest = PULSE_TIME - PULSE_WIDTH
    assert 0 < SPEED < 1
    assert earliest > 0 and earliest**2 > 3
    # At R e1, R>1, the distance to the spatial cube is at least R−1.
    no_arrival_before = earliest - 1
    assert no_arrival_before == Q(47, 16)

    terms_by_order = tuple(tuple(bump_derivative_terms(order)) for order in range(4))
    assert all(remaining >= 3 for terms in terms_by_order for _, _, remaining in terms)
    bounds = tuple(sum(abs(coefficient) for coefficient, _, _ in terms)
                   for terms in terms_by_order)
    assert bounds == (1, 12, 132, 1320)
    max_entry = max(sum(abs(coefficient) * prod(bounds[order] for order in powers)
                        for powers, coefficient in terms.items())
                    for terms in symbols.values())
    half_weight = 3 * SPEED**2 * max_entry / 2
    assert half_weight == 1296
    return no_arrival_before, half_weight


def bump_moment(power):
    """Integrate x^power (1-x²)^6 over [-1,1] for even power."""
    assert power % 2 == 0
    return sum(Q(2 * (-1)**j * comb(BUMP_POWER, j), power + 2*j + 1)
               for j in range(BUMP_POWER + 1))


def fourth_pulse_derivative():
    # F'''' at the pulse center puts the derivatives on the longitudinal bump.
    fourth = sum((-1)**j * comb(BUMP_POWER, j) * prod(range(2*j-3, 2*j+1))
                 * PULSE_WIDTH**(2*j-4) * bump_moment(2*j-4)
                 for j in range(2, BUMP_POWER + 1))
    return bump_moment(0)**2 * PULSE_WIDTH * fourth


def angular_enclosure():
    # Pair opposite axial cosines before expanding (1−s μ)^(-1).
    def term(j):
        return SPEED**(2*j+4) / ((2*j+1) * (2*j+3) * (2*j+5))

    count = 12
    lower = sum(term(j) for j in range(count))
    upper = lower + term(count) / (1 - SPEED**2)
    return lower, upper


def main():
    symbols = stress_symbols()
    check_orbit_moments()
    no_arrival_before, half_weight = check_support_and_envelope(symbols)
    fourth = fourth_pulse_derivative()
    assert fourth > 0
    lower, upper = (fourth * endpoint for endpoint in angular_enclosure())
    assert Q("0.0307385042828") < lower < upper < Q("0.0307385042847")

    print(f"Cross tide vanishes for R > 1 and u < {no_arrival_before}")
    print("Matched pair four-momentum and angular density and flux identities verified")
    print(f"Common envelope amplitude {half_weight + 1} exceeds signed half-weight bound {half_weight}")
    print(f"Exact F''''(4) = {fourth}")
    print("Outgoing R*(R0203_plus - R0203_minus)/(4G) at u=4 lies in [0.0307385042828, 0.0307385042847]")


if __name__ == "__main__":
    main()
