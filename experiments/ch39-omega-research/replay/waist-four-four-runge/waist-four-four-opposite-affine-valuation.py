"""Replay the linear and quadratic opposite-control approximations on Gaussian branches."""

from fractions import Fraction
from itertools import chain, product
from math import lcm
from pathlib import Path
from runpy import run_path

from sympy.polys.domains import QQ_I


ROOT = Path(__file__).resolve().parent
source = run_path(str(ROOT / "waist-four-four-double-diagonal.py"))
model = run_path(str(ROOT / "waist-four-four-equal-first-elimination.py"))
finiteness = run_path(str(ROOT / "waist-four-four-global-finiteness.py"))

def weighted_part(terms, weight, opposite, transport):
    value = QQ_I.zero
    d_opposite = QQ_I.zero
    d_transport = QQ_I.zero
    for (shared_power, opposite_power, transport_power), coefficient in terms.items():
        if shared_power + 2 * opposite_power + 2 * transport_power != weight:
            continue
        value += coefficient * opposite**opposite_power * transport**transport_power
        if opposite_power:
            d_opposite += (
                opposite_power * coefficient * opposite**(opposite_power - 1)
                * transport**transport_power
            )
        if transport_power:
            d_transport += (
                transport_power * coefficient * opposite**opposite_power
                * transport**(transport_power - 1)
            )
    return value, d_opposite, d_transport


def opposite_pade_exception(reset, phase, axis, sign, root, opposite, transport):
    reset_jet = source["transport_series"](reset, axis, sign, root, 5)
    phase_jet = source["transport_series"](phase, axis, sign, root, 3)
    f0, f_y, f_k = weighted_part(reset_jet, 4, opposite, transport)
    h0, h_y, h_k = weighted_part(phase_jet, 2, opposite, transport)
    assert not f0 and not h0
    f1, _, _ = weighted_part(reset_jet, 5, opposite, transport)
    h1, _, _ = weighted_part(phase_jet, 3, opposite, transport)
    determinant = f_y * h_k - f_k * h_y
    assert determinant
    opposite_derivative = (f_k * h1 - h_k * f1) / determinant
    transport_derivative = (h_y * f1 - f_y * h1) / determinant
    slope = opposite / transport
    assert slope != root.y
    denominator_at_gaussian_point = QQ_I(0, 2) / (slope - root.y)
    cubic = denominator_at_gaussian_point * (opposite_derivative - slope * transport_derivative)
    assert cubic
    return lcm(*(source["prime_exceptions"](value)
                 for value in (root, determinant, denominator_at_gaussian_point, cubic)))


for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
    systems = finiteness["phase_systems"](model, order, mounting)
    first = next(systems)
    boundary, jets = source["reset_boundary"](first[1].to_dict(), order, mounting)
    gaussian_roots = source["gaussian_roots"](order, mounting)
    total = 0
    exception = lcm(*(source["prime_exceptions"](alpha**2 + 1) for alpha in gaussian_roots))
    for _, _, _, _, phase, _ in chain((first,), systems):
        _, active = source["transport_modulus"](phase, boundary, jets)
        for (axis, sign), (root, opposite_coefficient, transport_coefficient) in active.items():
            alpha = gaussian_roots[axis]
            assert root == alpha or root == -1 / alpha
            slope = alpha.y if root == alpha else alpha.y / alpha**2
            difference = opposite_coefficient - transport_coefficient * slope
            assert difference
            exception = lcm(exception, source["prime_exceptions"](difference))
            exception = lcm(exception, opposite_pade_exception(
                first[1].to_dict(), phase.to_dict(), axis, sign, root,
                opposite_coefficient, transport_coefficient,
            ))
            total += 1
    assert total == 32
    print(order, mounting, total, "nonzero slopes", exception.bit_length(), "additional modulus bits", flush=True)
    print(total, "nonzero cubic coefficients for the quadratic Padé relation", flush=True)
    print(f"Additional exceptional modulus {exception:#x}", flush=True)


def verify_marked_transport_directions():
    boundary = run_path(str(ROOT / "waist-four-four-split-runge-boundary.py"))
    pinned = run_path(str(ROOT / "waist-four-four-degree48-residues.py"))
    reset, phase, projection = pinned["reconstruct_models"]()
    terms = pinned["primitive_terms"](projection)
    sites, jets = source["reset_boundary"](reset.to_dict(), Fraction(1, 3), -1)
    _, active = source["transport_modulus"](phase, sites, jets)
    poly, tau, slope_coordinate = (boundary[name] for name in ("Poly", "TAU", "SLOPE"))
    roots = set()
    for sign in (1, -1):
        root, opposite, transport = active[1, sign]
        roots.add(root)
        slope = opposite / transport
        root_polynomial = poly.from_dict(
            {(1,): QQ_I.one, (0,): -root}, tau, domain=QQ_I
        )
        direction = poly.from_dict(
            {(1,): QQ_I.one, (0,): -slope}, slope_coordinate, domain=QQ_I
        )
        parts = boundary["gaussian_homogeneous_parts"](terms, 2, 0, root_polynomial, 11)
        assert all(part.is_zero for part in parts[:10])
        quotient, remainder = parts[10].div(direction**2)
        assert remainder.is_zero and not quotient.rem(direction).is_zero
        assert not parts[11].rem(direction).is_zero
        print(f"Shared second-control sign {sign:+d}: smooth vertical second direction", flush=True)
    assert len(roots) == 2


verify_marked_transport_directions()

