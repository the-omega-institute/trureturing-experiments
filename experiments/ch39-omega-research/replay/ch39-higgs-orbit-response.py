"""Certify the conditional Wilson–Higgs response on the entire unit doublet sphere."""

from fractions import Fraction
from importlib import import_module
from itertools import combinations, product
import json
from math import comb, factorial

from flint import acb, arb, ctx


PIN = "faef4000cab6817fd7a5fd73d1cfb68a8f028a67"
PRIOR = import_module("ch39-common-action-wilson-higgs-response")
SIGNS = (-1, 1)
P, A, B, C, D = PRIOR.POLE, PRIOR.A, PRIOR.B, PRIOR.C, PRIOR.D
CELLS = ((P, A, B, C), (P, A, B, D))
ORDER = 16


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def dihedral(cell, edge, vertices):
    u, v = edge
    w, z = (site for site in cell if site not in edge)
    origin = vertices[u]
    along, first, second = (
        tuple(a - b for a, b in zip(vertices[site], origin)) for site in (v, w, z)
    )
    norm = dot(along, along)
    projected = [
        tuple(norm * coordinate - dot(ray, along) * axis
              for coordinate, axis in zip(ray, along))
        for ray in (first, second)
    ]
    a, b = projected
    return (arb(dot(a, b)) / arb(dot(a, a) * dot(b, b)).sqrt()).acos()


def patch(clock_angles):
    prior = PRIOR.certify_geometry()
    vertices = tuple(v for v in product(range(30), repeat=3)
                     if dot(v, v) == PRIOR.SQUARED_RADIUS)
    edges, faces = (
        sorted({simplex for cell in CELLS for simplex in combinations(sorted(cell), size)})
        for size in (2, 3)
    )
    assert (len(edges), len(faces)) == (9, 7)
    for x in SIGNS:
        assert all(PRIOR.weak_exponent(x, P, v) == 0
                   and PRIOR.clock_address((P, v), vertices) == (0, 0)
                   for v in (A, B, C, D))
        # The upper diagonal phases of W_L, W_R and W_L W_R.
        assert (1j ** sum(PRIOR.weak_exponent(x, u, v)
                         for u, v in PRIOR.directed_edges(PRIOR.LEFT_LOOP)),
                1j ** sum(PRIOR.weak_exponent(x, u, v)
                         for u, v in PRIOR.directed_edges(PRIOR.RIGHT_LOOP))) == (1j, -1j*x)
        assert PRIOR.weak_trace(x, PRIOR.WINDING_LOOP) == x

    # Each bond adds the endpoint norms. Only an edge with both endpoints
    # occupied also adds the overlap, which is Re(H_P[1]) on the identity star.
    coefficients = []
    for apex in (C, D):
        norms = dict.fromkeys((P, A, B, C, D), 0) | {P: 1, apex: 1}
        bond_constant = sum(norms[u] + norms[v] for u, v in edges)
        overlap_coefficient = -2 * sum(norms[u] * norms[v] for u, v in edges)
        potential = sum((norm - 1)**2 for norm in norms.values())
        coefficients.append((bond_constant, overlap_coefficient, potential))
    assert coefficients == [(7, -2, 3)] * 2
    assert prior["common_on_support_Higgs_phase"] == 7

    assert all(PRIOR.action_fourier_terms(x, faces, vertices) ==
               PRIOR.action_fourier_terms(1, faces, vertices) for x in SIGNS)
    # Cosine makes an address and its negative equivalent.
    fourier = {}
    for address, count in PRIOR.action_fourier_terms(1, faces, vertices).items():
        key = max(address, tuple(-entry for entry in address))
        fourier[key] = fourier.get(key, 0) + count
    gauge = 15 * len(faces) - sum(count * (i * clock_angles[0] + j * clock_angles[1]).cos()
                                  for (i, j), count in sorted(fourier.items()))
    dihedral_sum = sum(dihedral(cell, edge, vertices)
                       for cell in CELLS for edge in combinations(cell, 2))
    regge = (2 * len(edges) * arb.pi() - dihedral_sum) / (8 * arb.pi())
    return {
        "cell_edges_and_faces": [len(edges), len(faces)],
        "bond_coefficients_constant_and_Re_H_P_2": list(coefficients[0][:2]),
        "site_potential": coefficients[0][2],
        "gauge_identity_trace_constant": 15 * len(faces),
        "weyl_loop_cosines_p_q_coefficient": [[*key, fourier[key]] for key in sorted(fourier)],
        "gauge_action": gauge,
        "regge_action": regge,
        "full_action_constant": gauge + regge + 10,
        "ultraviolet_weak_angle": prior["ultraviolet_weak_angle"],
    }


def polynomial_moment(n, k):
    """Integral of t**n * (1-2*t)**k on [0,1]."""
    return sum(Fraction(comb(k, j) * (-2)**j, n + j + 1) for j in range(k + 1))


def ball(center, radius):
    return arb(center.numerator) / center.denominator + arb(
        0, arb(radius.numerator) / radius.denominator
    )


def euclidean_moment(k):
    # I_0(2 sqrt(t)) is sum t**n / (n!)**2 with a geometric bound on its tail.
    radius = Fraction(1, factorial(ORDER + 1)**2) / (1 - Fraction(1, (ORDER + 2)**2))
    value = sum(polynomial_moment(n, k) / factorial(n)**2 for n in range(ORDER + 1))
    return ball(value, radius)


def lorentzian_moment(odd):
    # J_0 and sin/cos have uniform first-omitted-term bounds on this domain.
    powers = range(odd, 2 * ORDER + odd + 1, 2)
    value = sum(
        Fraction((-1)**(n + (k - odd)//2), factorial(n)**2 * 2**k * factorial(k))
        * polynomial_moment(n, k)
        for n, k in product(range(ORDER + 1), powers)
    )
    bessel_error = Fraction(1, factorial(ORDER + 1)**2)
    next_power = 2 * ORDER + odd + 2
    trig_error = Fraction(1, 2**next_power * factorial(next_power))
    return ball(value, bessel_error + (1 + bessel_error) * trig_error)


def certify_marginals():
    # Polynomial coefficients in the unknown Euclidean moments M_0, M_1, M_2.
    for s in SIGNS:
        old = {(x, y): (1, Fraction(y + s*x, 2), Fraction(s*x*y, 4))
               for x, y in product(SIGNS, repeat=2)}
        new = {(x, y): (1, Fraction(s*x*y, 2), 0)
               for x, y in product(SIGNS, repeat=2)}
        for x in SIGNS:
            assert tuple(map(sum, zip(*(new[x, y] for y in SIGNS)))) == (2, 0, 0)
            assert tuple(map(sum, zip(*(old[x, y] for y in SIGNS)))) == (2, s*x, 0)
        for y in SIGNS:
            assert tuple(map(sum, zip(*(new[x, y] for x in SIGNS)))) == (2, 0, 0)
            assert tuple(map(sum, zip(*(old[x, y] for x in SIGNS)))) == (2, y, 0)


def interval(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)
    return [lower, upper]


def main():
    ctx.prec = 160
    zero = PRIOR.certify_zero()
    gamma = acb.zeta_zero(PRIOR.ZERO_INDEX).imag
    origin = (1 - arb(244)/1734).acos()
    p, q = (((1 - arb(d)/1734).acos() - origin) * gamma for d in (724, 804))
    geometry = patch((p, q))
    for key, lower, upper in (
        ("gauge_action", "90.47316561275", "90.47316561276"),
        ("regge_action", "1.70667382516", "1.70667382517"),
        ("full_action_constant", "102.17983943791", "102.17983943792"),
    ):
        geometry[key] = interval(geometry[key], lower, upper)

    certify_marginals()
    mass, first, second = (euclidean_moment(k) for k in range(3))
    i1, i2, i3 = (arb(2).bessel_i(k) for k in (1, 2, 3))
    assert mass.overlaps(i1) and first.overlaps(2*i2 - i1)
    assert second.overlaps(i1 - 4*i2 + 8*i3)

    mean = first / mass
    variance = second / mass - mean**2
    euclidean = mean / 2
    clocked = p.cos() * euclidean
    denominator, sine = (lorentzian_moment(odd) for odd in (0, 1))
    assert denominator > 0 and sine > 0
    lorentzian = sine / denominator
    return {
        "source_pin": PIN,
        "zero": {**zero, "cosine_of_common_804_clock_interval":
                 interval(q.cos(), "-0.668613", "-0.668612")},
        "patch": geometry,
        "original_factors_euclidean": {
            "X_mean_for_s_plus": interval(euclidean, "-0.06687257328", "-0.06687257327"),
            "connected_response_for_s_plus": interval(
                variance/4, "0.07989092533", "0.07989092534"
            ),
            "pure_gauge_laws_equal": False,
        },
        "one_triangle_euclidean": {
            "connected_response_for_s_plus": interval(
                euclidean, "-0.06687257328", "-0.06687257327"
            ),
            "clocked_connected_response_for_s_plus": interval(
                clocked, "0.04422114562", "0.04422114563"
            ),
            "pure_gauge_and_Higgs_laws_equal_to_baseline": True,
        },
        "one_triangle_lorentzian": {
            "connected_response_imaginary_part_for_s_plus": interval(
                lorentzian, "0.11381388357", "0.11381388358"
            ),
            "equal_pure_functionals_between_signs": True,
        },
    }


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2))
