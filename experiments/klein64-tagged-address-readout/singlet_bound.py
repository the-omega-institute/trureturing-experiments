"""Exact dual certificate for joint cube readers reporting only total spin zero."""

from math import comb

import sympy as sp

from verify import CLASSES, RECIPROCAL_SUCCESS, SPINS, casimir, septic


def reciprocal_frame():
    # The coordinates U^a V^(7-a) are orthogonal with these squared norms.
    weights = [sp.Rational(1, 2**a * comb(7, a)) for a in SPINS]
    frame = sp.zeros(8)
    for _, root, _, _ in CLASSES:
        vector = septic(root)
        norm = sum(w * value**2 for w, value in zip(weights, vector))
        ring_size = 1 if root in (0, None) else 3
        for a in SPINS:
            for b in SPINS:
                # Averaging a threefold ring kills the other matrix entries.
                if ring_size == 1 or (a - b) % 3 == 0:
                    frame[a, b] += ring_size * vector[a] * vector[b] * weights[b] / norm
    assert frame.trace() == 8
    return sp.kronecker_product(frame, frame)


def spin_projectors():
    dimension = 64
    operator = sp.zeros(dimension)
    for a in SPINS:
        for b in SPINS:
            for (i, j), entry in casimir({(a, b): 1}).items():
                operator[8*i + j, 8*a + b] = entry
    identity = sp.eye(dimension)
    projectors = []
    for spin in SPINS:
        projector = identity
        eigenvalue = spin * (spin + 1)
        for other in SPINS:
            if other != spin:
                other_value = other * (other + 1)
                projector = projector * (operator - other_value * identity) / (eigenvalue - other_value)
        projectors.append(projector)
    assert sum(projectors, sp.zeros(dimension)) == identity
    return projectors


def contracted_block_score(left, right, frame, polynomial):
    # This product represents C C* in the weighted polynomial basis.
    squared = left * frame * right * frame * left
    power = squared
    trace = 0
    for k in range(1, 6):
        moment = power.trace()
        if k == 2:
            assert moment < 16  # all singular values are strictly below two
        trace += polynomial.nth(2*k) * moment
        if k < 5:
            power = power * squared
    return trace


def verify_singlet_bound():
    frame = reciprocal_frame()
    projectors = spin_projectors()
    diagonal = sum((2*l + 1) * (p * frame).trace() for l, p in enumerate(projectors))
    assert diagonal == sp.Rational(1142793040, 1682681) and diagonal > 679
    s = sp.symbols("s")
    once = (3*s - s**3) / 2
    polynomial = sp.Poly(s * once.subs(s, once), s)
    lower = 679
    for i, j, bound in [(1, 3, 15), (4, 6, 69), (5, 7, 147)]:
        value = contracted_block_score(projectors[i], projectors[j], frame, polynomial)
        assert value > 0 and 4 * (2*i + 1) * (2*j + 1) * value**2 > bound**2
        lower += bound
    singlet_upper = RECIPROCAL_SUCCESS**2 / lower
    product_rate = sp.Rational(5, 198)**2
    assert lower == 910 and singlet_upper == sp.Rational(1120, 1770093)
    assert product_rate - singlet_upper == sp.Rational(1415, 285575004)
    print(f"spin-zero-only success < {singlet_upper}; two independent readers attain {product_rate}")


if __name__ == "__main__":
    verify_singlet_bound()
