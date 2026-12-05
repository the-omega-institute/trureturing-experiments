"""Check that no good prime can meet both arms on the Gaussian diagonals."""

from fractions import Fraction
from itertools import chain, product
from math import comb, lcm
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpq
from sympy.polys.domains import QQ_I
from sympy.polys.rings import ring


ROOT = Path(__file__).resolve().parent
JET = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (2, 0, 0),
       (1, 1, 0), (0, 2, 0), (0, 0, 1))
LEFT_ROOT = {
    (Fraction(3, 14), -1): (187, -84, 410),
    (Fraction(3, 14), 1): (-187, -84, 410),
    (Fraction(1, 3), -1): (44, -33, 85),
    (Fraction(1, 3), 1): (-44, -33, 85),
}
RIGHT_ROOT = (108086, 100848, 138925)


def weighted_jet(terms, left_sign, right_sign):
    """Translate to the signed Gaussian point, retaining weights at most two."""
    real = [fmpq(0) for _ in JET]
    imaginary = real.copy()
    for powers, value in terms.items():
        a, b, c = map(int, powers)
        for position, (j, k, ell) in enumerate(JET):
            if a < j or b < k or c < ell:
                continue
            exponent = (a + b + c - j - k - ell) % 4
            term = (comb(a, j) * comb(b, k) * comb(c, ell)
                    * left_sign**(a-j) * right_sign**(b-k) * value)
            coefficients = imaginary if exponent % 2 else real
            coefficients[position] += term if exponent < 2 else -term
    return tuple(QQ_I(Fraction(str(x)), Fraction(str(y)))
                 for x, y in zip(real, imaginary, strict=True))


def prime_exceptions(value):
    norm = value.x**2 + value.y**2
    assert norm
    return lcm(abs(int(norm.numerator)), int(norm.denominator),
               int(value.x.denominator), int(value.y.denominator))


def verify_binary_identities():
    _, a, b, c, lam, nu, x, y = ring("a,b,c,lam,nu,x,y", QQ_I)
    quadratic = a*x*x + b*x*y + c*y*y
    linear = lam*x + nu*y
    resultant = a*nu*nu - b*lam*nu + c*lam*lam
    assert nu**2*quadratic - resultant*x*x == linear*(b*nu*x + c*(nu*y-lam*x))
    assert lam**2*quadratic - resultant*y*y == linear*(b*lam*y + a*(lam*x-nu*y))


def gaussian_roots(order, mounting):
    return tuple(QQ_I(Fraction(a, denominator), Fraction(b, denominator))
                 for a, b, denominator in (LEFT_ROOT[order, mounting], RIGHT_ROOT))


def gaussian_reset_modulus(terms, order, mounting):
    """Check the two allowed non-Gaussian control residues in each direction."""
    _, control = ring("control", QQ_I)
    gaussian_unit = QQ_I(0, 1)
    modulus = 1
    for axis, root in enumerate(gaussian_roots(order, mounting)):
        expected = (control**2 + 1)**2 * (control - root)**2 * (control + 1/root)**2
        modulus = lcm(modulus, prime_exceptions(root))
        for sign in (1, -1):
            fibre = control.ring.zero
            for powers, value in terms.items():
                fixed = int(powers[axis])
                power = int(powers[2]) + fixed
                coefficient = QQ_I(Fraction(str(value))) * sign**fixed * gaussian_unit**(power % 4)
                fibre += coefficient * control**int(powers[1-axis])
            leading = fibre[(8,)]
            assert leading and fibre == leading * expected
            modulus = lcm(modulus, prime_exceptions(leading))
    return modulus


def transport_series(terms, axis, sign, other, limit):
    """Expand at the boundary with shared, opposite and transport weights 1, 2, 2."""
    axes = axis, 1-axis, 2
    base = sign * QQ_I(0, 1), other, QQ_I(0, 1)
    degrees = [max(int(exponents[k]) for exponents in terms) for k in axes]
    powers = [tuple(value**n for n in range(degree+1))
              for value, degree in zip(base, degrees, strict=True)]
    series = {}
    for exponents, coefficient in terms.items():
        a, b, c = (int(exponents[k]) for k in axes)
        coefficient = QQ_I(Fraction(str(coefficient)))
        for x in range(min(a, limit)+1):
            first = coefficient * comb(a, x) * powers[0][a-x]
            for y in range(min(b, (limit-x)//2)+1):
                second = first * comb(b, y) * powers[1][b-y]
                for d in range(min(c, (limit-x-2*y)//2)+1):
                    exponent = x, y, d
                    value = second * comb(c, d) * powers[2][c-d]
                    series[exponent] = series.get(exponent, QQ_I.zero) + value
    return series


def transport_modulus(phase, boundary, reset_jets):
    """Check the reduced transport equation at both candidate opposite roots."""
    modulus = 1
    terms = phase.to_dict()
    zero = QQ_I.zero
    active = {}
    for axis, sign, opposite, root in boundary:
        f = reset_jets[axis, sign, opposite]
        h = transport_series(terms, axis, sign, root, 2)
        assert not h.get((0, 0, 0), zero) and not h.get((1, 0, 0), zero)
        derivative = h[(0, 1, 0)]
        modulus = lcm(modulus, prime_exceptions(derivative))
        a = -h.get((2, 0, 0), zero)/derivative
        b = -h.get((0, 0, 1), zero)/derivative
        xx_y = f.get((2, 1, 0), zero)
        y_y = f.get((0, 2, 0), zero)
        y_d = f.get((0, 1, 1), zero)
        assert f.get((4, 0, 0), zero) + xx_y*a + y_y*a*a == zero
        linear = xx_y*b + f.get((2, 0, 1), zero) + 2*y_y*a*b + y_d*a
        quadratic = y_y*b*b + y_d*b + f.get((0, 0, 2), zero)
        modulus = lcm(modulus, prime_exceptions(linear))
        if quadratic:
            assert (axis, sign) not in active
            kappa = -linear/quadratic
            active[axis, sign] = root, a+b*kappa, kappa
            modulus = lcm(modulus, prime_exceptions(quadratic))
    assert len(active) == 4
    return modulus, active


def reset_boundary(terms, order, mounting):
    boundary = [(axis, sign, index, root)
                for axis, alpha in enumerate(gaussian_roots(order, mounting))
                for sign in (1, -1)
                for index, root in enumerate((alpha, -1/alpha))]
    reset_jets = {(axis, sign, index): transport_series(terms, axis, sign, root, 4)
                  for axis, sign, index, root in boundary}
    for series in reset_jets.values():
        assert all(not value for (x, y, d), value in series.items() if x+2*y+2*d < 4)
    return boundary, reset_jets


def main(*, reverse=False):
    verify_binary_identities()
    model = run_path(str(ROOT / "waist-four-four-equal-first-elimination.py"))
    finiteness = run_path(str(ROOT / "waist-four-four-global-finiteness.py"))
    if reverse:
        genus = run_path(str(ROOT / "waist-four-four-component-genus.py"))
        verify_diagonal = run_path(str(ROOT / "waist-four-four-complex-diagonals.py"))["verify_diagonal"]
    modulus = 2
    transport_degree = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        constant_count = linear_count = 0
        systems = finiteness["phase_systems"](model, order, mounting)
        first = next(systems)
        reset_terms = first[1].to_dict()
        modulus = lcm(modulus, gaussian_reset_modulus(reset_terms, order, mounting))
        boundary, reset_jets = reset_boundary(reset_terms, order, mounting)
        for ring, reset, signs, index, phase, exceptional in chain((first,), systems):
            transport_degree = max(transport_degree, reset.degrees()[2], phase.degrees()[2])
            transport_exceptions, _ = transport_modulus(phase, boundary, reset_jets)
            modulus = lcm(modulus, transport_exceptions)
            if reverse:
                projection, _ = finiteness["main_projection"](
                    reset, phase, 0, ring, genus, exceptional
                )
                terms = {(s, t, power): value
                         for (t, s, power), value in genus["integer_primitive"](projection).items()}
                for sign in (1, -1):
                    modulus = lcm(modulus, *verify_diagonal(terms, sign))
                print("Reverse projection", order, mounting, signs, index, flush=True)
            phase_terms = phase.to_dict()
            modulus = lcm(modulus, *(int(c.denominator)
                                     for terms in (reset_terms, phase_terms) for c in terms.values()))
            for left_sign, right_sign in product((1, -1), repeat=2):
                f0, fx, fy, fxx, fxy, fyy, fu = weighted_jet(reset_terms, left_sign, right_sign)
                point = order, mounting, signs, index, left_sign, right_sign
                assert not (f0 or fx or fy or fu) and fxx and fyy, point
                modulus = lcm(modulus, prime_exceptions(fxx), prime_exceptions(fyy))
                g0, gx, gy, *_ = weighted_jet(phase_terms, left_sign, right_sign)
                if g0:
                    modulus = lcm(modulus, prime_exceptions(g0))
                    constant_count += 1
                else:
                    value = fxx*gy**2 - fxy*gx*gy + fyy*gx**2
                    assert value, point
                    modulus = lcm(modulus, prime_exceptions(value))
                    linear_count += 1
        assert (constant_count, linear_count) == (16, 16)
        print(order, mounting, constant_count, linear_count, flush=True)
    print("Exceptional modulus:", hex(modulus), flush=True)
    print("Maximum transport degree of the reset and phase rows:", transport_degree, flush=True)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--reverse"])
    main(reverse=bool(sys.argv[1:]))
