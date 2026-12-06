"""Certify three shared final-leg levels for the registered Hopf pilot."""

from collections import Counter
from pathlib import Path
from runpy import run_path

from flint import arb, ctx
from sympy import Poly, QQ, Symbol, factorint, resultant


ROOT = Path(__file__).resolve().parent
X = Symbol("x")
U = X / 2
F = Poly(X**3 + X**2 + 4*X - 4, X, domain=QQ)
COSINES = (U, U, U, (1-X)/2, U, (1-X)/2)
RADII = (
    1-U**2/2-U/4,
    3*U**2/4+5*U/8+QQ(5, 8),
    -U**2/4-3*U/8+QQ(3, 8),
    (-4*U**2-8*U+6)/11,
    3*U**2/4+5*U/8+QQ(5, 8),
    (2*U**2+4*U+8)/11,
)


def reduce(expression):
    return Poly(expression, X, domain=QQ).rem(F)


def certify_dyadic_obstruction(widths, numerators):
    # The simple root 7 modulo 32 gives an embedding K -> Q_2. Check only
    # the residues used in the four valuation cases of the lower bound.
    assert F.eval(7) % 32 == 0 and F.diff().eval(7) % 2 == 1
    for row, coefficients, scale, modulus, residue in (
        (0, widths, 4, 8, 3),
        (0, numerators, 2, 2, 1),
        (3, numerators, 2, 32, 16),
        (5, widths, 4, 64, 32),
        (5, numerators, 2, 16, 8),
    ):
        # Lift one further bit when a residue modulo 64 is needed.
        root = 7 if modulus <= 32 else 7+32*((-int(F.eval(7))//32) % 2)
        integral = coefficients[row]*scale
        assert all(c.q == 1 for c in integral.all_coeffs())
        assert integral.eval(root) % modulus == residue
    # The two widths in rows 4 and 6 are identical, hence both have v_2 = 3.
    assert widths[3] == widths[5]


def shared_levels(evaluate, root):
    widths = tuple(reduce(1-a**2) for a in COSINES)
    numerators = tuple(reduce(v*b.as_expr()) for v, b in zip(RADII, widths, strict=True))
    certify_dyadic_obstruction(widths, numerators)
    shifts = {}
    levels = {}
    for i, j, z, y, slope in (
        (0, 1, -2*X, (X**2+X)/2+1, QQ(5, 3)),
        (3, 5, (1-X**2)/2, (X**2+3)/2, QQ(-8, 3)),
    ):
        ratio = (numerators[j]*numerators[i].invert(F)).rem(F)
        z, y = reduce(z), reduce(y)
        offset = (2*(ratio*z-slope*y)*(slope**2-ratio).invert(F)).rem(F)
        shifts[i], shifts[j] = z+offset, y+slope*offset

    ratio_root = reduce((X**2+3*X+6)/4)
    h = QQ(1, 9)
    d = reduce(X**2+X+2)
    shifts[2] = (((d/h-h)/2)*ratio_root.invert(F)).rem(F)
    shifts[4] = (d/h+h)/2

    for i, shift in shifts.items():
        denominator = (shift**2+widths[i]).rem(F)
        levels[i] = (numerators[i]*denominator.invert(F)).rem(F)
        assert arb(".00169") < evaluate(levels[i], root) < arb(".024")
    assert levels[0] == levels[1]
    assert levels[2] == levels[4]
    assert levels[3] == levels[5]
    assert len(set(levels.values())) == 3
    for row, expected in ((0, {11}), (2, {23}), (3, set())):
        denominator, numerator = (1-levels[row]).clear_denoms()
        norm = int(resultant(F, numerator))
        factors = factorint(abs(int(denominator)*norm))
        assert {p for p in factors if p % 4 == 3} == expected
        for prime, root_value in ((11, 3), (23, 4)):
            assert (int(denominator) % prime == 0) == (prime in expected)
            assert int(denominator) % prime**2 != 0
            assert numerator.eval(root_value) % prime != 0
            assert F.discriminant() % prime != 0
            assert sum(F.eval(value) % prime == 0 for value in range(prime)) == 1
            assert F.eval(root_value) % prime == 0
    return shifts, levels


def certify_phase(registry, native, pilot, coefficients, trigger, lifted_root, shifts, levels):
    t = native["T"]
    factor = Poly.from_list(coefficients, t, domain=QQ).monic()
    root, = native["real_roots"](factor)
    _, lower, upper = root
    slope = arb(str(lower)).union(arb(str(upper)))
    u = t if trigger == 3 else (1-t)/(1+t)
    reduce_rational = registry["reduce_rational"]
    reverse = [reduce_rational(expr, factor) for expr in pilot["target_polynomials"](u)]
    dot, multiply, conjugate = (native[key] for key in ("dot", "multiply", "conjugate"))

    def lift(poly):
        return reduce_rational(poly.as_expr().subs(X, 2*u), factor)

    assert lift(F).is_zero

    def spinor(vertex):
        return tuple(a+b*t for a, b in zip(*vertex))

    def chord(point, finish):
        relative = multiply(conjugate(finish), point)
        return sum(coordinate**2 for coordinate in relative[2:])/dot(relative, relative)

    shorts, longs = registry["matched_routes"](native, root)
    counts = Counter()
    for endpoint in shorts.keys() & longs.keys():
        for parity, routes in enumerate((shorts[endpoint], longs[endpoint])):
            for route in set(routes):
                start, finish = map(spinor, route[-2:])
                denominator, numerator = reduce_rational(dot(finish, finish), factor).clear_denoms()
                assert denominator % 23 != 0 and numerator.eval(lifted_root) % 23 != 0
                left, right = (p[0]-trigger*p[1] for p in (start, finish))
                old_cut = tuple(right*a-left*b for a, b in zip(start, finish))
                index = reverse.index(reduce_rational(chord(old_cut, finish), factor))
                cosine = reduce_rational(dot(start, finish)/dot(finish, finish), factor)
                assert cosine == lift(reduce(COSINES[index]))
                assert reduce_rational(chord(start, finish), factor) == lift(reduce(
                    (1-COSINES[index]**2)*RADII[index]))
                shift = lift(shifts[index])
                value = pilot["evaluate"](shift, slope)
                assert not value.contains(0)
                sign = 1 if value > 0 else -1
                parameter = sign*shift-cosine
                assert pilot["evaluate"](parameter, slope) > 0
                cut = tuple(a+parameter.as_expr()*b for a, b in zip(start, finish))
                target = reduce_rational(chord(cut, finish), factor)
                assert target == lift(levels[index])
                pilot["check_target_valuation"](target, lifted_root, parity)
                norm = reduce_rational(dot(cut, cut), factor)
                denominator, numerator = norm.clear_denoms()
                divisor = int(denominator)
                residue = int(numerator.eval(lifted_root))
                assert residue % 23**2 != 0 and divisor % 23**2 != 0
                assert (int(residue % 23 == 0)-int(divisor % 23 == 0)) % 2 == parity
                counts[index] += 1
    assert counts == {i: 4 for i in range(6)}
    return sum(len(shorts[key])*len(longs[key]) for key in shorts.keys() & longs.keys())


if __name__ == "__main__":
    ctx.prec = 160
    registry = run_path(str(ROOT / "native-seam-turn-height-order.py"))
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    pilot = run_path(str(ROOT / "native-seam-prime-23-hopf-pilot.py"))
    (_, lower, upper), = native["real_roots"](F)
    root = arb(str(lower)).union(arb(str(upper)))
    shifts, levels = shared_levels(pilot["evaluate"], root)
    cases = zip(registry["PHASES"], (3, 2), (301, 521), strict=True)
    assert sum(certify_phase(registry, native, pilot, *case, shifts, levels) for case in cases) == 128
    for rows in ((0, 1), (2, 4), (3, 5)):
        print(tuple(i+1 for i in rows), pilot["evaluate"](levels[rows[0]], root))
    print("Three exact chord levels select cuts of the required parity on all 128 pairs.")
    print("Dyadic residues rule out a common level on even rows 1, 4 and 6.")
    print("The three levels have respective odd inert-place supports {11}, {23}, and {}.")
