"""Eliminate the first middle control from the fixed six-edge matching equations."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import factorial, gcd, lcm, prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpq_mpoly_ctx, fmpz, nmod_mpoly_ctx, nmod_poly


HERE = Path(__file__).resolve().parent
GEOMETRY = run_path(str(HERE / "waist-three-six-all-clock-sectors.py"))["target_geometry"]
PHASE = run_path(str(HERE / "waist-three-five-fixed-scan.py"))["exact_angle"]
REMOVE = run_path(str(HERE / "waist-four-three-elimination.py"))["remove_nonzero_factors"]
EXISTENCE = run_path(str(HERE / "waist-three-six-real-existence.py"))


def flint_rational(value):
    return fmpq(value.numerator, value.denominator)


def complex_product(left, right):
    x, y = left
    u, v = right
    return x*u-y*v, x*v+y*u


def equations(index):
    geometry, path, edges, incoming, terminal_tangent, terminal_normal, _ = GEOMETRY(index)
    dot, cross = geometry["dot"], geometry["cross"]
    start, end = path[0], path[-1]
    direction = cross(start, incoming)
    axes = start, direction, incoming
    terminal = end, terminal_tangent, terminal_normal
    frames = [tuple(flint_rational(dot(axis, vector)) for axis in axes) for vector in terminal]
    ring = fmpq_mpoly_ctx.get(("a", "b", "c"), "lex")
    a, b, c = ring.gens()
    ha, hb, hc = (1+t*t for t in (a, b, c))
    ca, cb, cc = (1-t*t for t in (a, b, c))
    sa, sb, sc = (2*t for t in (a, b, c))
    denominator = ha*hb*hc
    first = [ca*x+sa*y for x, y, _ in frames]
    d, p, n = [-sc*y-cc*ha*axis[2] for y, axis in zip(first, frames)]
    ell, m, n = -cb*p-sb*d, cb*d-sb*p, hb*n
    vd, vp, _ = [cc*y-sc*ha*axis[2] for y, axis in zip(first, frames)]
    g = cb*vp+sb*vd
    # V cross U is the first-edge tangent with reversed sign, independent of c.
    nd, np, _ = [sa*x-ca*y for x, y, _ in frames]
    sine = hc*(-cb*np-sb*nd)
    square = m*m+n*n
    assert square == g*g+sine*sine == denominator**2-ell**2
    rho = prod(edges)
    reset = ca*cb*cc*ell*g*m - fmpq(rho.numerator, rho.denominator)*denominator**2*square
    divisors = ha, hb, hc, square
    phase_real, phase_imag = PHASE(edges)

    def phase(signs):
        a_sign, b_sign, c_sign, middle_sign, sine_sign, n_sign = signs
        outer = complex_product(complex_product((ca, a_sign*sa), (cb, b_sign*sb)),
                                (cc, c_sign*sc))
        middle = complex_product((middle_sign*g, sine_sign*sine),
                                 (middle_sign*m, n_sign*n))
        real, imag = complex_product(outer, middle)
        return REMOVE(phase_real*real+phase_imag*imag-ell*square, divisors)

    return ring, REMOVE(reset, divisors), phase, (sine, n)


def evaluate(polynomial, coordinates):
    grouped = {}
    for (a, b, c), value in polynomial.to_dict().items():
        grouped.setdefault(a, {}).setdefault(b, {})[c] = value

    def horner(coefficients, x):
        result = arb(0)
        for exponent in range(max(coefficients), -1, -1):
            result = result*x + coefficients.get(exponent, 0)
        return result

    return horner({a: horner({b: horner({c: arb(value) for c, value in c_terms.items()},
                                        coordinates[2]) for b, c_terms in b_terms.items()},
                             coordinates[1]) for a, b_terms in grouped.items()}, coordinates[0])


def exact_projection(reset, phase, ring):
    def primitive(polynomial):
        terms = polynomial.to_dict()
        denominator = lcm(*(int(value.denominator) for value in terms.values()))
        integers = {monomial: int(value*denominator) for monomial, value in terms.items()}
        content = gcd(*integers.values())
        return {monomial: value//content for monomial, value in integers.items()}

    first, second = map(primitive, (reset, phase))
    first_degree, second_degree = reset.degrees()[2], phase.degrees()[2]
    first_norm, second_norm = (sum(map(abs, terms.values())) for terms in (first, second))
    bound = (factorial(first_degree+second_degree)
             * first_norm**second_degree * second_norm**first_degree)
    modulus, residues = 1, {}
    prime = 2**61-1
    while modulus <= 2*bound:
        while not fmpz(prime).is_prime():
            prime -= 2
        modular_ring = nmod_mpoly_ctx.get(("a", "b", "c"), prime, "lex")
        low_reset, low_phase = (modular_ring.from_dict({key: value % prime for key, value in terms.items()})
                                for terms in (first, second))
        if (low_reset.degrees()[2], low_phase.degrees()[2]) == (first_degree, second_degree):
            coefficients = low_reset.resultant(low_phase, "c").to_dict()
            inverse = pow(modulus, -1, prime)
            residues = {
                key: value + modulus*((int(coefficients.get(key, 0))-value)*inverse % prime)
                for key in residues.keys() | coefficients.keys()
                for value in (residues.get(key, 0),)
            }
            modulus *= prime
        prime -= 2
    centered = {key: value if value <= modulus//2 else value-modulus
                for key, value in residues.items()}
    assert all(abs(value) <= bound for value in centered.values())
    return ring.from_dict(centered)


def genus_bound(projection):
    for prime in (101, 103, 107, 109, 113, 127, 131):
        ring = nmod_mpoly_ctx.get(("a", "b"), prime, "lex")
        try:
            reduced = ring.from_dict({
                (a, b): int(value.numerator)*pow(int(value.denominator), -1, prime) % prime
                for (a, b, c), value in projection.to_dict().items()
            })
        except ValueError:
            continue
        if reduced.degrees() != (20, 20):
            continue
        unit, factors = reduced.factor()
        if len(factors) != 1 or factors[0][1] != 1 or unit*factors[0][0] != reduced:
            continue
        da, db = reduced.derivative("a"), reduced.derivative("b")
        smooth = next(((a, b) for a in range(prime) for b in range(prime)
                       if not reduced(a, b) and (da(a, b) or db(a, b))), None)
        if smooth is None:
            continue

        def coefficient(poly, power):
            terms = poly.to_dict()
            return nmod_poly([int(terms.get((a, power), 0))
                              for a in range(poly.degrees()[0]+1)], prime)

        determinant = coefficient(reduced.resultant(db, "b"), 0)
        assert determinant
        lead = coefficient(reduced, 20)
        parts = determinant.factor_squarefree()[1]
        simple = next(factor for factor, multiplicity in parts if multiplicity == 1)
        count = (simple // simple.gcd(lead)).degree()
        assert count > 38
        return prime, smooth, count, (count-40+3)//2
    raise AssertionError("no good irreducible reduction")


def projected_factors(reset, phase, ring):
    projected = exact_projection(reset, phase, ring)
    assert projected.degrees() == (96, 96, 0)
    a, b, _ = ring.gens()
    projected = REMOVE(projected, (1+a*a, 1+b*b, 1-a*a, 1-b*b))
    unit, factors = projected.factor()
    assert unit*prod(factor**multiplicity for factor, multiplicity in factors) == projected
    return factors


def no_projective_point(factor, prime):
    terms = factor.to_dict()
    denominator = lcm(*(int(value.denominator) for value in terms.values()))
    integers = {powers: int(value*denominator) for powers, value in terms.items()}
    content = gcd(*integers.values())
    residues = [(a, b, (value//content) % prime) for (a, b, c), value in integers.items()]
    points = [(value, 1) for value in range(prime)] + [(1, 0)]
    for (a0, a1), (b0, b1) in product(points, repeat=2):
        value = sum(coefficient*a0**a*a1**(2-a)*b0**b*b1**(2-b)
                    for a, b, coefficient in residues)
        if value % prime == 0:
            return False
    return True


def check_all_signs():
    for index in (4, 6):
        ring, reset, phase, (sine, _) = equations(index)
        c = ring.gens()[2]
        third_sine = REMOVE(sine, (1+c*c,))
        assert third_sine.degrees() == (2, 2, 0)
        lower = None
        for outer_a, outer_b, outer_c, third, fifth in product((-1, 1), repeat=5):
            signs = outer_a, outer_b, outer_c, 1, third, fifth
            factors = projected_factors(reset, phase(signs), ring)
            counts = {"third_sine": 0, "local_obstruction": 0, "high_genus": 0}
            for factor, multiplicity in factors:
                if factor.degrees() == (20, 20, 0):
                    assert multiplicity == 1
                    prime, point, simple_roots, genus = genus_bound(factor)
                    lower = genus if lower is None else min(lower, genus)
                    counts["high_genus"] += 1
                elif factor.degrees() == (2, 2, 0):
                    if not (third_sine % factor):
                        counts["third_sine"] += 1
                    else:
                        assert no_projective_point(factor, 19), (index, signs, factor)
                        counts["local_obstruction"] += 1
                else:
                    raise AssertionError((index, signs, factor.degrees()))
            assert counts == {"third_sine": 1, "local_obstruction": 4, "high_genus": 2}
            print(index, signs, counts, "smallest genus bound so far", lower, flush=True)
        print(f"Target {index}: all 32 sign systems have only finitely many rational replies.", flush=True)


def check_boxes():
    for index, middle_sign, center in EXISTENCE["BOXES"]:
        ring, reset, phase, (sine, n) = equations(index)
        points = tuple(map(flint_rational, map(Fraction, center)))
        radius = arb(fmpq(1, 10**10))
        boxes = tuple(arb(value)+arb(0, radius) for value in points[:2]) + (arb(points[2]),)
        sine_value, n_value = (evaluate(poly, boxes) for poly in (sine, n))
        assert all(not value.contains(0) for value in (*boxes, sine_value, n_value))
        signs = (*(1 if coordinate > 0 else -1 for coordinate in boxes),
                 middle_sign, 1 if sine_value > 0 else -1, 1 if n_value > 0 else -1)
        equation = phase(signs)
        print(index, signs, "reset", reset.degrees(), "phase", equation.degrees(), flush=True)
        factors = projected_factors(reset, equation, ring)
        selected = [(factor, multiplicity) for factor, multiplicity in factors
                    if evaluate(factor, boxes).contains(0)]
        print("candidate factors", [(factor.degrees(), count) for factor, count in selected], flush=True)
        ((projection, multiplicity),) = selected
        assert multiplicity == 1 and projection.degrees() == (20, 20, 0)
        prime, point, simple_roots, genus = genus_bound(projection)
        print("mod", prime, "smooth point", point, simple_roots,
              "simple branch values; genus at least", genus, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--boxes-only", action="store_true")
    args = parser.parse_args()
    ctx.prec = 160
    check_boxes()
    if not args.boxes_only:
        check_all_signs()
