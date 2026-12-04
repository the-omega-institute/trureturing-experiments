"""Find exact local lifts on a signed four-sheeted Kummer twist."""

from itertools import product
from math import comb, gcd
from pathlib import Path
from runpy import run_path
import argparse
import json

from flint import fmpq_poly, fmpz, fmpz_mpoly_ctx, nmod_poly


RING = fmpz_mpoly_ctx.get(("x", "y"), "lex")
X, Y = RING.gens()
HERE = Path(__file__).resolve().parent


def boundary_parity(rows, boundary):
    def coefficient(u, v):
        return fmpq_poly([sum(comb(a,u)*comb(b,v)*value*boundary**(a-u)
                              for a,value in enumerate(row) if a >= u)
                          for b,row in enumerate(rows) if b >= v])

    fibre = coefficient(0,0)
    assert fibre.degree() == 20
    factors = fibre.factor()[1]
    assert all(factor.degree() == 2 for factor, _ in factors)
    assert sorted(multiplicity for _, multiplicity in factors) == [2,4,4]
    for factor, multiplicity in factors:
        if multiplicity == 2:
            assert coefficient(1,0) % factor
        else:
            assert all(not coefficient(u,v) % factor for u in range(2) for v in range(5-2*u)
                       if 2*u+v < 4)
            a, b, c = (coefficient(u,v) % factor for u,v in ((2,0),(1,2),(0,4)))
            assert a and c and (b*b-4*a*c) % factor


def model(rows, first, second):
    nx, ny = len(rows[0]) - 1, len(rows) - 1
    powers_x = [(first - X**2)**i * (first + X**2)**(nx-i) for i in range(nx+1)]
    powers_y = [(second - Y**2)**i * (second + Y**2)**(ny-i) for i in range(ny+1)]
    return sum(sum(coef * p for coef, p in zip(row, powers_x)) * py
               for row, py in zip(rows, powers_y))


def primitive(poly):
    terms = poly.to_dict()
    content = gcd(*terms.values())
    assert content
    return RING.from_dict({powers: (coef // content) for powers, coef in terms.items()})


def reflected(poly, flip_x, flip_y):
    nx, ny = tuple(poly.degrees())
    return RING.from_dict({(nx-i if flip_x else i, ny-j if flip_y else j): coef
                           for (i,j), coef in poly.to_dict().items()})


def residue_rows(poly, prime):
    nx, ny = tuple(poly.degrees())
    terms = poly.to_dict()
    return [nmod_poly([int(terms.get((i,j), 0)) for i in range(nx+1)], prime)
            for j in range(ny+1)]


def roots(poly, prime, xs, ys):
    rows = residue_rows(poly, prime)
    for x in xs:
        fy = nmod_poly([row(x) for row in rows], prime)
        if not fy:
            candidates = ys
        else:
            candidates = [int(y) for y, _ in fy.roots() if int(y) in ys]
        fx = nmod_poly([row.derivative()(x) for row in rows], prime)
        dy = fy.derivative()
        for y in candidates:
            yield x, y, int(fx(y)), int(dy(y))


def local_certificate(poly, prime, depth):
    def refine(polynomial, xs, ys, prefix, chart, remaining):
        singular = []
        for x, y, fx, fy in roots(polynomial, prime, xs, ys):
            if fx or fy:
                return dict(chart=chart, digits=prefix+[(x,y)], gradient=(fx,fy))
            singular.append((x,y))
        if remaining == 0:
            return None
        for x,y in singular:
            shifted = primitive(polynomial.compose(prime*X+x, prime*Y+y))
            witness = refine(shifted, range(prime), range(prime), prefix+[(x,y)], chart, remaining-1)
            if witness:
                return witness
        return None

    charts = [(chart, reflected(poly, *chart)) for chart in product((False, True), repeat=2)]
    for limit in range(depth+1):
        for chart, polynomial in charts:
            flip_x, flip_y = chart
            xs = (0,) if flip_x else range(prime)
            ys = (0,) if flip_y else range(prime)
            witness = refine(polynomial, xs, ys, [], chart, limit)
            if witness:
                return witness
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('primes', nargs='*', type=int)
    parser.add_argument('--depth', type=int, default=3)
    parser.add_argument('--matrices', type=Path)
    parser.add_argument('--twist', nargs=2, default=(-1,-1), type=int)
    args = parser.parse_args()
    primes = args.primes or [p for p in range(2,102) if fmpz(p).is_prime()]
    assert all(fmpz(p).is_prime() for p in primes) and all(args.twist) and args.depth >= 0
    if args.matrices:
        components = ((target, middle,
                       json.loads((args.matrices / f'component-{target}-{middle}.json').read_text()))
                      for target, middle in product((4,6), (-1,1)))
    else:
        components = run_path(str(HERE / 'waist-three-six-projective-fibre-bound.py'))['select_components']()
    for target, middle, rows in components:
        for transposed in (rows, list(zip(*rows))):
            for boundary in (-1,1):
                boundary_parity(transposed, boundary)
        print(target, middle, 'four even geometric boundary fibres', flush=True)
        # y^2=d(t-1)/(t+1) is t=(d+y^2)/(d-y^2). The model expects -d.
        poly = primitive(model(rows, -args.twist[0], -args.twist[1]))
        for prime in primes:
            receipt = local_certificate(poly, prime, args.depth)
            print(target, middle, prime, receipt or 'No certificate at this depth', flush=True)
            if not args.primes and args.twist == (-1,-1):
                assert receipt, (target, middle, prime)


if __name__ == '__main__':
    main()
