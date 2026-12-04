"""Check fixed three-edge targets against six-edge arms with small outer controls."""

from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_poly


def scan(start, end, incoming, p, target_reset, exact, height, prime):
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    angles = [
        circle(Q(numerator, denominator))
        for denominator in range(2, height+1)
        for numerator in range(1-denominator, denominator)
        if numerator and gcd(numerator, denominator) == 1
    ]
    middle_terminal = cross(end, p)
    departure = cross(start, incoming)

    def outer_first(cosine, sine):
        y = add(scale(cosine, start), scale(sine, departure))
        arriving = add(scale(-sine, start), scale(cosine, departure))
        return cosine, y, cross(y, arriving)

    def outer_last(cosine, sine):
        return cosine, add(scale(cosine, end), scale(-sine, p))

    def rational(value):
        return fmpq(value.numerator, value.denominator)

    t = fmpq_poly([0, 1])
    c, s, h = 1-t*t, 2*t, 1+t*t

    def reset_polynomial(first, last):
        cos_alpha, y, tangent = first
        cos_beta, w = last
        y_w, tangent_w = rational(dot(y, w)), rational(dot(tangent, w))
        y_terminal = rational(dot(y, middle_terminal))
        tangent_terminal = rational(dot(tangent, middle_terminal))
        m = -s*y_w+c*tangent_w
        n = -s*y_terminal+c*tangent_terminal
        square = m*m+n*n
        edge_to_w = c*y_w+s*tangent_w
        edge_to_terminal = c*y_terminal+s*tangent_terminal
        reset = (
            rational(cos_alpha*cos_beta)*c*m*(m*edge_to_w+n*edge_to_terminal)
            - rational(target_reset)*h*h*square
        )
        return reset, square

    first_controls = [outer_first(*angle) for angle in angles]
    last_controls = [outer_last(*angle) for angle in angles]
    for first, last in product(first_controls, last_controls):
        reset, square = reset_polynomial(first, last)
        assert reset and reset.degree() <= 8
        assert not any(0 < abs(root) < 1 and square(root) > 0 for root, _ in reset.roots())

    # Arithmetic progressions at both outer controls leave the seed
    # polynomial unchanged modulo the selected good prime for this target.
    alpha_seed, beta_seed = circle(Q(1, 25)), circle(Q(1, 2))
    values = [*start, *end, *incoming, *p, target_reset, *alpha_seed, *beta_seed]
    assert all(value.denominator % prime for value in values)
    seed, _ = reset_polynomial(outer_first(*alpha_seed), outer_last(*beta_seed))
    residue = [int(c.numerator)*pow(int(c.denominator), -1, prime) % prime for c in seed.coeffs()]
    assert seed.degree() == 8 and residue[-1] != 0
    assert all(sum(value*pow(x, power, prime) for power, value in enumerate(residue)) % prime
               for x in range(prime))
    return len(angles)**2


if __name__ == "__main__":
    here = Path(__file__).parent
    exact = run_path(str(here / "waist-independent-return.py"))
    geometry = run_path(str(here / "waist-four-four-direct-scan.py"))["geometry"]
    height = 24
    model = run_path(str(here / "waist-three-five-fixed-scan.py"))
    primes = (7, 3, 31, 19, 7, 31, 7, 23)
    assert lcm(*primes) == 284487
    checks = iter(primes)
    for order, mounting, angle, orientation, last in model["CASES"]:
        start, end, (u3, u1) = geometry(order, mounting, exact["core"])
        for original, outgoing, incoming, first, sign, cosine in (
            (True, u3, u1, Q(35, 86), 1, Q(2784, 3145)),
            (False, u1, u3, angle, orientation, last),
        ):
            path, edges = exact["return_path"](start, end, outgoing, first, sign, cosine)
            transport = exact["transport"](path, incoming)
            prime = next(checks)
            tested = scan(start, end, incoming, transport, prod(edges), exact["core"], height, prime)
            assert tested == 128164
            print(f"{order}, {mounting:+d}, original departure={original}: "
                  f"{tested} outer controls, no acute rational reset root, "
                  f"infinite residue class via prime {prime}", flush=True)
