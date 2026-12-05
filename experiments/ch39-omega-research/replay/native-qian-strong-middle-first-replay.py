"""Leading swapped candidates with a strong middle and native comparator first leg."""

from collections import Counter
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, Rational, expand, eye, symbols


SOURCE = run_path(str(Path(__file__).with_name("native-qian-composite-outer-replay.py")))
ROTATIONS, G, FIELD = (SOURCE[key] for key in ("ROTATIONS", "G", "FIELD"))
I = eye(3)
Z = symbols("z")


def polynomial(expression):
    return Poly(expand(expression), Z, domain=FIELD)


def check():
    axes = sorted({tuple((action - I).nullspace()[0]) for action in ROTATIONS[1:]})
    counts = Counter()
    witnesses = set()
    exceptions = polynomial(Z * (Z-1) * (Z+1) * (Z**2+Z+1))
    single_root = polynomial(Z + Rational(1, 2))
    for index, last in enumerate(ROTATIONS[1:], 1):
        matrix = I - Z * last
        adjugate, denominator = matrix.adjugate(), expand(matrix.det())
        for axis in axes:
            v = Matrix(axis)
            for image in {tuple(action*v) for action in ROTATIONS} - {axis}:
                w = Matrix(image)
                y = adjugate * (w-Z*v)
                a, c = y-denominator*v, (last-I)*y
                d = a+c
                right = polynomial(a.dot(G*c))
                split = polynomial(a.dot(G*a)-c.dot(G*c)-Z*d.dot(G*d))
                shared = right.gcd(split)
                assert not shared.is_zero
                clock_factors = (sum(d), sum(y + denominator*w - denominator*v - last*y))
                for slot, condition in enumerate(clock_factors):
                    common = shared.gcd(polynomial(condition)).sqf_part()
                    residual = common.exquo(common.gcd(exceptions))
                    assert residual.degree() == 0 or residual == single_root
                    if residual == single_root:
                        assert index in (4, 8) and w == last*v
                        at = {Z: Rational(-1, 2)}
                        p, q = a.subs(at), c.subs(at)
                        assert p.dot(G*q) == 0 and p.dot(G*p) > 0
                        assert q.dot(G*q) == 3*p.dot(G*p)
                        assert sum(p) == sum(q) == 0
                        counts[slot] += 1
                        witnesses.add((index, axis, image))
    assert counts == {0: 12, 1: 12} and len(witnesses) == 12
    print("Twelve leading witnesses with cyclic last action and native first comparator waypoint Kv.")
    print("Both strong chords angular, squared-length ratio 1:3, swapped parameter -1/2.")


if __name__ == "__main__":
    check()
