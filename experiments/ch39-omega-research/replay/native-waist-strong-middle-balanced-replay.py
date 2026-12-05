"""Leading balanced strong-middle systems at the coordinate and face-diagonal waist."""

from collections import Counter
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, QQ, Rational, sqrt, symbols

source = run_path(str(Path(__file__).with_name("native-qian-strong-middle-last-replay.py")))
ROTATIONS, IDENTITY, AXES = (source[name] for name in ("ROTATIONS", "I", "AXES"))
FIELD = QQ.algebraic_field(sqrt(2))
D = (3 - 2*sqrt(2))/4
Z = symbols("z")


def check():
    for normal in (Matrix([1, 0, 0]), Matrix([1, 1, 0])):
        metric = D*IDENTITY + (Rational(1, 2)-D)*normal*normal.T/normal.dot(normal)
        results = Counter()
        for axis in [*AXES, (0, 0, 0)]:
            initial = Matrix(axis)
            for action in ROTATIONS[1:]:
                images = {tuple(rotation*initial) for rotation in ROTATIONS}
                for image in images:
                    midpoint = Matrix(image)
                    a, c = midpoint-initial, (action-IDENTITY)*midpoint
                    if any(a) and any(c) and not FIELD.from_sympy(a.dot(metric*c)) and not FIELD.from_sympy(a.dot(metric*a)-c.dot(metric*c)):
                        record(results, normal, initial, midpoint, action, "first")
                for midpoint_axis in AXES:
                    midpoint = Z*Matrix(midpoint_axis)
                    a, c = midpoint-initial, (action-IDENTITY)*midpoint
                    if not any(c):
                        continue
                    aa, cc = (Poly(chord.dot(metric*chord), Z, domain=FIELD) for chord in (a, c))
                    common = Poly(a.dot(metric*c), Z, domain=FIELD).gcd(aa-cc).sqf_part()
                    assert not common.is_zero
                    residual = common.exquo(common.gcd(aa*cc))
                    if residual.degree() > 0:
                        assert residual.degree() == 1
                        root = -residual.nth(0)/residual.nth(1)
                        record(results, normal, initial, midpoint.subs(Z, root), action, "last")
        assert results == ({"first": 8, "last": 8} if normal[1] == 0 else {})
        print(tuple(normal), dict(results))


def record(results, normal, initial, midpoint, action, slot):
    assert action**3 == IDENTITY
    assert midpoint.dot(initial) == 0
    assert initial.dot(normal) == midpoint.dot(normal) == 0
    assert action*midpoint == -initial
    assert initial.dot(initial) == midpoint.dot(midpoint) == 1
    results[slot] += 1


if __name__ == "__main__":
    check()
