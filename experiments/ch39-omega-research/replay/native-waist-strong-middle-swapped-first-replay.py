"""Find the switched native-first leading candidates at the two regular waist types."""

from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, QQ, Rational, expand, sqrt, symbols

source = run_path(str(Path(__file__).with_name("native-qian-strong-middle-last-replay.py")))
ROTATIONS, IDENTITY, AXES = (source[name] for name in ("ROTATIONS", "I", "AXES"))
FIELD = QQ.algebraic_field(sqrt(2))
D = (3 - 2*sqrt(2))/4
Z = symbols("z")


def poly(expression):
    return Poly(expand(expression), Z, domain=FIELD)


def check():
    for normal in (Matrix([1, 0, 0]), Matrix([1, 1, 0])):
        metric = D*IDENTITY + (Rational(1, 2)-D)*normal*normal.T/normal.dot(normal)
        systems = 0
        for action in ROTATIONS[1:]:
            system = IDENTITY-Z*action
            determinant = expand(system.det())
            adjugate = system.adjugate()
            for axis in AXES:
                initial = Matrix(axis)
                images = {tuple(rotation*initial) for rotation in ROTATIONS} - {axis}
                for image in images:
                    waypoint = Matrix(image)
                    midpoint = adjugate*(waypoint-Z*initial)
                    a, c = midpoint-determinant*initial, (action-IDENTITY)*midpoint
                    d = a+c
                    aa, cc = (poly(chord.dot(metric*chord)) for chord in (a, c))
                    if aa.is_zero or cc.is_zero:
                        continue
                    shared = poly(a.dot(metric*c)).gcd(aa-cc-poly(Z*d.dot(metric*d)))
                    exclude = poly(determinant*Z*(Z-1)*(Z+1))*aa*cc
                    radius = poly(midpoint.dot(midpoint)-determinant**2*initial.dot(initial))
                    common = shared.gcd(radius).sqf_part()
                    assert not common.is_zero
                    residual = common.exquo(common.gcd(exclude))
                    assert residual.degree() == 0, (axis, action, image, residual)
                    systems += 1
        print(f"Waist {tuple(normal)}: excluded all {systems} nondegenerate switched native-first systems.")


if __name__ == "__main__":
    check()
