# /// script
# requires-python = ">=3.12"
# dependencies = ["sympy==1.14.0"]
# ///
"""Check exact witnesses and the mixed-sign exclusions for cube incidences."""
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, eye, simplify, sqrt, symbols, zeros

incidence = run_path(str(Path(__file__).with_name("arbitrary-starting-ray-counts.py")))["incidence"]


def main():
    examples = [(0, 0, 1, -5), (0, 1, -4, -1), (0, 1, -4, -2),
                (0, 1, -5, -4), (0, 0, 0, 1)]
    counts = [incidence(ray) for ray in examples]
    assert counts == [0, 2, 4, 12, 24]
    vertices = [Matrix(v) for v in product((-1, 1), repeat=3)]
    tetrahedron = [v for v in vertices if v[0]*v[1]*v[2] == 1]
    actions = set()
    for axes in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            rotation = Matrix(3, 3, lambda i, j: signs[i]*int(axes[i] == j))
            if rotation.det() == 1:
                images = [rotation*v for v in tetrahedron]
                action = tuple(tetrahedron.index(v if v in tetrahedron else -v) for v in images)
                actions.add(action)
    assert len(actions) == 24
    a, b = Matrix([1, 1, 1]), Matrix([-1, 1, 1])
    c = Matrix([0, (1 + sqrt(5))/2, (1 - sqrt(5))/2])
    rotation = Matrix.hstack(a, c, a.cross(c)) * Matrix.hstack(a, b, a.cross(b)).inv()
    assert simplify(rotation.T*rotation - eye(3)) == zeros(3)
    assert simplify(rotation.det()) == 1
    rows = [sum(simplify((rotation*v).dot(m) + 1) == 0 for m in vertices) for v in vertices]
    assert rows == [3, 2, 2, 2, 2, 2, 2, 3]

    w, x, y, z, t = symbols("w x y z t", real=True)
    u = Matrix([x, y, z])
    oriented = [a, Matrix([1, -1, -1]), Matrix([-1, 1, -1])]
    first, second, third = [3*(w*w - u.dot(u)) + 2*u.dot(v)**2 for v in oriented]
    assert simplify(first - second - 8*x*(y + z)) == 0
    cases = [
        ({x: 0}, 3*w*w - y*y - z*z, 4*y*z),
        ({y: t, z: -t}, 3*w*w - x*x - 2*t*t - 4*x*t, 4*t*(x - t)),
    ]
    for substitution, half_sum, half_difference in cases:
        assert simplify(((first + third)/2).subs(substitution) - half_sum) == 0
        assert simplify(((first - third)/2).subs(substitution) - half_difference) == 0
    print("Rational witness counts", counts)
    print("Real witness rows", rows)
    print("Tetrahedral permutations", len(actions))


if __name__ == "__main__":
    main()
