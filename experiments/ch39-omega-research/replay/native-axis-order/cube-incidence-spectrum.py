# /// script
# requires-python = ">=3.12"
# dependencies = ["sympy==1.14.0"]
# ///
"""Check exact witnesses and the mixed-sign exclusions for cube incidences."""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, expand, eye, simplify, sqrt, symbols, zeros

incidence = run_path(str(Path(__file__).with_name("arbitrary-starting-ray-counts.py")))["incidence"]


def main():
    examples = [(0, 0, 1, -5), (0, 1, -4, -1), (0, 1, -4, -2),
                (0, 1, -5, -4), (0, 0, 0, 1)]
    counts = [incidence(ray) for ray in examples]
    assert counts == [0, 2, 4, 12, 24]
    vertices = [Matrix(v) for v in product((-1, 1), repeat=3)]
    tetrahedron = [v for v in vertices if v[0]*v[1]*v[2] == 1]
    actions = set()
    proper_cube = set()
    for axes in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            rotation = Matrix(3, 3, lambda i, j: signs[i]*int(axes[i] == j))
            if rotation.det() == 1:
                proper_cube.add(tuple(rotation))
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

    real_spectrum(vertices, rotation, b, proper_cube)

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


def real_spectrum(vertices, base, axis, proper_cube):
    parameter = symbols("t", real=True)
    root = sqrt(5)
    cross = Matrix([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]],
                    [-axis[1], axis[0], 0]])
    scaled_rotation = base*((1-3*parameter**2)*eye(3) + 2*parameter**2*axis*axis.T + 2*parameter*cross)
    permanent = 0
    at_infinity = 0
    by_root = Counter()
    for vertex, target in product(vertices, repeat=2):
        hit = (scaled_rotation*vertex).dot(target) + 1 + 3*parameter**2
        polynomial = Poly(hit, parameter, extension=root)
        at_infinity += polynomial.nth(2) == 0
        if polynomial.is_zero:
            permanent += 1
            continue
        for factor, _ in polynomial.factor_list()[1]:
            if factor.degree() == 2:
                assert factor.discriminant().is_negative
            else:
                assert factor.degree() == 1
                by_root[-factor.monic().nth(0)] += 1
    six = {-2-root, -root, 2-root, (4+root)/11, (root-4)/11, root/5}
    eighteen = {0, -1, 1, -root/5, root-2, root+2}
    assert permanent == at_infinity == 4
    assert by_root == Counter({**dict.fromkeys(six, 2), **dict.fromkeys(eighteen, 14)})

    for count, parameters, profile in [
        (6, six, [0, 0, 0, 0, 1, 1, 2, 2]),
        (18, eighteen, [2, 2, 2, 2, 2, 2, 3, 3]),
    ]:
        for setting in parameters:
            matrix = scaled_rotation.subs(parameter, setting)
            norm_squared = 1 + 3*setting**2
            incidences = Matrix([
                [int(expand((matrix*v).dot(m) + norm_squared) == 0) for m in vertices]
                for v in vertices
            ])
            assert sorted(sum(incidences.row(i)) for i in range(8)) == profile
            assert sorted(sum(incidences.col(i)) for i in range(8)) == profile
        representative = -root if count == 6 else 0
        rotation = simplify(scaled_rotation.subs(parameter, representative)/(1+3*representative**2))
        stabilizer = 0
        for entries in proper_cube:
            conjugate = rotation*Matrix(3, 3, entries)*rotation.T
            stabilizer += tuple(conjugate.applyfunc(expand)) in proper_cube
        by_orbit = len(proper_cube)**2 // stabilizer
        by_double_count = 8*24*len(parameters) // profile.count(2)
        assert by_orbit == by_double_count == (576 if count == 6 else 192)
        print("Cube orbit", count, "rays", by_orbit, "stabilizer", stabilizer)

    candidates = []
    for sign, first, second in product((-1, 1), repeat=3):
        total = first*sqrt(3+2*sign)
        difference = second*sqrt(3-2*sign)
        candidates.append((1, Matrix([0, (total+difference)/2, (total-difference)/2])))
    for scalar, sign in product((-1, 1), repeat=2):
        candidates.append((scalar, Matrix([-2+sign*root, 1, -1])))
    for scalar, vector in candidates:
        denom = scalar**2 + vector.dot(vector)
        rows = []
        for vertex in vertices:
            image = ((scalar**2-vector.dot(vector))*vertex
                     + 2*vector.dot(vertex)*vector + 2*scalar*vector.cross(vertex))
            rows.append(sum(expand(image.dot(target) + denom) == 0 for target in vertices))
        assert sorted(rows) == [2]*6 + [3]*2
    print("Real counts in the two-hit-row family", [4, 6, 18])
    print("Mixed-sign projective quaternion witnesses", len(candidates))


if __name__ == "__main__":
    main()
