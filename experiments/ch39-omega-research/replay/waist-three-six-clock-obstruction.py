"""Certify a uniform fixed-start clock obstruction in a signed six-edge chart."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    exact = run_path(str(here / "waist-independent-return.py"))
    geometry = run_path(str(here / "waist-four-four-direct-scan.py"))["geometry"]
    clock_direction = run_path(str(here / "waist-four-five-fixed-four.py"))["clock_direction"]
    add, scale, dot, cross, circle = (
        exact[key] for key in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    order, mounting = Q(3, 14), -1
    start, end, (incoming, target_incoming) = geometry(order, mounting, exact["core"])
    target, _ = exact["return_path"](start, end, target_incoming, Q(615, 748), -1, Q(4, 5))
    transport = exact["transport"](target, incoming)
    clock = clock_direction(start, end, target_incoming, order, mounting, exact["core"])
    assert dot(clock, clock) == 1 and all(dot(clock, vertex) > 0 for vertex in target)
    direction = cross(start, incoming)
    frame = start, direction, incoming
    clock_coordinates = [dot(clock, axis) for axis in frame]

    def quadratic_bounds(vector, diagonal_bounds, mixed_bounds):
        vector_coordinates = [dot(vector, axis) for axis in frame]
        projection = dot(clock, vector)
        diagonal = [projection - a*b for a, b in zip(clock_coordinates, vector_coordinates)]
        mixed = [
            sign * (clock_coordinates[i]*vector_coordinates[j] +
                    clock_coordinates[j]*vector_coordinates[i])
            for i, j, sign in ((0, 1, 1), (0, 2, -1), (1, 2, 1))
        ]
        assert all(actual > bound for actual, bound in zip(diagonal, diagonal_bounds))
        assert all(actual > bound for actual, bound in zip(mixed, mixed_bounds))

    # In the nonnegative octant, the lower forms split as
    # (2x-5z)^2/50 + x^2/50 + 3y^2/10 + z^2/5 and
    # (y-z)^2/4 + x^2/10 + 7y^2/20 + z^2/4, respectively.
    quadratic_bounds(transport, (Q(1, 10), Q(3, 10), Q(7, 10)), (0, -Q(2, 5), 0))
    quadratic_bounds(end, (Q(1, 10), Q(3, 5), Q(1, 2)), (0, 0, -Q(1, 2)))

    ca, sa = circle(-Q(1, 20))
    cb, sb = circle(Q(1, 10))
    cc, sc = circle(Q(3, 4))
    first = add(scale(ca, start), scale(sa, direction))
    second = add(scale(cc, first), scale(-sc, incoming))
    middle_normal = add(scale(-sc, first), scale(-cc, incoming))
    penultimate = add(scale(cb, end), scale(-sb, transport))
    terminal_normal = cross(end, transport)
    terminal_tangent = cross(penultimate, terminal_normal)
    ell = dot(middle_normal, terminal_tangent)
    m, n = dot(middle_normal, penultimate), dot(middle_normal, terminal_normal)
    square = m*m + n*n
    assert 0 < square == 1-ell*ell < 1 and m < 0 < n
    z = add(terminal_tangent, scale(-ell, middle_normal))
    minus_f = add(scale(-m, penultimate), scale(-n, terminal_normal))
    vertices = start, first, second, z, minus_f, penultimate, end
    norms = tuple(dot(vertex, vertex) for vertex in vertices)
    assert norms == (1, 1, 1, square, square, 1, 1)
    for index, (left, right) in enumerate(zip(vertices, vertices[1:])):
        cosine_numerator = dot(left, right)
        assert cosine_numerator > 0 and cosine_numerator**2 < norms[index]*norms[index+1]
    for index, (left, middle, right) in enumerate(zip(vertices, vertices[1:], vertices[2:]), 1):
        assert dot(left, right)*norms[index] == dot(left, middle)*dot(middle, right)
    assert dot(clock, z) < 0 and dot(clock, z)**2 > square/2500
    print("The acute chart is nonempty and its middle-vertex clock overlap is below -1/50.")
