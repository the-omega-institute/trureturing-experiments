"""Replay signed tip directions, waist powers, and sharp readout witnesses."""

from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Rational, expand, sqrt, symbols

waist = run_path(str(Path(__file__).with_name("native-waist-induced-gap.py")))
a, b, R = (waist[name] for name in ("a", "b", "R"))
radius = waist["radius"]
cubic = [(R*b, 1, R**2*a), (1, R**2*a, R*b),
         (1, -R**2*a, -R*b), (R*b, -1, -R**2*a)]
comparable = [(1, 1+R*a, R*b), (R*b, 1, 1+R*a),
              (-R*b, -1, 1+R*a), (-1, -1-R*a, R*b)]


def verify_witness(template, height, middle_order, centers):
    vertices = [Matrix(vertex) for vertex in template]
    heights = [height.dot(vertex) for vertex in vertices]
    rates = []
    for endpoint, chord_order in ((0, 1), (2, middle_order)):
        power, round_rate, physical_rate = waist["leg_rates"](
            vertices, heights, 1, endpoint, centers)
        rates.append((power, round_rate, physical_rate))
        chord = vertices[endpoint] - vertices[1]
        difference = heights[endpoint] - heights[1]
        angular_square = chord.dot(chord) - difference**2
        normalized = (angular_square - 16*R*difference**2) / R**(chord_order-1)
        lower, _ = waist["polynomial_interval"](normalized.cancel(), centers)
        assert lower > Rational(1, 4)

    (outer_power, outer_round, outer_physical), (middle_power, middle_round, middle_physical) = rates
    assert outer_power+middle_power == middle_order+5
    latitude_product = waist["multiply"](outer_physical, middle_physical)
    round_product = waist["multiply"](outer_round, middle_round)
    assert waist["absolute_bound"](latitude_product) < 16
    assert waist["absolute_bound"](round_product) < 16


def verify_tip_directions(template, centers, expected, norm_upper):
    vertices = [Matrix(vertex) for vertex in template]
    for vertex in vertices:
        norm = vertex.dot(vertex)
        assert (norm - vertices[0].dot(vertices[0])).expand() == 0
        assert any(value in (-1, 1) for value in vertex)
        _, upper = waist["polynomial_interval"](norm, centers)
        assert upper < norm_upper

    admissible = {}
    for axis, sign in product(range(3), (-1, 1)):
        exposed = [sign*vertex[axis] for vertex in vertices]
        leading = tuple(value.subs(R, 0) for value in exposed)
        if max(leading) > 0:
            witness = exposed[leading.index(max(leading))]
            lower, _ = waist["polynomial_interval"](witness, centers)
            assert lower > Rational(1, 2) > norm_upper*radius
            continue

        if min(leading) < 0:
            assert leading == (0, -1, -1, 0) and exposed[1] == exposed[2]
            for index in (0, 3):
                correction = (-exposed[index] / R).cancel()
                lower, upper = waist["polynomial_interval"](correction, centers)
                assert -Rational(25, 16) - Rational(1, 16) < lower <= upper < 0
            lower, upper = waist["polynomial_interval"](-exposed[1], centers)
            assert lower > Rational(1, 2) and upper + norm_upper*radius < 4
            admissible[axis, sign] = "equal deep joins"
        else:
            assert leading == (0, 0, 0, 0)
            for value in exposed:
                interval = waist["polynomial_interval"]((value/R).cancel(), centers)
                assert waist["absolute_bound"](interval) < Rational(9, 16) + waist["width"]
            for join, outer, middle in ((1, 0, 2), (2, 3, 1)):
                outer_step = ((exposed[join]-exposed[outer])/R).cancel()
                middle_step = ((exposed[join]-exposed[middle])/R).cancel()
                out = waist["polynomial_interval"](outer_step, centers)
                mid = waist["polynomial_interval"](middle_step, centers)
                assert (out[0] > 0 and mid[0] > 0) or (out[1] < 0 and mid[1] < 0)
                assert max(out[0], -out[1]) > Rational(1, 4)
                assert max(mid[0], -mid[1]) > Rational(1, 2)
                assert waist["absolute_bound"](out) < 1 and waist["absolute_bound"](mid) < 2
            admissible[axis, sign] = "shallow cubic"
    assert admissible == expected, admissible


def verify_comparable_quartics(centers):
    vertices = [Matrix(vertex) for vertex in comparable]
    count = 0
    for axis in waist["waist_directions"]():
        heights = [axis.dot(vertex) for vertex in vertices]
        for join, outer, middle in ((1, 0, 2), (2, 3, 1)):
            outer_rate = waist["leg_rates"](vertices, heights, join, outer, centers)
            middle_rate = waist["leg_rates"](vertices, heights, join, middle, centers)
            if outer_rate[0] + middle_rate[0] == 6:
                assert outer_rate[0] == middle_rate[0] == 3
                assert all(waist["absolute_bound"](rate) < 16
                           for rate in (*outer_rate[1:], *middle_rate[1:]))
                count += 1
    assert count == 4


def verify_full_gram_bounds():
    c1, c2, c3 = symbols("c1 c2 c3", positive=True)
    target = Matrix([[1, c1, c1*c2, c1*c2*c3], [c1, 1, c2, c2*c3],
                     [c1*c2, c2, 1, c3], [c1*c2*c3, c2*c3, c3, 1]])
    columns = Matrix([[1, 0, 0], [-c1, -c2, 0], [0, 1, -c3], [0, 0, 1]])
    expected = Matrix.diag(1-c1**2, 1-c2**2, 1-c3**2)
    assert (columns.T * target * columns).applyfunc(expand) == expected
    assert 1+2**2+3**2 < 4**2
    assert Rational(3, 8)+Rational(1, 4) < 2

    assert 2+48*radius < 3
    assert 2**21 * 16 * 12*radius + 512*8*6 < 2**15
    assert 3+2**14 * 4*radius < 4
    assert 4+16*8+2**15*4*4*radius < 256
    assert 2*2*256*8*8 == 2**16
    assert 3*Rational(1, 2**38) < Rational(1, 2**35)
    waist_radius = 1-8192*radius**2
    assert 1-waist_radius**10 < 2**18*radius**2
    assert waist_radius**-10-1 < 2**18*radius**2
    assert 68*Rational(1, 2**33)+2**27*radius**2 < Rational(1, 256)
    assert 48*Rational(1, 2**40) < Rational(1, 4)*Rational(21, 32)**2/256
    assert 2**17*Rational(1, 2**40)*radius < Rational(1, 4)*Rational(7, 8)**2


if __name__ == "__main__":
    waist["branches"]["verify_branches"](waist["width"])
    cases = (
        ("comparable", comparable, Matrix([1, 0, 1])*sqrt(2)/2,
         1, (Rational(1, 2), Rational(-3, 2)), {0: 16, 2: 16, 4: 4}),
        ("cubic", cubic, Matrix([1, 0, 0]),
         3, (Rational(1, 4), Rational(-1, 2)), {0: 16, 2: 12, 4: 8}),
    )
    for label, template, height, middle_order, center, expected in cases:
        counts, _ = waist["check_joins"](template, middle_order, center)
        assert counts == expected, (label, counts)
        verify_witness(template, height, middle_order, center)
        print(f"{label.capitalize()} waist orders: {sorted(counts.items())}. Verified the quartic witness.")

    verify_tip_directions(comparable, cases[0][4], {(2, -1): "equal deep joins"}, Rational(5, 2))
    verify_tip_directions(cubic, cases[1][4], {(0, -1): "equal deep joins",
        (2, -1): "shallow cubic", (2, 1): "shallow cubic"}, Rational(3, 2))
    verify_comparable_quartics(cases[0][4])
    verify_full_gram_bounds()
    assert Rational(1, 2)-Rational(25, 16)*radius > Rational(1, 4)
    assert Rational(3, 2)+(Rational(9, 16)+waist["width"])*radius < 2
    print("Verified all six signed tip axes for each template, including the excluded directions.")

    # The rotation stays near an orthogonal heading and crosses the signed zero.
    assert (16+32)*1024*radius**4 < Rational(1, 4)
    assert 2**18*radius**4 < Rational(1, 4)
    assert Rational(2**18, 2*1024) > 32
    # Chord sensitivity, raw trace midpoint, and sufficient stability scales.
    assert 4*16*2**18 == 2**24
    assert 3*Rational(1, 2**37) < Rational(1, 2**35)
    assert Rational(2**15, 2**35) == Rational(1, 2**20)
    assert Rational(1, 9216) > Rational(1, 2**17)
