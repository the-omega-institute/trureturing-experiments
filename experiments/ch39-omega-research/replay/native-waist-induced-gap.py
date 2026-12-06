"""Exact finite sign certificates for both induced joins in every waist direction."""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, Rational, expand, oo, sqrt

branches = run_path(str(Path(__file__).with_name("native-tip-induced-gap.py")))
a, b, R = branches["a"], branches["b"], branches["R"]
radius = branches["angle"]
width = Rational(1, 2**16)
sqrt_lower = Rational(1414213562373095, 10**15)
sqrt_upper = Rational(1414213562373096, 10**15)
eta = (1-sqrt_upper/2, 1-sqrt_lower/2)


def add(first, second):
    return (first[0]+second[0], first[1]+second[1])


def subtract(first, second):
    return (first[0]-second[1], first[1]-second[0])


def multiply(first, second):
    values = [u*v for u, v in product(first, second)]
    return min(values), max(values)


def absolute_bound(interval):
    return max(map(abs, interval))


def coefficient_interval(coefficient):
    quadratic = Poly(expand(coefficient), sqrt(2))
    assert quadratic.degree() <= 1
    rational_part, radical_part = quadratic.nth(0), quadratic.nth(1)
    assert rational_part.is_Rational and radical_part.is_Rational
    return add((rational_part, rational_part), multiply(
        (radical_part, radical_part), (sqrt_lower, sqrt_upper)))


def polynomial_interval(polynomial, centers):
    shifted = Poly(polynomial.subs({a: a+centers[0], b: b+centers[1]}, simultaneous=True), a, b, R)
    center = coefficient_interval(shifted.nth(0, 0, 0))
    error = sum(absolute_bound(coefficient_interval(value)) * width**(i+j) * radius**(2*k)
                for (i, j, k), value in shifted.terms() if i+j+k)
    return (center[0]-error, center[1]+error)


def valuation(polynomial):
    return min((power for (power,), value in Poly(polynomial, R).terms() if value), default=oo)


def leg_rates(vertices, heights, i, j, centers):
    delta = expand(heights[j] - heights[i])
    chord = vertices[j] - vertices[i]
    square_chord = expand(chord.dot(chord))
    square_angular = square_chord - delta**2

    depth_order = min(valuation(heights[i]), valuation(heights[j]))
    curvature_order = 1 + depth_order + 2*min(valuation(entry) for entry in chord)
    rate_order = min(valuation(delta), curvature_order)
    assert rate_order != oo

    drift = polynomial_interval(expand(delta / R**rate_order), centers)
    curvature = polynomial_interval(
        expand(R * (2*heights[i]+heights[j])*square_angular / (6*R**rate_order)), centers)
    if depth_order == oo:
        height_times_chord = 0
    else:
        scaled_height = max(absolute_bound(polynomial_interval(
            expand(heights[k] / R**depth_order), centers)) for k in (i, j))
        scaled_chord = absolute_bound(polynomial_interval(
            expand(square_chord / R**valuation(square_chord)), centers))
        height_times_chord = scaled_height * scaled_chord
    remainder = 2**22 * radius**2 * (absolute_bound(drift) + height_times_chord)
    error = (-remainder, remainder)
    round_rate = add(add(drift, curvature), error)
    physical_rate = add(add(drift, multiply(eta, curvature)), error)
    return 1+2*rate_order, round_rate, physical_rate


def waist_directions():
    for number_of_axes in (1, 2):
        factor = 1 if number_of_axes == 1 else sqrt(2)/2
        for axes in combinations(range(3), number_of_axes):
            for signs in product((-1, 1), repeat=number_of_axes):
                components = [0, 0, 0]
                for axis, sign in zip(axes, signs):
                    components[axis] = factor*sign
                yield Matrix(components)


def check_joins(template, middle_chord_order, centers):
    vertices = [Matrix(vertex) for vertex in template]
    mu = multiply(multiply(eta, eta), (Rational(999, 1000), Rational(1001, 1000)))
    counts = Counter()
    distance = None
    for axis in waist_directions():
        heights = [axis.dot(vertex) for vertex in vertices]
        for join, outer, middle in ((1, 0, 2), (2, 3, 1)):
            p, round_outer, physical_outer = leg_rates(vertices, heights, join, outer, centers)
            q, round_middle, physical_middle = leg_rates(vertices, heights, join, middle, centers)
            dot = subtract(multiply(physical_outer, physical_middle),
                           multiply(mu, multiply(round_outer, round_middle)))
            separation = max(dot[0], -dot[1])
            assert separation > Rational(1, 128), (axis, join, dot)
            order = p+q-1-middle_chord_order
            assert 0 <= order <= 4
            distance = separation if distance is None else min(separation, distance)
            counts[order] += 1
    return counts, distance


if __name__ == "__main__":
    assert sqrt_lower**2 < 2 < sqrt_upper**2
    radius_ratio = 1 - 2048*radius**2
    assert 1 - 2**14*radius**2 < radius_ratio**2
    assert radius_ratio**-2 < 1 + 2**14*radius**2
    assert radius_ratio**10 > Rational(999, 1000)
    assert radius_ratio**-10 < Rational(1001, 1000)
    assert 8*(4*2**16 + 800) + 256 < 2**22
    assert 10**2 < 2**7 and 2**17 * 8**4 == 2**29
    branches["verify_branches"](width)
    cubic = [(R*b, 1, R**2*a), (1, R**2*a, R*b),
             (1, -R**2*a, -R*b), (R*b, -1, -R**2*a)]
    comparable = [(1, 1+R*a, R*b), (R*b, 1, 1+R*a),
                  (-R*b, -1, 1+R*a), (-1, -1-R*a, R*b)]
    cases = ((cubic, 3, (Rational(1, 4), Rational(-1, 2))),
             (comparable, 1, (Rational(1, 2), Rational(-3, 2))))
    counts = Counter()
    for template, middle_order, center in cases:
        template_counts, separation = check_joins(template, middle_order, center)
        counts.update(template_counts)
        assert separation > Rational(1, 128)
    assert 128 * 576 < 2**17
    assert sum(counts.values()) == 72
    print(f"Verified all 72 waist joins. Counts by power of the cosine bound: {sorted(counts.items())}.")
